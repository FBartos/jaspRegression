# Each rule declares its required inputs, the checks applied to each imputation,
# the statistics it returns, and how to combine matched rows.
.jaspPoolingRules <- list()

# Evaluated on pooled model rows in a second pass. No per-imputation operand.
.jaspPoolingRules$previousDifference <- list(
  requiredInputs = character(), statistics = list(difference = 0),
  readInputs = function(values, id) values,
  derive = function(job, pooled) {
    source <- job$declaration$source
    x <- pooled[[source$output]][[source$column]]
    difference <- diff(c(source$first, x))
    columns <- lapply(job$columns, function(stat) difference)
    value <- as.data.frame(c(job$carry, columns), optional = TRUE)
    if (anyNA(difference))
      attr(value, "poolingFailure") <- ifelse(is.na(difference), "A pooled R-squared needed for this change is unavailable.", NA_character_)
    value
  }
)

# A numerical failure after preflight affects only this rule on this row.
.jaspUndefined <- function(...) {
  stop(errorCondition(paste0(...), class = "jaspPoolingUndefined", call = NULL))
}

.jaspCenteredEstimates <- function(q) {
  estimate <- mean(q)
  deviations <- q - estimate
  scale <- max(abs(deviations))
  if (is.infinite(scale)) {
    # Subtracting the center can overflow although the estimates are finite.
    scale <- max(abs(q))
    deviations <- q / scale - estimate / scale
  } else if (scale > 0) {
    deviations <- deviations / scale
  }
  list(estimate = estimate, deviations = deviations, scale = scale)
}

.jaspReportedSpread <- function(spread, scale, variance = FALSE) {
  value <- spread * scale
  if (variance) value <- value^2
  # A nonzero spread can have an unrepresentable variance.
  if (!is.finite(value) || (value == 0 && spread > 0)) NA_real_ else value
}

# Scalar estimates and confidence intervals (Rubin) ----
# Use a scalar estimate, its within-imputation SE and the complete-data residual df.
.poolJaspScalar <- function(q, withinSE, completeDf, conf.level, null = 0) {
  # Center and change units before squaring SEs. Both variance components then
  # retain their precision even for a parameter reported in very small units.
  centered <- .jaspCenteredEstimates(q)
  estimate <- centered$estimate
  scale <- max(centered$scale, withinSE)
  betweenScale <- centered$scale / scale
  pooled <- mice::pool.scalar(centered$deviations * betweenScale, (withinSE / scale)^2, n = completeDf, k = 0L)
  if (!is.finite(pooled$t) || pooled$t <= 0 || !is.finite(pooled$df) || pooled$df <= 0)
    .jaspUndefined("Rubin pooling could not produce a positive finite variance and degrees of freedom.")
  se <- .jaspReportedSpread(sqrt(pooled$t), scale)
  if (is.na(se))
    .jaspUndefined("The pooled standard error is outside the numerical range.")
  difference <- estimate - null
  t <- if (is.finite(difference)) difference / se else estimate / se - null / se
  result <- list(estimate = estimate, se = se, t = t, df = pooled$df,
                 p = 2 * stats::pt(abs(t), pooled$df, lower.tail = FALSE))
  # Report between-imputation spread in its own units, even if it is tiny relative to the SE.
  betweenSD <- sqrt(stats::var(centered$deviations))
  mcse <- betweenSD / sqrt(pooled$m)
  result$diagnostics <- list(within = .jaspReportedSpread(sqrt(pooled$ubar), scale, variance = TRUE),
                             between = .jaspReportedSpread(betweenSD, centered$scale, variance = TRUE),
                             total = .jaspReportedSpread(sqrt(pooled$t), scale, variance = TRUE),
                             riv = pooled$r, lambda = (1 + 1 / pooled$m) * pooled$b / pooled$t,
                             fmi = pooled$fmi, dfcom = completeDf, df = pooled$df,
                             mcse = .jaspReportedSpread(mcse, centered$scale),
                             mcseRatio = (mcse / sqrt(pooled$t)) * betweenScale)
  if (!is.null(conf.level)) {
    margin <- stats::qt((1 - conf.level) / 2, pooled$df, lower.tail = FALSE) * se
    result$lower <- estimate - margin
    result$upper <- estimate + margin
  }
  result
}

.jaspPoolingRules$rubinScalar <- list(
  requiredInputs = c("estimate", "stdError", "completeDf"),
  statistics = list(estimate = 0, se = 0, t = 0, df = 0, p = 0, lower = 0, upper = 0),
  readInputs = function(values, id) {
    if (!is.numeric(values$estimate) || !is.numeric(values$stdError) || values$stdError <= 0)
      .jaspImputationFailure("operand", "Expected a numeric estimate and positive standard error for ", id, ".")
    values
  },
  pool = function(rows, df, level, label) {
    null <- rows[[1L]]$null
    .poolJaspScalar(vapply(rows, `[[`, 0, "estimate"), vapply(rows, `[[`, 0, "stdError"), df, level,
                    if (is.null(null)) 0 else null)
  }
)

# Joint zero hypotheses ----
# Test the registered terms against zero. The term IDs, estimates, covariance and
# complete-data df must describe the same hypothesis in every imputation.
.readJaspJointOperands <- function(values, id, supportsLikelihood = FALSE) {
  array <- function(value, label) {
    result <- tryCatch(jsonlite::parse_json(.jaspPoolingString(value, label)), error = function(e)
      .jaspImputationFailure("operand", "Expected a JSON array for ", label, " in ", id, "."))
    if (!is.list(result) || !is.null(names(result)))
      .jaspImputationFailure("operand", "Expected a JSON array for ", label, " in ", id, ".")
    result
  }
  number <- function(value) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value))
      .jaspImputationFailure("operand", "Invalid numerical joint-test operand for ", id, ".")
    value
  }
  terms <- .jaspPoolingNames(array(values$termIds, "tested term IDs"), "tested term IDs")
  k <- length(terms)
  q <- vapply(array(values$estimates, "joint estimates"), number, 0)
  if (length(q) != k || (!k && !supportsLikelihood))
    .jaspImputationFailure("operand", "Joint estimates must match the tested terms for ", id, ".")
  readCovariance <- function() {
    u <- array(values$covariance, "joint covariance")
    if (length(u) != k)
      .jaspImputationFailure("operand", "Joint covariance must match the tested terms for ", id, ".")
    t(vapply(u, function(row) {
      if (!is.list(row) || !is.null(names(row)) || length(row) != k)
        .jaspImputationFailure("operand", "Incomplete joint covariance matrix for ", id, ".")
      vapply(row, .jaspPoolingOptionalNumber, 0, label = "joint covariance entry")
    }, numeric(k)))
  }
  result <- list(termIds = terms, estimates = q, completeDf = values$completeDf)
  u <- if (supportsLikelihood) tryCatch(readCovariance(), jaspImputationFailure = identity) else readCovariance()
  if (inherits(u, "jaspImputationFailure"))
    result$covarianceFailure <- conditionMessage(u)
  else
    result$covariance <- u
  result
}

.poolJaspJoint <- function(rows, completeDf, conf.level, label) {
  k <- length(rows[[1L]]$termIds)
  if (!k)
    .jaspUndefined("This nested comparison cannot be expressed as a subset of coefficients tested against zero.")
  for (row in rows) {
    if (!is.null(row$covarianceFailure))
      .jaspUndefined("The coefficient-based comparison requires a valid covariance in every retained imputation. ",
                     row$covarianceFailure)
    u <- row$covariance
    if (any(!is.finite(u)) || any(diag(u) <= 0))
      .jaspUndefined("The pooled test requires finite covariances and positive variances in every retained imputation.")
    correlation <- .scaleJaspCovariance(u, sqrt(diag(u)))
    if (any(!is.finite(correlation)) || !isSymmetric(correlation) ||
        inherits(try(chol(correlation), silent = TRUE), "try-error"))
      .jaspUndefined("The covariance of the tested coefficients is asymmetric or singular in a retained imputation.")
  }
  # One restriction: square the pooled t and retain its Barnard-Rubin df.
  if (k == 1L) {
    scalar <- .poolJaspScalar(vapply(rows, function(row) row$estimates[1L], 0),
                              vapply(rows, function(row) sqrt(row$covariance[1L, 1L]), 0),
                              completeDf, NULL)
    f <- scalar$t^2
    if (!is.finite(f))
      .jaspUndefined("The squared pooled t statistic is outside the numerical range.")
    return(list(F = f, df1 = k, df2 = scalar$df, p = scalar$p, method = "Rubin",
                diagnostics = scalar$diagnostics))
  }
  # Multiple restrictions: pool the full covariance with the finite-df D1 test.
  q <- do.call(cbind, lapply(rows, `[[`, "estimates"))
  u <- array(unlist(lapply(rows, `[[`, "covariance"), use.names = FALSE), dim = c(k, k, length(rows)))
  d1 <- .poolJaspD1(q, u, completeDf)
  list(F = d1$F, df1 = k, df2 = d1$v,
       p = stats::pf(d1$F, k, d1$v, lower.tail = FALSE), method = "D1",
       diagnostics = list(restrictions = k, jointRiv = d1$r, denominatorDf = d1$v))
}

.poolJaspD1 <- function(q, u, completeDf) {
  # Apply the same change of units to every imputation and the zero null.
  # D1 is invariant to this rescaling. It keeps the solves well scaled.
  scale <- sqrt(diag(apply(u, c(1L, 2L), mean)))
  q <- q / scale
  u <- .scaleJaspCovariance(u, scale)
  if (any(!is.finite(q)) || any(!is.finite(u)))
    .jaspUndefined("Finite-df D1 operands are outside the numerical range after rescaling.")
  # The numerical kernel used by mice::D1; testConstraints() differentiates even identity constraints.
  kernel <- utils::getFromNamespace(".D1", "mitml")
  d1 <- tryCatch(kernel(Qhat = q, Uhat = u, df.com = completeDf),
                 error = function(e) .jaspUndefined("Finite-df D1 could not be calculated: ", conditionMessage(e)))
  if (!is.finite(d1$F) || d1$F < 0 || !is.finite(d1$v) || d1$v <= 0 || !is.finite(d1$r) || d1$r < 0)
    .jaspUndefined("Finite-df D1 is undefined for ", nrow(q), " tested coefficients with ",
                   ncol(q), " retained imputations (F = ", signif(d1$F, 4),
                   ", denominator df = ", signif(d1$v, 4), ", relative increase in variance = ", signif(d1$r, 4), ").")
  list(F = drop(d1$F), v = d1$v, r = d1$r)
}

.scaleJaspCovariance <- function(covariance, scale) {
  sweep(sweep(covariance, 1L, scale, "/"), 2L, scale, "/")
}

.jaspPoolingRules$jointZero <- list(
  requiredInputs = c("termIds", "estimates", "covariance", "completeDf"),
  statistics = list(F = 0, df1 = 0L, df2 = 0, p = 0, method = ""),
  readInputs = .readJaspJointOperands,
  pool = .poolJaspJoint
)

# Coefficient covariance matrix ----
.jaspPoolingRules$coefficientCovariance <- list(
  requiredInputs = c("estimate", "rowBeta"), nullableInputs = "estimate", allowMissing = TRUE,
  statistics = list(covariance = 0),
  readInputs = function(values, id) {
    if (!is.numeric(values$rowBeta)) .jaspImputationFailure("operand", "Missing coefficient estimate for ", id, ".")
    values
  },
  pool = function(rows, df, level, label) {
    within <- vapply(rows, `[[`, 0, "estimate")
    if (all(is.na(within))) return(list(covariance = NA_real_))
    within <- mean(within)
    between <- stats::cov(vapply(rows, `[[`, 0, "rowBeta"), vapply(rows, `[[`, 0, "columnBeta"))
    inflation <- 1 + 1 / length(rows)
    covariance <- within + inflation * between
    if (!is.finite(covariance) && is.finite(within) && is.finite(between)) {
      # Opposing components can give a finite total even if the inflated term overflows.
      scale <- max(abs(within), abs(between))
      covariance <- (within / scale + inflation * (between / scale)) * scale
    }
    list(covariance = covariance)
  }
)

# Collinearity diagnostics of the combined design ----
# Each model contributes one packed cross-product of its unit-length,
# uncentered design columns. Decompose the average once for the entire block.
.poolJaspCombinedDesign <- function(imputations) {
  job <- imputations[[1L]]
  p <- length(job$keys)
  columns <- lapply(job$columns, function(role) rep(NA_real_, p))
  output <- as.data.frame(c(job$carry, columns), optional = TRUE)
  reasons <- matrix(NA_character_, p, length(columns), dimnames = list(NULL, names(columns)))
  packed <- lapply(imputations, function(run) {
    raw <- run$block[[1L]]
    if (!is.character(raw) || length(raw) != 1L || !nzchar(raw)) return(NULL)
    tryCatch(jsonlite::fromJSON(raw), error = function(e) NULL)
  })
  size <- p * (p + 1) / 2
  unpack <- function(x) {
    gram <- matrix(0, p, p)
    gram[lower.tri(gram, diag = TRUE)] <- x
    gram[upper.tri(gram)] <- t(gram)[upper.tri(gram)]
    gram
  }
  tolerance <- function(lambda) 16 * .Machine$double.eps * p * max(1, lambda)
  valid <- vapply(packed, function(x) {
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != size ||
        any(!is.finite(x)) || any(abs(x) > 1 + 1e-10))
      return(FALSE)
    gram <- unpack(x)
    if (any(abs(diag(gram) - 1) > 1e-10)) return(FALSE)
    lambda <- eigen(gram, symmetric = TRUE, only.values = TRUE)$values
    all(lambda >= -tolerance(lambda))
  }, FALSE)
  if (!all(valid)) {
    reasons[,] <- "A retained imputation lacks a valid scaled design cross-product for this model."
  } else {
    gram <- unpack(Reduce(`+`, packed) / length(packed))
    eig <- eigen(gram, symmetric = TRUE)
    lambda <- eig$values
    tol <- tolerance(lambda)
    if (any(abs(diag(gram) - 1) > 1e-10) || any(lambda < -tol)) {
      reasons[,] <- "The combined matrix is not a scaled design cross-product."
    } else {
      lambda <- pmax(0, lambda)
      resolved <- lambda > tol
      tied <- abs(diff(lambda)) <= tol
      tied <- c(FALSE, tied) | c(tied, FALSE)
      if (all(resolved)) {
        contributions <- sweep(eig$vectors^2, 2L, lambda, "/")
        proportions <- contributions / rowSums(contributions)
      }
      for (field in names(columns)) {
        role <- job$columns[[field]]
        if (role == "eigenvalue") output[[field]] <- lambda
        if (role == "conditionIndex") {
          output[[field]][resolved] <- sqrt(lambda[1L] / lambda[resolved])
          reasons[!resolved, field] <- "The combined design is numerically singular in this dimension."
        }
        if (role == "varianceProportion") {
          if (all(resolved)) {
            output[[field]][!tied] <- proportions[job$declaration$coordinates[[field]], !tied]
            reasons[tied, field] <- "Individual variance proportions are undefined in a repeated eigenspace."
          } else reasons[, field] <- "Variance proportions require a nonsingular combined design."
        }
      }
    }
  }
  if (any(!is.na(reasons))) attr(output, "poolingFailure") <- reasons
  output
}

.jaspPoolingRules$combinedDesign <- list(
  requiredInputs = "scaledCrossproduct", statistics = list(eigenvalue = 0, conditionIndex = 0, varianceProportion = 0),
  poolBlock = .poolJaspCombinedDesign
)

# Nested likelihood-ratio tests (D2) ----
.jaspPoolingRules$likelihoodD2 <- list(
  requiredInputs = c("full", "reduced", "testDf"),
  statistics = list(F = 0, df1 = 0L, df2 = 0, p = 0, method = ""),
  readInputs = function(values, id) {
    if (!is.numeric(values$full) || !is.numeric(values$reduced) || !is.numeric(values$testDf) ||
        !is.finite(values$testDf) || values$testDf < 1 || values$testDf > .Machine$integer.max ||
        values$testDf != trunc(values$testDf))
      .jaspImputationFailure("operand", "Invalid likelihood comparison for ", id, ".")
    values
  },
  pool = function(rows, df, level, label) {
    if (any(!is.finite(vapply(rows, `[[`, 0, "full"))) || any(!is.finite(vapply(rows, `[[`, 0, "reduced"))))
      .jaspUndefined("D2 requires finite full and reference log-likelihoods in every retained imputation.")
    k <- as.integer(rows[[1L]]$testDf)
    lr <- vapply(rows, function(x) {
      delta <- x$full - x$reduced
      if (delta < -64 * .Machine$double.eps * max(1, abs(x$full), abs(x$reduced)))
        .jaspUndefined("The full model has a lower log-likelihood than its nested reference.")
      2 * max(0, delta)
    }, 0)
    if (any(!is.finite(lr)))
      .jaspUndefined("A likelihood-ratio statistic is outside the numerical range.")
    test <- utils::getFromNamespace(".D2", "mitml")(d = lr, k = k)
    equalRatios <- all(lr == lr[1L])
    if (!is.finite(test$F) || !is.finite(test$r) || is.na(test$v) || test$v <= 0 ||
        (!equalRatios && (test$r <= 0 || !is.finite(test$v))))
      .jaspUndefined("D2 could not produce a finite test statistic and a valid denominator df.")
    # mitml::testModels retains finite negative D2 statistics and reports p = 1 for them.
    list(F = test$F, df1 = k, df2 = test$v, p = stats::pf(test$F, k, test$v, lower.tail = FALSE),
         method = "D2", diagnostics = list(d2Restrictions = k, d2Riv = test$r, d2Df = test$v))
  }
)

# The runner selects the Wald or likelihood method after capture.
.jaspPoolingRules$modelComparison <- list(
  requiredInputs = c(.jaspPoolingRules$jointZero$requiredInputs, .jaspPoolingRules$likelihoodD2$requiredInputs),
  nullableInputs = c("full", "reduced"), statistics = .jaspPoolingRules$jointZero$statistics,
  readInputs = function(values, id) {
    values <- .jaspPoolingRules$likelihoodD2$readInputs(values, id)
    # A nested comparison can have valid likelihoods without a zero-coefficient Wald form.
    joint <- .readJaspJointOperands(values, id, supportsLikelihood = TRUE)
    if (length(joint$termIds) && values$testDf != length(joint$termIds))
      .jaspImputationFailure("model", "Likelihood and coefficient restrictions disagree for ", id, ".")
    c(joint, values[c("full", "reduced", "testDf")])
  }
)

# Descriptive summaries ----
.jaspPoolingRules$sampleMean <- list(
  requiredInputs = c("estimate", "stdError", "n"), statistics = list(estimate = 0, se = 0),
  readInputs = function(values, id) {
    if (!is.numeric(values$estimate) || !is.numeric(values$stdError) || values$stdError < 0 ||
        !is.numeric(values$n) || values$n < 2 || values$n != trunc(values$n))
      .jaspImputationFailure("operand", "Invalid descriptive mean, SE or sample size for ", id, ".")
    values$completeDf <- values$n - 1
    values
  },
  pool = function(rows, df, level, label) {
    q <- vapply(rows, `[[`, 0, "estimate")
    se <- vapply(rows, `[[`, 0, "stdError")
    if (all(se == 0)) {
      # A variable can be constant within every completed dataset.
      m <- length(q)
      centered <- .jaspCenteredEstimates(q)
      b <- stats::var(centered$deviations)
      totalSD <- sqrt((1 + 1 / m) * b)
      se <- .jaspReportedSpread(totalSD, centered$scale)
      if (is.na(se))
        .jaspUndefined("The pooled standard error is outside the numerical range.")
      return(list(estimate = centered$estimate, se = se, diagnostics = list(within = 0,
        between = .jaspReportedSpread(sqrt(b), centered$scale, variance = TRUE),
        total = .jaspReportedSpread(totalSD, centered$scale, variance = TRUE), dfcom = df,
        mcse = .jaspReportedSpread(sqrt(b / m), centered$scale),
        mcseRatio = if (b > 0) 1 / sqrt(m + 1) else 0)))
    }
    .poolJaspScalar(q, se, df, NULL)
  }
)

# All generic point summaries operate on the same aligned numeric cells.
.jaspPointRule <- function(method) {
  list(requiredInputs = "estimate", nullableInputs = "estimate", allowMissing = TRUE, statistics = list(estimate = 0),
    readInputs = function(values, id) {
      if (method == "rms" && isTRUE(values$estimate < 0))
        .jaspImputationFailure("operand", "Expected a nonnegative scale for ", id, ".")
      values
    },
    pool = function(rows, df, level, label) {
      x <- vapply(rows, `[[`, 0, "estimate")
      if (all(is.na(x))) return(list(estimate = NA_real_))
      value <- switch(method,
        mean = mean(x),
        rms = {
          scale <- max(x)
          if (scale == 0) 0 else scale * sqrt(mean((x / scale)^2))
        },
        common = {
          if (any(x != x[1L])) .jaspUndefined("Imputations differ on the common value for ", label, ".")
          x[1L]
        })
      list(estimate = value)
    })
}

.jaspPoolingRules$meanPoint <- .jaspPointRule("mean")
.jaspPoolingRules$rmsPoint <- .jaspPointRule("rms")
.jaspPoolingRules$commonValue <- .jaspPointRule("common")

# The analysis supplies the native interpretation once per term. A positive
# cell alone cannot distinguish a signed contrast from an unsigned magnitude.
.jaspPoolingRules$correlationPoint <- list(
  requiredInputs = c("estimate", "scale"), nullableInputs = "estimate", checksMissingInputs = TRUE,
  statistics = list(estimate = 0, method = ""),
  readInputs = function(values, id) {
    .jaspPoolingString(values$scale, "correlation row scale")
    values
  },
  pool = function(rows, df, level, label) {
    scales <- unique(vapply(rows, `[[`, "", "scale"))
    if ("unsupportedFit" %in% scales)
      .jaspUndefined("Part and partial correlation pooling requires an unweighted model with an intercept.")
    if ("redundant" %in% scales)
      .jaspUndefined("Dropping this term leaves the model rank unchanged in a retained imputation.")
    if (length(scales) != 1L || !scales %in% c("signed", "magnitude"))
      .jaspUndefined("The term has no common signed contrast or whole-term magnitude across the retained fits.")
    x <- vapply(rows, `[[`, 0, "estimate")
    if (anyNA(x))
      .jaspUndefined("This value is undefined in at least one retained imputation.")
    if (any(abs(x) > 1) || (scales == "magnitude" && any(x < 0)))
      .jaspUndefined("A correlation lies outside the domain of its declared scale.")
    if (scales == "magnitude")
      return(c(.jaspPoolingRules$rmsPoint$pool(rows, df, level, label), list(method = "rmsPoint")))
    if (any(abs(x) == 1) && !all(x == x[1L]))
      .jaspUndefined("A perfect signed correlation differs from another retained estimate; its Fisher transform is infinite.")
    estimate <- if (abs(x[1L]) == 1) x[1L] else tanh(mean(atanh(x)))
    list(estimate = estimate, method = "fisherZ")
  }
)

# Model R and R-squared on the Fisher scale ----
# Fisher z of the signed square root, without subtracting a rounded root from 1.
.jaspFisherRoot <- function(r2) {
  sign(r2) * (log1p(sqrt(abs(r2))) - log1p(-abs(r2)) / 2)
}

.jaspFisherR2Rule <- function(adjusted) {
  list(requiredInputs = "estimate", statistics = if (adjusted) list(R2 = 0) else list(R = 0, R2 = 0), allowMissing = TRUE,
    readInputs = function(values, id) {
      x <- values$estimate
      if (!is.numeric(x) || x > 1 || (!adjusted && x < 0))
        .jaspImputationFailure("operand", "R-squared outside its declared domain for ", id, ".")
      values
    },
    pool = function(rows, df, level, label) {
      x <- vapply(rows, `[[`, 0, "estimate")
      if (all(x == 1)) return(list(R = 1, R2 = 1))
      if (any(x == 1)) .jaspUndefined("Fisher pooling is undefined for a mixture of perfect and imperfect fits.")
      if (any(abs(x) >= 1))
        .jaspUndefined("R-squared has an undefined Fisher transform in a retained imputation.")
      root <- tanh(mean(.jaspFisherRoot(x)))
      if (root < 0)
        .jaspUndefined("Adjusted R-squared has a negative pooled root; squaring it would reverse its sign.")
      list(R = root, R2 = root^2)
    })
}

.jaspPoolingRules$fisherR2 <- .jaspFisherR2Rule(adjusted = FALSE)
.jaspPoolingRules$adjustedFisherR2 <- .jaspFisherR2Rule(adjusted = TRUE)
