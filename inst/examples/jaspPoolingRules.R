# Each rule declares its required inputs, the checks applied to each imputation,
# the statistics it returns, and how to combine matched rows.
.jaspPoolingRules <- list()

# Scalar estimates and confidence intervals (Rubin) ----
# Use a scalar estimate, its within-imputation SE and the complete-data residual df.
.poolJaspScalar <- function(q, withinSE, completeDf, conf.level, label) {
  # Center and change units before squaring SEs. Both variance components then
  # retain their precision even for a parameter reported in very small units.
  estimate <- mean(q)
  deviations <- q - estimate
  scale <- max(abs(deviations), withinSE)
  pooled <- mice::pool.scalar(deviations / scale, (withinSE / scale)^2, n = completeDf, k = 0L)
  if (!is.finite(pooled$t) || pooled$t <= 0 || !is.finite(pooled$df) || pooled$df <= 0)
    stop("Scalar pooling is undefined for ", label, ".", call. = FALSE)
  se <- sqrt(pooled$t) * scale
  t <- estimate / se
  result <- list(estimate = estimate, se = se, t = t, df = pooled$df,
                 p = 2 * stats::pt(abs(t), pooled$df, lower.tail = FALSE))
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
    .poolJaspScalar(vapply(rows, `[[`, 0, "estimate"), vapply(rows, `[[`, 0, "stdError"), df, level, label)
  }
)

# Joint zero hypotheses ----
# Test the registered terms against zero. The term IDs, estimates, covariance and
# complete-data df must describe the same hypothesis in every imputation.
.readJaspJointOperands <- function(values, id) {
  array <- function(value, label) {
    result <- jsonlite::parse_json(.jaspPoolingString(value, label))
    if (!is.list(result) || !is.null(names(result)))
      stop("Expected a JSON array for ", label, " in ", id, ".")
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
  u <- array(values$covariance, "joint covariance")
  if (!k || length(q) != k || length(u) != k)
    .jaspImputationFailure("operand", "Joint estimates and covariance must match the tested terms for ", id, ".")
  u <- t(vapply(u, function(row) {
    if (!is.list(row) || !is.null(names(row)) || length(row) != k)
      .jaspImputationFailure("operand", "Incomplete joint covariance matrix for ", id, ".")
    vapply(row, number, 0)
  }, numeric(k)))
  if (any(diag(u) <= 0))
    .jaspImputationFailure("operand", "Joint covariance must have positive variances for ", id, ".")
  correlation <- .scaleJaspCovariance(u, sqrt(diag(u)))
  if (!isSymmetric(correlation) || inherits(try(chol(correlation), silent = TRUE), "try-error"))
    .jaspImputationFailure("operand", "Joint covariance must be symmetric and positive definite for ", id, ".")
  list(termIds = terms, estimates = q, covariance = u,
       completeDf = values$completeDf)
}

.poolJaspJoint <- function(rows, completeDf, conf.level, label) {
  k <- length(rows[[1L]]$termIds)
  # One restriction: square the pooled t and retain its Barnard-Rubin df.
  if (k == 1L) {
    scalar <- .poolJaspScalar(vapply(rows, function(row) row$estimates[1L], 0),
                              vapply(rows, function(row) sqrt(row$covariance[1L, 1L]), 0),
                              completeDf, NULL, label)
    f <- scalar$t^2
    if (!is.finite(f))
      stop("The joint test is outside the numerical range for ", label, ".", call. = FALSE)
    return(list(F = f, df1 = k, df2 = scalar$df, p = scalar$p, method = "Rubin"))
  }
  # Multiple restrictions: pool the full covariance with the finite-df D1 test.
  q <- do.call(cbind, lapply(rows, `[[`, "estimates"))
  u <- array(unlist(lapply(rows, `[[`, "covariance"), use.names = FALSE), dim = c(k, k, length(rows)))
  d1 <- .poolJaspD1(q, u, completeDf, label)
  list(F = d1$F, df1 = k, df2 = d1$v,
       p = stats::pf(d1$F, k, d1$v, lower.tail = FALSE), method = "D1")
}

.poolJaspD1 <- function(q, u, completeDf, hypothesisId) {
  # Apply the same change of units to every imputation and the zero null.
  # D1 is invariant to this rescaling. It keeps the solves well scaled.
  scale <- sqrt(diag(apply(u, c(1L, 2L), mean)))
  q <- q / scale
  u <- .scaleJaspCovariance(u, scale)
  # The numerical kernel used by mice::D1; testConstraints() differentiates even identity constraints.
  d1 <- utils::getFromNamespace(".D1", "mitml")(Qhat = q, Uhat = u, df.com = completeDf)
  if (!is.finite(d1$F) || d1$F < 0 || !is.finite(d1$v) || d1$v <= 0)
    stop("Finite-df D1 is undefined for hypothesis ", hypothesisId, " with ",
         nrow(q), " coefficients and ", ncol(q), " imputations.", call. = FALSE)
  list(F = drop(d1$F), v = d1$v)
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

# Descriptive summaries ----
# Use the arithmetic mean for point-only summaries, commonValue for quantities
# such as total df, and the root mean square for a residual standard error.
.jaspPoolingRules$meanPoint <- list(
  requiredInputs = "estimate", nullableInputs = "estimate", allowMissing = TRUE,
  statistics = list(estimate = 0),
  readInputs = function(values, id) values,
  pool = function(rows, df, level, label) {
    list(estimate = mean(vapply(rows, `[[`, 0, "estimate")))
  }
)

.jaspPoolingRules$commonValue <- list(
  requiredInputs = "estimate", statistics = list(estimate = 0),
  readInputs = function(values, id) {
    if (!is.numeric(values$estimate)) .jaspImputationFailure("operand", "Expected a numeric value for ", id, ".")
    values
  },
  pool = function(rows, df, level, label) {
    x <- vapply(rows, `[[`, 0, "estimate")
    if (any(x != x[1L])) stop("Imputations differ on the common value for ", label, ".")
    list(estimate = x[1L])
  }
)

.jaspPoolingRules$rmsPoint <- list(
  requiredInputs = "estimate", statistics = list(estimate = 0),
  readInputs = function(values, id) {
    if (!is.numeric(values$estimate) || values$estimate < 0)
      .jaspImputationFailure("operand", "Expected a nonnegative scale for ", id, ".")
    values
  },
  pool = function(rows, df, level, label) {
    x <- vapply(rows, `[[`, 0, "estimate")
    scale <- max(x)
    list(estimate = if (scale == 0) 0 else scale * sqrt(mean((x / scale)^2)))
  }
)

# Model R and R-squared on the Fisher scale ----
# Fisher z of the signed square root, without subtracting a rounded root from 1.
.jaspFisherRoot <- function(r2) {
  sign(r2) * (log1p(sqrt(abs(r2))) - log1p(-abs(r2)) / 2)
}

.jaspPoolingRules$fisherR2 <- list(
  requiredInputs = "R2", allowMissing = TRUE,
  statistics = list(R = 0, R2 = 0),
  readInputs = function(values, id) {
    if (!is.numeric(values$R2) || values$R2 < 0 || values$R2 > 1)
      .jaspImputationFailure("operand", "Expected R-squared between zero and one for ", id, ".")
    values
  },
  pool = function(rows, df, level, label) {
    r2 <- vapply(rows, `[[`, 0, "R2")
    if (any(r2 == 1)) {
      r <- if (all(r2 == 1)) 1 else NA_real_
    } else {
      r <- tanh(mean(.jaspFisherRoot(r2)))
    }
    list(R = r, R2 = r^2)
  }
)

.jaspPoolingRules$adjustedFisherR2 <- list(
  requiredInputs = "estimate", statistics = list(estimate = 0), allowMissing = TRUE,
  readInputs = function(values, id) {
    if (!is.numeric(values$estimate) || values$estimate > 1)
      .jaspImputationFailure("operand", "Expected adjusted R-squared at or below one for ", id, ".")
    values
  },
  pool = function(rows, df, level, label) {
    x <- vapply(rows, `[[`, 0, "estimate")
    estimate <- NA_real_
    if (all(x == 1)) {
      estimate <- 1
    } else if (all(abs(x) < 1)) {
      r <- tanh(mean(.jaspFisherRoot(x)))
      # mice squares this signed root. Only report it when squaring preserves its sign.
      if (r >= 0) estimate <- r^2
    }
    list(estimate = estimate)
  }
)
