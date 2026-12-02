# Pool JASP syntax output from the same analysis on completed datasets.
# Supply the result envelopes (status and results tables) returned by
# jaspTools::runAnalysisSyntax(), or the original JASP JSON strings or file paths.
# Parse JSON lists with simplifyVector = FALSE. Analysis state is unused.
# The version 1 schema supports unstandardized coefficients and joint tests
# against zero. Finite-df D1 can be undefined with few imputations.
poolJaspResults <- function(results, conf.level = 0.95) {
  if (!is.list(results) || length(results) < 2L)
    stop("Supply at least two completed JASP analyses.", call. = FALSE)
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1)
    stop("conf.level must be between zero and one.", call. = FALSE)

  runs <- lapply(seq_along(results), function(i) {
    tryCatch(.readJaspPoolingData(results[[i]]),
      error = function(e) stop("Imputation ", i, ": ", conditionMessage(e), call. = FALSE))
  })
  reference <- runs[[1L]]
  for (i in seq_along(runs)[-1L]) {
    run <- runs[[i]]
    if (!identical(run$specifications, reference$specifications) ||
        !identical(run$hypotheses, reference$hypotheses) ||
        !identical(lapply(run$models, function(x) sort(x$coefficients$termId)),
                   lapply(reference$models, function(x) sort(x$coefficients$termId))))
      stop("Imputation ", i, " has different model specifications, coefficient identifiers, hypotheses, or complete-data degrees of freedom.", call. = FALSE)
  }

  coefficients <- lapply(names(reference$models), function(modelId) {
    models <- lapply(runs, function(run) run$models[[modelId]])
    model <- models[[1L]]
    terms <- model$coefficients
    pooled <- lapply(terms$termId, function(termId) {
      q <- vapply(models, function(x) x$coefficients$estimate[match(termId, x$coefficients$termId)], 0)
      u <- vapply(models, function(x) x$coefficients$stdError[match(termId, x$coefficients$termId)]^2, 0)
      mice::pool.scalar(q, u, n = model$completeDf + nrow(terms), k = nrow(terms))
    })
    estimate <- vapply(pooled, `[[`, 0, "qbar")
    se <- sqrt(vapply(pooled, `[[`, 0, "t"))
    df <- vapply(pooled, `[[`, 0, "df")
    statistic <- estimate / se
    margin <- stats::qt((1 + conf.level) / 2, df) * se
    data.frame(
      model = model$label, modelId = modelId, name = terms$name, termId = terms$termId,
      unstandCoeff = estimate, SE = se, t = statistic, df = df,
      p = 2 * stats::pt(abs(statistic), df, lower.tail = FALSE),
      lower = estimate - margin, upper = estimate + margin
    )
  })
  coefficients <- do.call(rbind, coefficients)

  hypotheses <- reference$hypotheses
  tests <- data.frame(
    model = character(), modelId = character(), hypothesisId = character(), referenceModelId = character(),
    F = numeric(), df1 = integer(), df2 = numeric(), p = numeric(), method = character()
  )
  for (i in seq_len(nrow(hypotheses))) {
    test <- hypotheses[i, ]
    model <- reference$models[[test$modelId]]
    termIds <- test$termIds[[1L]]
    if (length(termIds) == 1L) {
      row <- coefficients[coefficients$modelId == test$modelId & coefficients$termId == termIds, ]
      f <- row$t^2
      df <- row$df
      p <- row$p
      method <- "Rubin"
    } else {
      models <- lapply(runs, function(run) run$models[[test$modelId]])
      q <- do.call(cbind, lapply(models, function(x) x$coefficients$estimate[match(termIds, x$coefficients$termId)]))
      u <- array(unlist(lapply(models, function(x) x$covariance[termIds, termIds]), use.names = FALSE),
                 dim = c(length(termIds), length(termIds), length(models)))
      d1 <- .poolJaspD1(q, u, model$completeDf, test$hypothesisId)
      f <- d1$F
      df <- d1$v
      p <- stats::pf(f, length(termIds), df, lower.tail = FALSE)
      method <- "D1"
    }
    tests <- rbind(tests, data.frame(
      model = model$label, modelId = test$modelId, hypothesisId = test$hypothesisId,
      referenceModelId = test$referenceModelId, F = f, df1 = length(termIds),
      df2 = df, p = p, method = method
    ))
  }

  list(coefficients = coefficients,
       overall = tests[hypotheses$role == "overall", ],
       blockChange = tests[hypotheses$role == "blockChange", ])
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

.readJaspPoolingData <- function(result) {
  if (is.character(result) && length(result) == 1L)
    result <- jsonlite::fromJSON(result, simplifyVector = FALSE)
  if (!is.list(result) || !identical(result$status, "complete"))
    stop("The JASP analysis did not complete successfully.")

  # Table IDs define the roles. JASP prefixes each ID with its container path.
  findTables <- function(nodes) {
    nodes <- Filter(is.list, nodes)
    tables <- Filter(function(node) !is.null(node$schema), nodes)
    for (node in nodes)
      tables <- c(tables, findTables(node$collection))
    tables
  }
  tables <- findTables(result$results)
  readRows <- function(id, strings, numbers = character()) {
    matches <- Filter(function(table) isTRUE(grepl(paste0("(^|_)", id, "$"), table$name)), tables)
    if (length(matches) != 1L || identical(matches[[1L]]$status, "error"))
      stop("Expected one successful pooling table ", id, ". Run the analysis with pooling data enabled.")
    table <- matches[[1L]]
    types <- stats::setNames(c(rep(list(""), length(strings)), rep(list(0), length(numbers))),
                            c(strings, numbers))
    as.data.frame(lapply(names(types), function(field) {
      vapply(table$data, `[[`, types[[field]], field, USE.NAMES = FALSE)
    }) |> stats::setNames(names(types)))
  }
  models <- readRows("miModels", c("analysis", "modelId", "model", "scale", "specification", "hypothesisIds"),
                     c("schemaVersion", "modelOrder", "completeDf", "coefficientCount"))
  terms <- readRows("miCoefficients", c("modelId", "termId", "name"), c("termOrder", "estimate", "stdError"))
  covariance <- readRows("miCovariance", c("modelId", "rowTermId", "columnTermId"), "covariance")
  tests <- readRows("miHypotheses", c("hypothesisId", "role", "modelId", "referenceModelId", "termIds"),
                    c("df1", "df2"))

  if (!nrow(models) || anyDuplicated(models$modelId) || anyDuplicated(models$modelOrder) ||
      length(unique(models$analysis)) != 1L ||
      !all(models$schemaVersion == 1 & models$scale == "unstandardized") ||
      !all(is.finite(models$completeDf) & models$completeDf > 0 & models$completeDf %% 1 == 0) ||
      !all(c(terms$modelId, covariance$modelId, tests$modelId) %in% models$modelId))
    stop("Invalid model metadata or complete-data degrees of freedom.")
  models <- models[order(models$modelOrder), ]
  rownames(models) <- models$modelId

  byModel <- lapply(models$modelId, function(id) {
    coefs <- terms[terms$modelId == id, ]
    coefs <- coefs[order(coefs$termOrder), ]
    ids <- coefs$termId
    if (!length(ids) || length(ids) != models[id, "coefficientCount"] ||
        anyDuplicated(ids) || anyDuplicated(coefs$termOrder) ||
        !all(is.finite(coefs$estimate) & is.finite(coefs$stdError) & coefs$stdError > 0))
      stop("Missing, duplicated, or unestimable coefficients for model ", id, ".")
    cov <- covariance[covariance$modelId == id, ]
    index <- cbind(match(cov$rowTermId, ids), match(cov$columnTermId, ids))
    if (nrow(cov) != length(ids)^2 || anyNA(index) || anyDuplicated(index, MARGIN = 1L) ||
        !all(is.finite(cov$covariance)))
      stop("Incomplete or invalid covariance for model ", id, ".")
    within <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
    within[index] <- cov$covariance
    if (any(diag(within) <= 0) || any(abs(sqrt(diag(within)) / coefs$stdError - 1) > sqrt(.Machine$double.eps)))
      stop("Coefficient variances do not match standard errors for model ", id, ".")
    correlation <- .scaleJaspCovariance(within, coefs$stdError)
    if (!isSymmetric(correlation) || inherits(try(chol(correlation), silent = TRUE), "try-error"))
      stop("Invalid coefficient covariance matrix for model ", id, ".")
    expected <- jsonlite::parse_json(models[id, "hypothesisIds"], simplifyVector = TRUE)
    if (!identical(sort(as.character(expected)), sort(tests$hypothesisId[tests$modelId == id])))
      stop("Missing or unexpected hypothesis identifiers for model ", id, ".")
    list(label = models[id, "model"], completeDf = models[id, "completeDf"],
         coefficients = coefs, covariance = within)
  }) |> stats::setNames(models$modelId)

  blockTests <- tests$role == "blockChange"
  previousIds <- c("", head(models$modelId, -1L))[match(tests$modelId[blockTests], models$modelId)]
  if (anyDuplicated(tests$hypothesisId) || !all(tests$role %in% c("overall", "blockChange")) ||
      !all(tests$referenceModelId[!blockTests] == "") ||
      !all(nzchar(previousIds) & tests$referenceModelId[blockTests] == previousIds))
    stop("Invalid model hypothesis identifiers.")
  tests <- tests[order(match(tests$modelId, models$modelId), tests$role, tests$hypothesisId), ]
  rownames(tests) <- tests$hypothesisId
  tests$termIds <- lapply(seq_len(nrow(tests)), function(i) {
    model <- byModel[[tests$modelId[i]]]
    ids <- jsonlite::parse_json(tests$termIds[i], simplifyVector = TRUE)
    if (!is.character(ids) || !length(ids) || anyDuplicated(ids) ||
        !all(ids %in% model$coefficients$termId) ||
        !isTRUE(tests$df1[i] == length(ids)) || !isTRUE(tests$df2[i] == model$completeDf))
      stop("Invalid coefficient membership or degrees of freedom for hypothesis ", tests$hypothesisId[i], ".")
    sort(ids)
  })
  list(specifications = models[names(models) != "model"], models = byModel, hypotheses = tests)
}
