# Compatibility for unmarked version 1 linear regression envelopes.
.readJaspPoolingV1 <- function(tables) {
  layout <- list()
  readRows <- function(id, strings, numbers = character()) {
    matches <- Filter(function(table) isTRUE(grepl(paste0("(^|_)", id, "$"), table$name)), tables)
    if (length(matches) != 1L || identical(matches[[1L]]$status, "error"))
      stop("No pooling metadata descriptor or complete version 1 pooling tables were found.")
    table <- matches[[1L]]
    layout[[id]] <<- lapply(table$data, function(row) row[strings])
    types <- stats::setNames(c(rep(list(""), length(strings)), rep(list(0), length(numbers))),
                            c(strings, numbers))
    as.data.frame(lapply(names(types), function(field) {
      vapply(table$data, `[[`, types[[field]], field, USE.NAMES = FALSE)
    }) |> stats::setNames(names(types)))
  }
  models <- readRows("miModels", c("analysis", "modelId", "model", "scale", "specification", "hypothesisIds"),
                     c("schemaVersion", "modelOrder", "completeDf", "coefficientCount"))
  if (!nrow(models) || !all(models$schemaVersion == 1))
    stop("No pooling metadata descriptor was found. Only version 1 envelopes can be read without a descriptor.")
  terms <- readRows("miCoefficients", c("modelId", "termId", "name"), c("termOrder", "estimate", "stdError"))
  covariance <- readRows("miCovariance", c("modelId", "rowTermId", "columnTermId"), "covariance")
  tests <- readRows("miHypotheses", c("hypothesisId", "role", "modelId", "referenceModelId", "termIds"),
                    c("df1", "df2"))

  if (!nrow(models) || anyDuplicated(models$modelId) || anyDuplicated(models$modelOrder) ||
      length(unique(models$analysis)) != 1L ||
      !all(models$scale == "unstandardized") ||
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
      .jaspImputationFailure("model", "Missing, duplicated, or unestimable coefficients for model ", id, ".")
    cov <- covariance[covariance$modelId == id, ]
    index <- cbind(match(cov$rowTermId, ids), match(cov$columnTermId, ids))
    if (nrow(cov) != length(ids)^2 || anyNA(index) || anyDuplicated(index, MARGIN = 1L) ||
        !all(is.finite(cov$covariance)))
      .jaspImputationFailure("operand", "Incomplete or invalid covariance for model ", id, ".")
    within <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
    within[index] <- cov$covariance
    if (any(diag(within) <= 0) || any(abs(sqrt(diag(within)) / coefs$stdError - 1) > sqrt(.Machine$double.eps)))
      .jaspImputationFailure("operand", "Coefficient variances do not match standard errors for model ", id, ".")
    correlation <- .scaleJaspCovariance(within, coefs$stdError)
    if (!isSymmetric(correlation) || inherits(try(chol(correlation), silent = TRUE), "try-error"))
      .jaspImputationFailure("operand", "Invalid coefficient covariance matrix for model ", id, ".")
    expected <- jsonlite::parse_json(models[id, "hypothesisIds"], simplifyVector = TRUE)
    if (!identical(sort(as.character(expected)), sort(tests$hypothesisId[tests$modelId == id])))
      .jaspImputationFailure("rows", "Missing or unexpected hypothesis identifiers for model ", id, ".")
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
    ids
  })
  job <- function(rule, rows, keys, columns, carry) {
    list(declaration = list(version = 1L), layout = layout, rule = rule, rows = rows, keys = keys,
         columns = columns, carry = carry)
  }
  identity <- function(id) as.list(models[id, setdiff(names(models), "model")])
  scalars <- do.call(rbind, lapply(byModel, function(model) {
    data.frame(model = model$label, model$coefficients)
  }))
  scalarRows <- lapply(seq_len(nrow(scalars)), function(i) {
    row <- scalars[i, ]
    list(estimate = row$estimate, stdError = row$stdError, completeDf = byModel[[row$modelId]]$completeDf,
         identity = identity(row$modelId))
  })
  scalarKeys <- vapply(seq_len(nrow(scalars)), function(i) .jaspPoolingKey(as.list(scalars[i, c("modelId", "termId")])), "")
  coefficients <- job("rubinScalar", scalarRows, scalarKeys,
                      c(unstandCoeff = "estimate", SE = "se", t = "t", df = "df", p = "p", lower = "lower", upper = "upper"),
                      as.list(scalars[c("model", "modelId", "name", "termId")]))
  joint <- function(role) {
    selected <- tests[tests$role == role, ]
    rows <- lapply(seq_len(nrow(selected)), function(i) {
      test <- selected[i, ]
      model <- byModel[[test$modelId]]
      terms <- test$termIds[[1L]]
      idx <- match(terms, model$coefficients$termId)
      covariance <- model$covariance[terms, terms, drop = FALSE]
      if (length(terms) == 1L)
        covariance[1L, 1L] <- model$coefficients$stdError[idx]^2
      list(termIds = terms, estimates = model$coefficients$estimate[idx], covariance = covariance,
           completeDf = model$completeDf, identity = c(identity(test$modelId), reference = test$referenceModelId))
    })
    carry <- as.list(selected[c("modelId", "hypothesisId", "referenceModelId")])
    carry <- c(list(model = vapply(selected$modelId, function(id) byModel[[id]]$label, "", USE.NAMES = FALSE)), carry)
    statistics <- c("F", "df1", "df2", "p", "method")
    job("jointZero", rows, selected$hypothesisId, stats::setNames(statistics, statistics), carry)
  }
  list(coefficients = coefficients, overall = joint("overall"), blockChange = joint("blockChange"))
}
