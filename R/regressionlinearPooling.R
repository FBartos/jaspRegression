.linregCheckPoolingOptions <- function(options, nCases, nComplete) {
  if (!identical(options$method, "enter") || isTRUE(options$coefficientBootstrap) ||
      isTRUE(options$optimizationSolutionTable) || isTRUE(options$optimizationPlot))
    .quitAnalysis(gettext("Multiple-imputation pooling requires the Enter method and ordinary coefficient estimates. Turn off bootstrapping and the response optimizer."))

  if (!identical(nCases, nComplete))
    .quitAnalysis(gettext("Multiple-imputation pooling requires complete data for the assigned variables."))
}

.linregPoolingData <- function(model, options) {
  if (length(model) == 0L)
    .quitAnalysis(gettext("Multiple-imputation pooling requires at least one fitted model."))

  ids <- vapply(model, function(x) paste0("model", x$number - 1L), "")
  coefficients <- overall <- blockChange <- vector("list", length(model))

  previousIds <- character()
  previousDesign <- NULL
  for (i in seq_along(model)) {
    fit <- model[[i]]$fit
    estimates <- stats::coef(fit)
    within <- stats::vcov(fit)
    df <- stats::df.residual(fit)
    if (df <= 0L || any(!is.finite(estimates)) || any(!is.finite(within)) || any(diag(within) <= 0))
      .quitAnalysis(gettext("Multiple-imputation pooling requires estimable coefficients and positive residual variance and degrees of freedom in every model."))

    termIds <- decodeColNames(names(estimates))
    if (anyDuplicated(termIds))
      .quitAnalysis(gettext("Multiple-imputation pooling requires distinct coefficient identifiers within each model."))

    fields <- list(.miModelId = ids[i], .miSpecification = .linregPoolingSpecification(fit, options),
                   .miCompleteDf = df)
    if (isTRUE(options$coefficientEstimate))
      coefficients[[i]] <- lapply(termIds, function(term) c(fields, list(.miTermId = term)))

    hypothesis <- function(role, tested, referenceId = "") {
      if (!length(tested))
        return(c(fields, list(.miRole = "skip")))
      index <- match(tested, termIds)
      selected <- within[index, index, drop = FALSE]
      if (length(tested) == 1L)
        selected[1L, 1L] <- model[[i]]$summary$coefficients[index, "Std. Error"]^2
      c(fields, list(
        .miHypothesisId = paste(ids[i], role, sep = ":"), .miRole = role,
        .miReferenceModelId = referenceId, .miTermIds = as.character(jsonlite::toJSON(tested)),
        .miEstimates = as.character(jsonlite::toJSON(unname(estimates[index]), digits = I(17))),
        .miCovariance = as.character(jsonlite::toJSON(unname(selected), digits = I(17)))
      ))
    }

    if (isTRUE(options$modelFit))
      overall[[i]] <- hypothesis("overall", setdiff(termIds, "(Intercept)"))

    # A nested block must retain the same design for all shared coefficients.
    # In particular, adding a factor may change the coding of another term.
    design <- fit$x
    if (i == 1L) {
      # The ordinary summary compares the first block with the initial null model.
      blockChange[[i]] <- hypothesis("blockChange", setdiff(termIds, "(Intercept)"))
    } else {
      shared <- match(previousIds, termIds)
      if (anyNA(shared) || !identical(as.vector(previousDesign), as.vector(design[, shared, drop = FALSE])))
        .quitAnalysis(gettext("Multiple-imputation pooling requires consecutive models to be nested with the same coding for shared coefficients."))

      blockChange[[i]] <- hypothesis("blockChange", setdiff(termIds, previousIds), ids[i - 1L])
    }
    previousIds <- termIds
    previousDesign <- design
  }

  if (isTRUE(options$coefficientEstimate)) {
    rows <- unlist(coefficients, recursive = FALSE)
    coefficientRule <- list(
      id = "coefficients", rule = "rubinScalar", keys = list(".miModelId", ".miTermId"),
      identity = list(".miSpecification"),
      expectedKeys = lapply(rows, function(row) list(row$.miModelId, row$.miTermId)),
      inputs = list(estimate = "unstandCoeff", stdError = "SE", completeDf = ".miCompleteDf"),
      carry = list(model = "model", modelId = ".miModelId", name = "name", termId = ".miTermId"),
      columns = list(unstandCoeff = "estimate", SE = "se", t = "t", df = "df", p = "p",
                     lower = "lower", upper = "upper"),
      display = list(labels = list("model", "name"),
                     cells = list(unstandCoeff = "unstandCoeff", SE = "SE", t = "t", p = "p", lower = "lower", upper = "upper"))
    )
    if (isTRUE(options$coefficientCi))
      coefficientRule$display$confLevel <- options$coefficientCiLevel
    standardizedRule <- c(coefficientRule[c("keys", "identity", "expectedKeys", "carry")], list(
      id = "standardized", rule = "meanPoint", inputs = list(estimate = "standCoeff"),
      columns = list(standCoeff = "estimate"),
      display = list(labels = list("model", "name"), cells = list(standCoeff = "standCoeff"))
    ))
    coefficients[[1L]][[1L]]$.miPooling <- .jaspPoolingDescriptor(coefficientRule, standardizedRule)
  }

  hypothesisRule <- function(role, rows, display) {
    eligible <- Filter(function(row) identical(row$.miRole, role), rows)
    list(
      id = role, rule = "jointZero", keys = list(".miHypothesisId"),
      identity = list(".miSpecification", ".miModelId", ".miReferenceModelId"),
      where = list(field = ".miRole", value = role),
      expectedKeys = lapply(eligible, function(row) list(row$.miHypothesisId)),
      inputs = list(termIds = ".miTermIds", estimates = ".miEstimates", covariance = ".miCovariance",
                    completeDf = ".miCompleteDf"),
      carry = list(model = "model", modelId = ".miModelId", hypothesisId = ".miHypothesisId",
                   referenceModelId = ".miReferenceModelId"),
      columns = list(F = "F", df1 = "df1", df2 = "df2", p = "p", method = "method"),
      display = display
    )
  }
  summaryRules <- list(hypothesisRule("blockChange", blockChange, list(
    labels = list("model"), cells = list(Fc = "F", df1 = "df1", df2 = "df2", p = "p")
  )))
  summaryPoint <- function(id, rule, field) {
    list(id = id, rule = rule, keys = list(".miModelId"), identity = list(".miSpecification", ".miCompleteDf"),
         expectedKeys = unname(lapply(ids, list)), inputs = list(estimate = field),
         carry = list(model = "model", modelId = ".miModelId"), columns = setNames(list("estimate"), field),
         display = list(labels = list("model"), cells = setNames(list(field), field)))
  }
  summaryRules$rmse <- summaryPoint("residualScale", "rmsPoint", "RMSE")
  summaryRules$rmse$display$note <- "RMSE is the square root of the average within-imputation residual variance."
  if (isTRUE(options$interceptTerm) && identical(options$weights, "")) {
    summaryRules$rSquared <- list(
      id = "modelFit", rule = "fisherR2", keys = list(".miModelId"),
      identity = list(".miSpecification", ".miCompleteDf"),
      expectedKeys = unname(lapply(ids, list)), inputs = list(R2 = "R2"),
      carry = list(model = "model", modelId = ".miModelId"), columns = list(R = "R", R2 = "R2"),
      display = list(labels = list("model"), cells = list(R = "R", R2 = "R2"))
    )
    summaryRules$adjusted <- summaryPoint("adjustedFit", "adjustedFisherR2", "adjR2")
    summaryRules$adjusted$display$note <- "Adjusted R-squared uses Fisher z pooling of signed square roots."
  }
  blockChange[[1L]]$.miPooling <- do.call(.jaspPoolingDescriptor, unname(summaryRules))
  anovaRows <- if (isTRUE(options$modelFit)) .linregGetIndicesOfModelsWithPredictors(model, options)
  if (length(anovaRows)) {
    anovaPoint <- function(id, field) {
      expected <- unlist(lapply(ids[anovaRows], function(modelId)
        lapply(c("regression", "residual", "total"), function(row) list(modelId, row))), recursive = FALSE)
      list(id = id, rule = "meanPoint", keys = list(".miModelId", ".miRow"), expectedKeys = unname(expected),
           identity = list(".miSpecification", ".miCompleteDf", "df"), inputs = list(estimate = field),
           carry = list(modelId = ".miModelId", row = ".miRow"), columns = setNames(list("estimate"), field),
           display = list(labels = list("model", "cases"), cells = setNames(list(field), field),
                          note = "Sums and mean squares are averages across imputations. The residual df belongs to the pooled F test. Dividing the displayed mean squares does not give the pooled F, and dividing regression by total sums of squares does not give the pooled R-squared."))
    }
    overallRule <- hypothesisRule("overall", overall[anovaRows], list(
      labels = list("model", "cases"), cells = list(F = "F", p = "p", df = "df1"),
      related = list(list(where = list(field = ".miRow", value = "residual"),
                          by = list(.miModelId = "modelId"), cells = list(df = "df2")))
    ))
    totalDf <- list(id = "totalDf", rule = "commonValue", keys = list(".miModelId"),
                    where = list(field = ".miRow", value = "total"),
                    expectedKeys = unname(lapply(ids[anovaRows], list)), identity = list(".miSpecification"),
                    inputs = list(estimate = "df"), columns = list(df = "estimate"),
                    carry = list(modelId = ".miModelId"),
                    display = list(labels = list("model", "cases"), cells = list(df = "df")))
    overall[[anovaRows[1L]]]$.miPooling <- .jaspPoolingDescriptor(overallRule, anovaPoint("sumSquares", "SS"),
                                                                anovaPoint("meanSquares", "MS"), totalDf)
  } else {
    overall <- NULL
  }
  list(coefficient = if (isTRUE(options$coefficientEstimate)) coefficients,
       blockChange = blockChange, overall = overall)
}

.linregPoolingSpecification <- function(fit, options) {
  terms <- stats::terms(fit)
  classes <- attr(terms, "dataClasses")
  designTerms <- attr(terms, "factors")
  if (length(designTerms))
    dimnames(designTerms) <- lapply(dimnames(designTerms), decodeColNames)

  factorCoding <- lapply(names(fit$xlevels), function(variable) {
    contrast <- stats::contrasts(fit$model[[variable]])
    list(variable = decodeColNames(variable), levels = as.list(fit$xlevels[[variable]]),
         contrast = contrast)
  })

  as.character(jsonlite::toJSON(list(
    response = decodeColNames(options$dependent), weights = decodeColNames(options$weights),
    weightHash = if (!is.null(fit$weights)) digest::digest(as.double(fit$weights), algo = "sha256", serializeVersion = 2L),
    intercept = attr(terms, "intercept") == 1L,
    variableClasses = as.list(stats::setNames(classes, decodeColNames(names(classes)))),
    designTerms = list(variables = as.list(rownames(designTerms)), terms = as.list(colnames(designTerms)),
                       coding = designTerms),
    factorCoding = factorCoding
  ), auto_unbox = TRUE, digits = NA))
}

.linregAddPoolingColumns <- function(table, fields) {
  for (field in c(".miPooling", ".miModelId", ".miSpecification", ".miCompleteDf", fields))
    table$addColumnInfo(name = field, type = if (field == ".miCompleteDf") "integer" else "string")
}
