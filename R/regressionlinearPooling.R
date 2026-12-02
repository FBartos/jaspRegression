.linregCheckPoolingOptions <- function(options, nCases, nComplete) {
  if (!identical(options$method, "enter") || isTRUE(options$coefficientBootstrap) ||
      isTRUE(options$optimizationSolutionTable) || isTRUE(options$optimizationPlot))
    .quitAnalysis(gettext("Multiple-imputation pooling requires the Enter method and ordinary coefficient estimates. Turn off bootstrapping and the response optimizer."))

  if (!identical(nCases, nComplete))
    .quitAnalysis(gettext("Multiple-imputation pooling requires complete data for the assigned variables."))
}

.linregCreatePoolingTables <- function(modelContainer, model, options) {
  if (length(model) == 0L)
    .quitAnalysis(gettext("Multiple-imputation pooling requires at least one fitted model."))

  ids <- vapply(model, function(x) paste0("model", x$number - 1L), "")
  models <- coefficients <- covariance <- vector("list", length(model))
  hypotheses <- data.frame(
    hypothesisId = character(), role = character(), modelId = character(),
    referenceModelId = character(), termIds = character(), df1 = integer(),
    df2 = integer(), F = numeric(), p = numeric()
  )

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

    models[[i]] <- data.frame(
      schemaVersion = 1L, analysis = "RegressionLinear", modelId = ids[i],
      model = model[[i]]$title, modelOrder = model[[i]]$number,
      scale = "unstandardized", completeDf = df,
      specification = .linregPoolingSpecification(fit, options)
    )
    labels <- decodeColNames(.linregMakePrettyNames(fit))
    labels[termIds == "(Intercept)"] <- gettext("(Intercept)")
    coefficients[[i]] <- data.frame(
      modelId = ids[i], termId = termIds, name = labels, termOrder = seq_along(termIds),
      estimate = unname(estimates), stdError = unname(model[[i]]$summary$coefficients[, "Std. Error"])
    )
    dimnames(within) <- list(termIds, termIds)
    covariance[[i]] <- data.frame(
      modelId = ids[i], rowTermId = rep(termIds, length(termIds)),
      columnTermId = rep(termIds, each = length(termIds)), covariance = as.vector(within)
    )

    appendTest <- function(role, tested, referenceId = "") {
      q <- estimates[match(tested, termIds)]
      k <- length(q)
      f <- drop(crossprod(q, solve(within[tested, tested, drop = FALSE], q))) / k
      data.frame(
        hypothesisId = paste(ids[i], role, sep = ":"), role = role, modelId = ids[i],
        referenceModelId = referenceId, termIds = as.character(jsonlite::toJSON(tested)),
        df1 = k, df2 = df, F = f, p = stats::pf(f, k, df, lower.tail = FALSE)
      )
    }

    overallIds <- setdiff(termIds, "(Intercept)")
    if (length(overallIds))
      hypotheses <- rbind(hypotheses, appendTest("overall", overallIds))

    # A nested block must retain the same design for all shared coefficients.
    # In particular, adding a factor may change the coding of another term.
    design <- fit$x
    if (i > 1L) {
      shared <- match(previousIds, termIds)
      if (anyNA(shared) || !identical(as.vector(previousDesign), as.vector(design[, shared, drop = FALSE])))
        .quitAnalysis(gettext("Multiple-imputation pooling requires consecutive models to be nested with the same coding for shared coefficients."))

      added <- setdiff(termIds, previousIds)
      if (length(added))
        hypotheses <- rbind(hypotheses, appendTest("blockChange", added, ids[i - 1L]))
    }
    previousIds <- termIds
    previousDesign <- design
  }

  .linregSetPoolingTable(modelContainer, "miModels", gettext("Pooling Data - Models"), do.call(rbind, models), 19)
  .linregSetPoolingTable(modelContainer, "miCoefficients", gettext("Pooling Data - Coefficients"), do.call(rbind, coefficients), 20)
  .linregSetPoolingTable(modelContainer, "miCovariance", gettext("Pooling Data - Coefficient Covariance"), do.call(rbind, covariance), 21)
  .linregSetPoolingTable(modelContainer, "miHypotheses", gettext("Pooling Data - Hypotheses"), hypotheses, 22)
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
    intercept = attr(terms, "intercept") == 1L,
    variableClasses = as.list(stats::setNames(classes, decodeColNames(names(classes)))),
    designTerms = list(variables = as.list(rownames(designTerms)), terms = as.list(colnames(designTerms)),
                       coding = designTerms),
    factorCoding = factorCoding
  ), auto_unbox = TRUE, digits = NA))
}

.linregSetPoolingTable <- function(container, name, title, data, position) {
  table <- createJaspTable(title)
  table$dependOn(c("miPooling", "coefficientBootstrap", "optimizationSolutionTable", "optimizationPlot"))
  table$position <- position
  for (column in names(data)) {
    type <- if (is.character(data[[column]])) "string" else if (is.integer(data[[column]])) "integer" else "number"
    table$addColumnInfo(name = column, title = column, type = type)
  }
  if (nrow(data) > 0L)
    table$setData(data)
  container[[name]] <- table
}
