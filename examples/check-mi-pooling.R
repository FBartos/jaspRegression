# Run from the module root to check both examples.
source("inst/examples/mi-setup.R", local = TRUE)
library(testthat)
runExample <- function(file) {
  env <- new.env(parent = globalenv())
  sys.source(file.path("inst/examples", file), envir = env)
  env
}

# Check every displayed inferential quantity at its original precision.
checkCoefficients <- function(jasp, model, fits) {
  expected <- summary(mice::pool(fits), conf.int = TRUE)
  actual <- jasp$modelContainer_coeffTable$coefficients[jasp$modelContainer_coeffTable$coefficients$modelId == model, ]
  expect_setequal(actual$termId, as.character(expected$term))
  actual <- actual[match(expected$term, actual$termId), ]
  for (field in names(columns))
    expect_equal(actual[[field]], expected[[columns[[field]]]], tolerance = 1e-10)
}
columns <- c(unstandCoeff = "estimate", SE = "std.error", t = "statistic", df = "df",
             p = "p.value", lower = "conf.low", upper = "conf.high")

checkTest <- function(row, expected, method) {
  expect_equal(nrow(row), 1L)
  expect_identical(row$method, method)
  expect_equal(as.numeric(row[c("F", "df1", "df2", "p")]), as.numeric(expected), tolerance = 1e-10)
}
scalarTest <- function(fits, termName) {
  rows <- summary(mice::pool(fits))
  row <- rows[match(termName, rows$term), ]
  c(row$statistic^2, 1, row$df, row$p.value)
}

ozone <- runExample("mi-ozone.R")
checkCoefficients(ozone$jasp, "model0", with(ozone$imp, lm(Ozone ~ 1)))
checkCoefficients(ozone$jasp, "model1", ozone$fits)
slope <- scalarTest(ozone$fits, "Temp")
checkTest(ozone$jasp$modelContainer_anovaTable$overall, slope, "Rubin")
checkTest(ozone$jasp$modelContainer_summaryTable$blockChange, slope, "Rubin")

cholesterol <- runExample("mi-cholesterol.R")
checkCoefficients(cholesterol$jasp, "model0", cholesterol$reduced)
checkCoefficients(cholesterol$jasp, "model1", cholesterol$full)
checkTest(subset(cholesterol$jasp$modelContainer_anovaTable$overall, modelId == "model0"), scalarTest(cholesterol$reduced, "bmi"), "Rubin")
checkTest(subset(cholesterol$jasp$modelContainer_anovaTable$overall, modelId == "model1"), mice::D1(cholesterol$full)$result[1, 1:4], "D1")
checkTest(subset(cholesterol$jasp$modelContainer_summaryTable$blockChange, modelId == "model0"), scalarTest(cholesterol$reduced, "bmi"), "Rubin")
checkTest(subset(cholesterol$jasp$modelContainer_summaryTable$blockChange, modelId == "model1"), mice::D1(cholesterol$full, cholesterol$reduced)$result[1, 1:4], "D1")

# The pooled report puts the numbers back in the existing regression cells.
native <- cholesterol$pooledAnalysis$results$modelContainer$collection
introText <- function(report) {
  entry <- report$results$.meta[[1]]
  expect_identical(entry$type, "htmlNode")
  report$results[[entry$name]]$text
}
expect_match(introText(cholesterol$pooledAnalysis), "Pooled results based on 20 imputations.", fixed = TRUE)
expect_match(introText(ozone$pooledAnalysis), "Pooled results based on 10 imputations.", fixed = TRUE)
legendLabels <- vapply(cholesterol$.jaspPoolingLegend, `[[`, "", "label")
for (table in native) {
  notes <- vapply(table$footnotes, `[[`, "", "text")
  expect_false(any(notes %in% legendLabels))
}
expect_match(introText(cholesterol$pooledAnalysis), legendLabels[["D1"]], fixed = TRUE)
expect_false(grepl("D2 pooled likelihood-ratio|Unused joint-test markers", introText(cholesterol$pooledAnalysis)))
cellSymbols <- function(table, i, column) {
  unlist(table$data[[i]]$.footnotes[[column]], use.names = FALSE)
}
expect_true("\u2020" %in% cellSymbols(native$modelContainer_anovaTable, 4L, "F"))
expect_true("\u2020" %in% cellSymbols(native$modelContainer_anovaTable, 5L, "df"))
expect_false("\u2020" %in% cellSymbols(native$modelContainer_anovaTable, 1L, "F"))
expect_false("\u2020" %in% cellSymbols(native$modelContainer_anovaTable, 4L, "MS"))
expect_setequal(names(native), paste0("modelContainer_", c("summaryTable", "anovaTable", "coeffTable", "coeffCovMatrixTable", "descriptivesTable", "collinearityTable", "influenceTable", "residualsTable", "partialCorTable")))

# Cook's distance uses only each saved case ID and its unrounded distance.
caseTable <- native$modelContainer_influenceTable
caseOutput <- cholesterol$jasp$modelContainer_influenceTable$cooksDistance
perFit <- vapply(cholesterol$full$analyses, cooks.distance, numeric(nrow(cholesterol$imp$data)))
expect_equal(caseOutput$caseN, seq_len(nrow(perFit)))
expect_equal(caseOutput$cooksDistance, unname(rowMeans(perFit)), tolerance = 1e-10)
expect_equal(caseOutput$cooksDistance_threshold, unname(rowMeans(perFit > 4/nrow(perFit))))
expect_equal(caseTable$data[[6L]]$cooksDistance_threshold, 0.20)
expect_equal(vapply(caseTable$data, `[[`, 0, "cooksDistance"), caseOutput$cooksDistance)
expect_length(caseTable$data, nrow(perFit))
expect_false(any(vapply(caseTable$footnotes, function(note) identical(note$symbol, "*"), FALSE)))
caseMeans <- function(field) vapply(caseTable$data, `[[`, 0, field)
expect_equal(caseMeans("dependent") - caseMeans("predicted"), caseMeans("residual"), tolerance = 1e-10)
observed <- !is.na(cholesterol$imp$data$chl)
expect_equal(caseMeans("dependent")[observed], cholesterol$imp$data$chl[observed])
sourceCases <- cholesterol$jaspResults[[1]]$results$modelContainer$collection$modelContainer_influenceTable
caseRecipes <- jsonlite::parse_json(sourceCases$data[[1L]]$.miPooling)$outputs
expect_setequal(vapply(caseRecipes, `[[`, "", "id"), c("dependent", "predicted", "residual", "stdResidual", "cooksDistance", "leverage"))
for (recipe in caseRecipes) {
  expect_identical(recipe$inputs, list(estimate = recipe$id))
  expect_identical(recipe$keys, list("caseN"))
  expect_identical(recipe$rule, "meanPoint")
}
expect_null(sourceCases$data[[1L]]$.miModels)
expect_null(sourceCases$data[[1L]]$mahalanobis)
caseRuns <- cholesterol$jaspResults[1:2]
sourceCases$footnotes <- list(list(symbol = "*", text = "Flagged in the first fit"))
sourceCases$data[[1L]]$.footnotes <- list(cooksDistance = list(0L))
caseRuns[[1L]]$results$modelContainer$collection$modelContainer_influenceTable <- sourceCases
caseReport <- cholesterol$poolJaspAnalysis(caseRuns, cholesterol$poolingReference)$results$modelContainer$collection
expect_false(any(vapply(caseReport$modelContainer_influenceTable$footnotes, function(n) identical(n$symbol, "*"), FALSE)))
expect_identical(cellSymbols(caseReport$modelContainer_influenceTable, 1L, "cooksDistance"),
                 cholesterol$.jaspPoolingLegend$meanPoint$symbol)
sourceCases$data <- rev(sourceCases$data)
caseRuns[[1L]]$results$modelContainer$collection$modelContainer_influenceTable <- sourceCases
expect_error(cholesterol$poolJaspResults(caseRuns, cholesterol$poolingReference), "Imputation 1.*row")

# Verify every optional column, including direction and coefficient order in DFBETAS.
detailRun <- function(dat) cholesterol$analyse(dat, coefficients = FALSE, dfbetas = TRUE, dffits = TRUE,
                                              covarianceRatio = TRUE, mahalanobis = TRUE)
detailRuns <- lapply(mice::complete(cholesterol$imp, "all")[1:3], detailRun)
detailReport <- cholesterol$poolJaspAnalysis(detailRuns, detailRun(cholesterol$referenceData))
details <- detailReport$results$modelContainer$collection$modelContainer_influenceTable
fitDiagnostics <- function(fit) {
  x <- model.matrix(fit)[, -1L, drop = FALSE]
  dfb <- dfbetas(fit)
  colnames(dfb) <- paste0("DFBETAS_", colnames(dfb))
  cbind(dependent = model.response(model.frame(fit)), predicted = fitted(fit), residual = residuals(fit),
        stdResidual = rstandard(fit), leverage = hatvalues(fit), cooksDistance = cooks.distance(fit),
        dffits = dffits(fit), covarianceRatio = covratio(fit), mahalanobis = mahalanobis(x, colMeans(x), cov(x)), dfb)
}
byFit <- lapply(cholesterol$full$analyses[1:3], fitDiagnostics)
expected <- Reduce(`+`, byFit) / length(detailRuns)
flags <- lapply(cholesterol$full$analyses[1:3], function(fit) {
  indicators <- influence.measures(fit)$is.inf
  colnames(indicators) <- c(paste0("DFBETAS_", names(coef(fit))), "dffits", "covarianceRatio", "cooksDistance", "leverage")
  indicators[, "cooksDistance"] <- cooks.distance(fit) > 4/nobs(fit)
  cbind(indicators, stdResidual = abs(rstandard(fit)) > 3)
})
frequency <- Reduce(`+`, flags) / length(flags)
schema <- details$schema$fields
fieldNames <- vapply(schema, `[[`, "", "name")
expect_setequal(fieldNames, c("caseN", colnames(expected), paste0(colnames(frequency), "_threshold")))
for (field in colnames(frequency)) {
  added <- schema[[match(field, fieldNames) + 1L]]
  expect_identical(added$name, paste0(field, "_threshold"))
  expect_identical(added$format, "pc")
  expect_equal(vapply(details$data, `[[`, 0, added$name), unname(frequency[, field]))
}
for (field in colnames(expected))
  expect_equal(vapply(details$data, `[[`, 0, field), unname(expected[, field]), tolerance = 1e-10)

# The fit is full rank, but deleting case 12 in the first completed dataset
# removes a factor level. Undefined diagnostics affect individual cells only.
set.seed(1)
one <- data.frame(y = rnorm(12), x = rnorm(12), g = factor(c(rep("a", 5), rep("b", 6), "c")))
two <- one
two$g[11] <- "c"
datasets <- list(one, two, transform(two, y = y + 0.5 * (seq_along(y) == 11)))
caseFits <- lapply(datasets, function(dat) lm(y ~ x + g, dat))
edges <- lapply(datasets, function(dat) jaspTools::runAnalysisSyntax(
  jaspRegression::RegressionLinear(data = dat, dependent = ~ y, covariates = ~ x, factors = ~ g,
    modelTerms = list(list(name = "model0", title = "M", components = list("x", "g"))),
    residualCasewiseDiagnostic = TRUE, dfbetas = TRUE, leverage = TRUE, dffits = TRUE,
    covarianceRatio = TRUE, miPooling = TRUE), view = FALSE, quiet = TRUE)[c("status", "results")])
expect_equal(unname(hatvalues(caseFits[[1]])[12]), 1)
for (ref in edges[1:2]) {
  for (mode in c("error", "drop")) {
    pooled <- cholesterol$poolJaspAnalysis(edges, ref, on_failure = mode)
    tabs <- pooled$results$modelContainer$collection
    if (mode == "drop") expect_true(all(attr(pooled, "imputations")$retained))
    row <- tabs$modelContainer_influenceTable$data[[12]]
    dfb <- grep("^DFBETAS_", names(row)[!endsWith(names(row), "_threshold")], value = TRUE)
    for (field in c("stdResidual", "cooksDistance", "dffits", "covarianceRatio", dfb)) {
      expect_identical(row[[field]], "NA")
      note <- row$.footnotes[[field]][[1L]] + 1L
      expect_match(tabs$modelContainer_influenceTable$footnotes[[note]]$text, "undefined")
    }
    expect_equal(row$stdResidual_threshold, mean(abs(vapply(caseFits, function(fit) rstandard(fit)[12], 0)) > 3, na.rm = TRUE))
    expect_equal(row$leverage, mean(vapply(caseFits, function(fit) hatvalues(fit)[12], 0)))
    expect_equal(row$predicted, mean(vapply(caseFits, function(fit) fitted(fit)[12], 0)))
    expect_true(is.finite(tabs$modelContainer_influenceTable$data[[1]]$stdResidual))
    expect_true(is.finite(tabs$modelContainer_coeffTable$data[[1]]$SE))
  }
}

# Reconstruct Rubin's total covariance independently, including off-diagonals.
checkCovariance <- function(pooled, fits, modelId) {
  terms <- setdiff(names(coef(fits[[1L]])), "(Intercept)")
  betas <- do.call(rbind, lapply(fits, function(fit) coef(fit)[terms]))
  within <- Reduce(`+`, lapply(fits, function(fit) vcov(fit)[terms, terms, drop = FALSE])) / length(fits)
  expected <- within + (1 + 1 / length(fits)) * cov(betas)
  for (j in seq_along(terms)) {
    rows <- pooled$modelContainer_coeffCovMatrixTable[[paste0("covariance:", terms[j])]]
    rows <- rows[rows$modelId == modelId, ]
    expect_identical(rows$termId, terms)
    upper <- seq_len(j)
    expect_equal(rows$covariance[upper], unname(expected[upper, j]), tolerance = 1e-10)
    expect_true(all(is.na(rows$covariance[-upper])))
  }
}
checkCovariance(cholesterol$jasp, cholesterol$reduced$analyses, "model0")
checkCovariance(cholesterol$jasp, cholesterol$full$analyses, "model1")

# Independent SVD of equally weighted, stacked unit-column designs. Check the
# native dimensions and every displayed proportion in both nested models.
designTable <- native$modelContainer_collinearityTable
expect_identical(designTable$title, "Collinearity diagnostics of the combined design")
checkDesign <- function(id, fits, start) {
  scaled <- lapply(fits, function(fit) {
    x <- model.matrix(fit)
    sweep(x, 2, sqrt(colSums(x^2)), "/")
  })
  s <- svd(do.call(rbind, scaled) / sqrt(length(fits)))
  pooled <- cholesterol$jasp$modelContainer_collinearityTable[[paste0("collinearity:", id)]]
  expected <- sweep(s$v^2, 2, s$d^2, "/")
  expected <- t(expected / rowSums(expected))
  expect_equal(pooled$eigenvalue, s$d^2, tolerance = 1e-10)
  expect_equal(pooled$condIndex, s$d[1] / s$d, tolerance = 1e-10)
  fields <- vapply(designTable$schema$fields, `[[`, "", "name")
  fields <- intersect(setdiff(fields, c("model", "dimension", "eigenvalue", "condIndex")), names(pooled))
  expect_equal(unname(as.matrix(pooled[fields])), unname(expected), tolerance = 1e-10)
  for (field in c("eigenvalue", "condIndex", fields))
    expect_equal(vapply(designTable$data[start + seq_along(s$d)], `[[`, 0, field), pooled[[field]], tolerance = 1e-10)
}
checkDesign("model0", cholesterol$reduced$analyses, 0L)
checkDesign("model1", cholesterol$full$analyses, 2L)
designRuns <- cholesterol$jaspResults[1:2]
for (i in seq_along(designRuns)) {
  rows <- designRuns[[i]]$results$modelContainer$collection$modelContainer_collinearityTable$data
  attached <- which(vapply(rows, function(row) startsWith(as.character(row$.miGram)[1L], "["), FALSE))
  expect_identical(attached, c(1L, 3L))
  rows[[1L]]$.miGram <- "[1,0,1]"
  rows[[3L]]$.miGram <- ""
  designRuns[[i]]$results$modelContainer$collection$modelContainer_collinearityTable$data <- rows
}
designReport <- cholesterol$poolJaspAnalysis(designRuns, cholesterol$poolingReference)$results$modelContainer$collection
designRows <- designReport$modelContainer_collinearityTable$data
expect_equal(designRows[[1L]]$eigenvalue, 1)
expect_equal(designRows[[2L]]$condIndex, 1)
expect_identical(designRows[[1L]]$bmi, "NA")
expect_identical(designRows[[3L]]$eigenvalue, "NA")
designNotes <- vapply(designReport$modelContainer_collinearityTable$footnotes, `[[`, "", "text")
expect_true(any(grepl("repeated eigenspace", designNotes)))
expect_true(any(grepl("cross-product", designNotes)))
expect_true(is.finite(designReport$modelContainer_coeffTable$data[[1L]]$SE))

# D2 uses actual logLik values, including the implicit omnibus null. Neither
# the covariance matrix nor the likelihood tests depend on a Coefficients table.
d2Run <- function(dat) cholesterol$analyse(dat, coefficients = FALSE)
d2Ref <- cholesterol$jaspPoolingReference(d2Run(cholesterol$referenceData))
datasets <- mice::complete(cholesterol$imp, "all")[1:6]
d2Runs <- lapply(datasets, d2Run)
d2 <- cholesterol$poolJaspResults(d2Runs, d2Ref, rules = list(model_comparison = "likelihood"))
expect_null(d2$modelContainer_coeffTable$coefficients)
coefBased <- cholesterol$poolJaspResults(d2Runs, d2Ref, rules = list(model_comparison = "coefficient"))
expect_identical(coefBased, cholesterol$poolJaspResults(d2Runs, d2Ref))
expect_identical(coefBased$modelContainer_summaryTable$blockChange$method, c("Rubin", "D1"))
expect_identical(d2$modelContainer_summaryTable$blockChange$method, c("D2", "D2"))
expect_identical(coefBased$modelContainer_descriptivesTable$descriptiveMeans, d2$modelContainer_descriptivesTable$descriptiveMeans)
d2Report <- cholesterol$poolJaspAnalysis(d2Runs, d2Ref, diagnostics = TRUE, rules = list(model_comparison = "likelihood"))
d2Tables <- d2Report$results$modelContainer$collection
for (variable in c("chl", "bmi")) {
  x <- lapply(datasets, `[[`, variable)
  n <- length(x[[1L]])
  ref <- mice::pool.scalar(vapply(x, mean, 0), vapply(x, var, 0) / n, n = n, k = 1L)
  rows <- d2Tables$modelContainer_descriptivesTable$data
  row <- Filter(function(r) identical(r$var, variable), rows)[[1L]]
  expect_equal(row$mean, ref$qbar)
  expect_equal(row$SE, sqrt(ref$t))
  expect_equal(row$SD, sqrt(mean(vapply(x, var, 0))))
  expect_equal(row$N, n)
}
fullFits <- mice::as.mira(cholesterol$full$analyses[1:6])
bmiFits <- mice::as.mira(cholesterol$reduced$analyses[1:6])
nullFits <- mice::as.mira(lapply(datasets, function(dat) lm(chl ~ 1, data = dat)))
checkCovariance(d2, fullFits$analyses, "model1")
checkTest(subset(d2$modelContainer_anovaTable$overall, modelId == "model1"), mice::D2(fullFits, nullFits, use = "likelihood")$result[1,1:4], "D2")
checkTest(subset(d2$modelContainer_summaryTable$blockChange, modelId == "model1"), mice::D2(fullFits, bmiFits, use = "likelihood")$result[1,1:4], "D2")
checkTest(subset(d2$modelContainer_summaryTable$blockChange, modelId == "model0"), mice::D2(bmiFits, nullFits, use = "likelihood")$result[1,1:4], "D2")
saved <- d2Runs[[1]]$results$modelContainer$collection$modelContainer_summaryTable$data[[2]]
expect_equal(saved$.miLogLik, as.numeric(logLik(fullFits$analyses[[1]])))
expect_equal(saved$.miReferenceLogLik, as.numeric(logLik(bmiFits$analyses[[1]])))
expect_null(d2Tables$modelContainer_coeffTable)
expect_true(is.finite(d2Tables$modelContainer_coeffCovMatrixTable$data[[1]]$bmi))
expect_equal(d2Tables$modelContainer_summaryTable$data[[2]]$Fc, d2$modelContainer_summaryTable$blockChange$F[2])
expect_identical(d2Tables$modelContainer_summaryTable_diagnostics$data[[1]]$method, "D2")
sameRuns <- unname(rep(d2Runs[1L], 3L))
sameD2 <- cholesterol$poolJaspResults(sameRuns, d2Ref, rules = list(model_comparison = "likelihood"))
expect_true(all(sameD2$modelContainer_anovaTable$overall$df2 == Inf))
expect_true(all(is.finite(sameD2$modelContainer_anovaTable$overall$p)))
sameReport <- cholesterol$poolJaspAnalysis(sameRuns, d2Ref, diagnostics = TRUE,
                                           rules = list(model_comparison = "likelihood"))
sameTables <- sameReport$results$modelContainer$collection
expect_identical(sameTables$modelContainer_anovaTable$data[[2L]]$df, "\u221e")
expect_identical(sameTables$modelContainer_anovaTable_diagnostics$data[[1L]]$d2Df, "\u221e")

# Adding main effects can change the interaction columns while keeping the models nested.
local({
  confLevel <- 0.80
  cars <- transform(mtcars, cyl = factor(cyl))
  completed <- lapply(0:5, function(i) {
    transform(cars, mpg = mpg + i * (seq_len(nrow(cars)) %% 5) / 10)
  })
  modelTerms <- list(
    list(name = "model0", title = "Separate slopes", components = list(c("wt", "cyl"))),
    list(name = "model1", title = "Separate slopes and intercepts",
         components = list("wt", "cyl", c("wt", "cyl")))
  )
  run <- function(data, capture = TRUE, change = TRUE) {
    analysis <- jaspTools::runAnalysisSyntax(jaspRegression::RegressionLinear(
      data = data, dependent = ~ mpg, covariates = ~ wt, factors = ~ cyl, modelTerms = modelTerms,
      coefficientCi = TRUE, coefficientCiLevel = confLevel,
      fChange = change, rSquaredChange = change, miPooling = capture), view = FALSE, quiet = TRUE)
    if (!identical(analysis$status, "complete"))
      stop(analysis$status, " ", analysis$results$errorMessage)
    analysis
  }
  tables <- function(analysis) analysis$results$modelContainer$collection
  reduced <- lapply(completed, function(data) lm(mpg ~ wt:cyl, data))
  full <- lapply(completed, function(data) lm(mpg ~ wt + cyl + wt:cyl, data))
  ordinary <- tables(run(completed[[1L]], capture = FALSE))$modelContainer_summaryTable$data[[2L]]
  expected <- anova(reduced[[1L]], full[[1L]])
  fields <- c("Fc", "df1", "df2", "p")
  expect_equal(unname(unlist(ordinary[fields])),
               unname(unlist(expected[2L, c("F", "Df", "Res.Df", "Pr(>F)")])), tolerance = 1e-10)

  runs <- lapply(completed, run)
  captured <- tables(runs[[1L]])$modelContainer_summaryTable$data[[2L]]
  expect_identical(captured[fields], ordinary[fields])
  expect_equal(captured$.miTestDf, 2)
  expect_identical(unname(unlist(captured[c(".miTermIds", ".miEstimates", ".miCovariance")])), rep("[]", 3))

  reference <- cholesterol$jaspPoolingReference(runs[[1L]])
  pooled <- cholesterol$poolJaspResults(runs, reference)
  change <- pooled$modelContainer_summaryTable$blockChange
  expect_true(is.finite(change$F[1L]))
  expect_true(all(is.na(change[2L, c("F", "df1", "df2", "p")])))
  reason <- attr(change, "poolingFailure")[2L]
  expect_match(reason, "subset of coefficients", fixed = TRUE)
  report <- tables(cholesterol$poolJaspAnalysis(runs, reference))
  summaryTable <- report$modelContainer_summaryTable
  for (field in fields) {
    expect_identical(summaryTable$data[[2L]][[field]], "NA")
    note <- tail(summaryTable$data[[2L]]$.footnotes[[field]], 1L)[[1L]]
    expect_identical(summaryTable$footnotes[[note + 1L]]$text, reason)
  }
  expect_true(is.finite(summaryTable$data[[2L]]$R2c))

  full <- mice::as.mira(full)
  reduced <- mice::as.mira(reduced)
  likelihood <- cholesterol$poolJaspResults(runs, reference, rules = list(model_comparison = "likelihood"))
  direct <- mice::D2(full, reduced, use = "likelihood")$result[1L, 1:4]
  checkTest(subset(likelihood$modelContainer_summaryTable$blockChange, modelId == "model1"), direct, "D2")

  bounds <- summary(mice::pool(full), conf.int = TRUE, conf.level = confLevel)
  bounds <- subset(bounds, term == "wt")
  coefficients <- pooled$modelContainer_coeffTable$coefficients
  coefficientRow <- which(coefficients$modelId == "model1" & coefficients$termId == "wt")
  ci <- c(coefficients$lower[coefficientRow], coefficients$upper[coefficientRow])
  expect_equal(ci, c(bounds$conf.low, bounds$conf.high), tolerance = 1e-10)
  rendered <- report$modelContainer_coeffTable$data[[coefficientRow]]
  expect_equal(c(rendered$lower, rendered$upper), ci, tolerance = 1e-10)

  noChange <- run(completed[[1L]], change = FALSE)
  expect_true(cholesterol$validateJaspPoolingDeclarations(noChange))
  summaryTable <- tables(noChange)$modelContainer_summaryTable
  spec <- jsonlite::parse_json(summaryTable$data[[1L]]$.miPooling)
  expect_false(any(c("blockChange", "R2c") %in% vapply(spec$outputs, `[[`, "", "id")))
  expect_false(any(c(fields, "R2c") %in% vapply(summaryTable$schema$fields, `[[`, "", "name")))
  expect_false(".miHypothesisId" %in% names(summaryTable$data[[2L]]))
})

for (invalid in list("likelihood", list("likelihood"), list(typo = "likelihood"),
                     list(model_comparison = "D3"), list(model_comparison = NULL),
                     list(model_comparison = "coefficient", model_comparison = "likelihood"))) {
  expect_error(cholesterol$poolJaspResults(d2Runs, d2Ref, rules = invalid), "rules")
}
constantMean <- cholesterol$.jaspPoolingRules$sampleMean$pool(rep(list(list(estimate = 4, stdError = 0)), 3), 20, NULL, "")
expect_equal(constantMean$estimate, 4)
expect_equal(constantMean$se, 0)
# Warnings are on the primary table even with companion tables turned off.
warningsIn <- function(table) Filter(function(n) identical(n$symbol, "<em>Warning:</em>"), table$footnotes)
warning <- warningsIn(native$modelContainer_coeffTable)
expect_length(warning, 1L)
expect_match(warning[[1]]$text, "bmi (14.1%)", fixed = TRUE)
expect_match(warning[[1]]$text, "20 retained imputations", fixed = TRUE)
report <- cholesterol$poolJaspAnalysis(cholesterol$jaspResults, cholesterol$poolingReference, diagnostics = TRUE)
withDiagnostics <- report$results$modelContainer$collection
expect_identical(withDiagnostics[names(native)], native)
expect_length(withDiagnostics, 2L * length(native))
fields <- withDiagnostics$modelContainer_summaryTable_diagnostics$schema$fields
expect_setequal(unlist(lapply(fields, `[[`, "overTitle")), c("Rubin pooling", "D1 pooling"))
rows <- withDiagnostics$modelContainer_coeffTable_diagnostics$data
bmi <- Filter(function(row) row$method == "Rubin" && grepl("bmi$", row$label), rows)
reference <- subset(mice::pool(cholesterol$full)$pooled, term == "bmi")
d <- bmi[[2L]]
expect_equal(unname(unlist(d[c("within","between","total","riv","lambda","fmi","df")])),
             as.numeric(reference[c("ubar","b","t","riv","lambda","fmi","df")]), tolerance = 1e-10)
expect_equal(d$mcseRatio, sqrt(reference$b / (reference$m * reference$t)), tolerance = 1e-10)
d1 <- Filter(function(row) row$method == "D1", withDiagnostics$modelContainer_summaryTable_diagnostics$data)[[1L]]
expect_equal(d1$jointRiv, unname(mice::D1(cholesterol$full, cholesterol$reduced)$result[1L, 5L]), tolerance = 1e-10)
repeated <- cholesterol$poolJaspAnalysis(rep(cholesterol$jaspResults[1L], 6L), cholesterol$poolingReference)
expect_length(warningsIn(repeated$results$modelContainer$collection$modelContainer_coeffTable), 0L)
containsMi <- function(row) any(startsWith(names(row), ".mi"))
for (table in native)
  expect_false(any(vapply(table$data, containsMi, FALSE)))
coefRows <- native$modelContainer_coeffTable$data
expect_equal(vapply(coefRows, `[[`, 0, "unstandCoeff"), cholesterol$jasp$modelContainer_coeffTable$coefficients$unstandCoeff, tolerance = 1e-10)
expect_equal(vapply(coefRows, `[[`, 0, "lower"), cholesterol$jasp$modelContainer_coeffTable$coefficients$lower, tolerance = 1e-10)
expect_equal(vapply(native$modelContainer_summaryTable$data, `[[`, 0, "Fc"), cholesterol$jasp$modelContainer_summaryTable$blockChange$F, tolerance = 1e-10)
expect_equal(native$modelContainer_anovaTable$data[[5]]$df, cholesterol$jasp$modelContainer_anovaTable$overall$df2[2], tolerance = 1e-10)
checkFit <- function(row, fits) {
  r2 <- unname(mice::pool.r.squared(fits)[1, "est"])
  expect_equal(row$R2, r2, tolerance = 1e-10)
  expect_equal(row$R, sqrt(r2), tolerance = 1e-10)
  expect_equal(row$adjR2, unname(mice::pool.r.squared(fits, adjusted = TRUE)[1, "est"]), tolerance = 1e-10)
  expect_equal(row$RMSE, sqrt(mean(vapply(fits$analyses, function(fit)
    sum(resid(fit)^2) / df.residual(fit), 0))), tolerance = 1e-10)
}
checkBeta <- function(row, standardizedFits, term) {
  ref <- summary(mice::pool(standardizedFits))
  expect_equal(row$standCoeff, ref$estimate[ref$term == term], tolerance = 1e-10)
}
summaryRows <- native$modelContainer_summaryTable$data
# Independent signed correlations by residualization and whole-factor
# magnitudes by the change in explained variance.
byFit <- vapply(cholesterol$full$analyses, function(fit) {
  d <- model.frame(fit)
  bx <- residuals(lm(bmi ~ age, d))
  by <- residuals(lm(chl ~ age, d))
  reduced <- summary(lm(chl ~ bmi, d))$r.squared
  gain <- summary(fit)$r.squared - reduced
  c(part = cor(bx, d$chl), partial = cor(bx, by), agePart = sqrt(gain), agePartial = sqrt(gain / (1 - reduced)))
}, numeric(4))
cors <- cholesterol$jasp$modelContainer_partialCorTable
for (field in c("part", "partial")) {
  rows <- cors[[field]]
  bmi <- rows[rows$modelId == "model1" & rows$termId == "bmi", ]
  age <- rows[rows$modelId == "model1" & rows$termId == "age", ]
  expect_equal(bmi[[field]], tanh(mean(atanh(byFit[field, ]))), tolerance = 1e-10)
  expect_identical(bmi$method, "fisherZ")
  mag <- if (field == "part") "agePart" else "agePartial"
  expect_equal(age[[field]], sqrt(mean(byFit[mag, ]^2)), tolerance = 1e-10)
  expect_identical(age$method, "rmsPoint")
  expect_equal(tail(vapply(native$modelContainer_partialCorTable$data, `[[`, 0, field), 2), c(bmi[[field]], age[[field]]))
}
binaryBlocks <- list(list(name = "model0", title = "Additive", components = list("wt", "am")),
                     list(name = "model1", title = "Interaction", components = list("wt", "am", c("wt", "am"))))
binaryRuns <- lapply(c(0, 0.2), function(offset) {
  dat <- transform(mtcars, am = factor(am), mpg = mpg + offset * seq_along(mpg))
  runAnalysisSyntax(jaspRegression::RegressionLinear(data = dat, dependent = ~ mpg, covariates = ~ wt, factors = ~ am,
    modelTerms = binaryBlocks, partAndPartialCorrelation = TRUE, miPooling = TRUE), view = FALSE, quiet = TRUE)[c("status", "results")]
})
binary <- cholesterol$poolJaspResults(binaryRuns, binaryRuns[[1]])$modelContainer_partialCorTable$partial
mod0 <- subset(binary, modelId == "model0")
expect_identical(mod0$method[mod0$termId == "am"], "rmsPoint")
expect_true(mod0$partial[mod0$termId == "wt"] < 0)
redundant <- which(binary$modelId == "model1" & binary$termId == "wt")
expect_length(redundant, 1L)
expect_true(is.na(binary$partial[redundant]))
expect_false(is.na(attr(binary, "poolingFailure")[redundant]))
poolSigned <- function(x) cholesterol$.jaspPoolingRules$correlationPoint$pool(
  lapply(x, function(r) list(estimate = r, scale = "signed")), NULL, NULL, "")$estimate
expect_equal(poolSigned(c(-1, -1)), -1)
expect_error(poolSigned(c(-1, -.9)), "perfect signed correlation")
checkFit(summaryRows[[1]], cholesterol$reduced)
checkFit(summaryRows[[2]], cholesterol$full)
expectedChange <- diff(c(0, vapply(list(cholesterol$reduced, cholesterol$full),
                                  function(fits) unname(mice::pool.r.squared(fits)[1, "est"]), 0)))
expect_equal(vapply(summaryRows, `[[`, 0, "R2c"), expectedChange, tolerance = 1e-10)
expect_equal(cholesterol$jasp$modelContainer_summaryTable$R2c$R2c, expectedChange, tolerance = 1e-10)
missingPrevious <- cholesterol$jaspResults[1:3]
missingPrevious[[1]]$results$modelContainer$collection$modelContainer_summaryTable$data[[1]]$R2 <- 1
deltaRows <- cholesterol$poolJaspAnalysis(missingPrevious, cholesterol$poolingReference)$results$modelContainer$collection$modelContainer_summaryTable$data
expect_identical(vapply(deltaRows, `[[`, "", "R2c"), c("NA", "NA"))
expect_true(is.finite(deltaRows[[2]]$R2))
fitSummaries <- lapply(cholesterol$full$analyses, function(fit) {
  x <- cbind(fitted(fit), residuals(fit), scale(fitted(fit)), rstandard(fit))
  apply(x, 2L, function(v) c(min = min(v), max = max(v), mean = mean(v), variance = var(v)))
})
average <- Reduce(`+`, fitSummaries) / length(fitSummaries)
resRows <- native$modelContainer_residualsTable$data
for (stat in c("min", "max", "mean"))
  expect_equal(vapply(resRows, `[[`, 0, stat), unname(average[stat, ]), tolerance = 1e-10)
expect_equal(vapply(resRows, `[[`, 0, "SD"), unname(sqrt(average["variance", ])), tolerance = 1e-10)
expect_equal(vapply(resRows, `[[`, 0, "N"), rep(25, 4))
for (i in 1:2) {
  fits <- list(cholesterol$reduced, cholesterol$full)[[i]]$analyses
  # Independent complete-data decomposition for these unweighted, centered fits.
  ss <- vapply(fits, function(fit) {
    total <- sum((model.response(model.frame(fit)) - mean(fitted(fit)))^2)
    residual <- sum(resid(fit)^2)
    c(total - residual, residual, total)
  }, numeric(3))
  rows <- native$modelContainer_anovaTable$data[3L * (i - 1L) + 1:3]
  expect_equal(vapply(rows, `[[`, 0, "SS"), rowMeans(ss), tolerance = 1e-10)
  df <- c(fits[[1]]$rank - 1L, df.residual(fits[[1]]))
  expect_equal(vapply(rows[1:2], `[[`, 0, "MS"), rowMeans(ss)[1:2] / df, tolerance = 1e-10)
  expect_null(rows[[3]]$MS)
  expect_equal(rows[[3]]$df, nobs(fits[[1]]) - 1L)
}
checkBeta(coefRows[[2]], with(cholesterol$imp, lm(scale(chl) ~ scale(bmi))), "scale(bmi)")
checkBeta(coefRows[[4]], with(cholesterol$imp, lm(scale(chl) ~ scale(bmi) + age)), "scale(bmi)")
for (i in c(1, 3, 5, 6)) # intercepts and factor levels
  expect_null(coefRows[[i]]$standCoeff)
ozoneNative <- ozone$pooledAnalysis$results$modelContainer$collection
expect_equal(ozoneNative$modelContainer_summaryTable$data[[1]]$R2, 0)
expect_equal(ozoneNative$modelContainer_summaryTable$data[[1]]$R, 0)
checkFit(ozoneNative$modelContainer_summaryTable$data[[2]], ozone$fits)
checkBeta(ozoneNative$modelContainer_coeffTable$data[[3]],
          with(ozone$imp, lm(scale(Ozone) ~ scale(Temp))), "scale(Temp)")

# JASP standardizes a continuous interaction using the SD of the product.
interactionModel <- list(list(name = "model0", title = "Temperature by wind",
  components = list("Temp", "Wind", c("Temp", "Wind"))))
interactionRuns <- lapply(seq_len(ozone$imp$m), function(i) {
  dat <- mice::complete(ozone$imp, i)
  jaspTools::runAnalysisSyntax(
    jaspRegression::RegressionLinear(data = dat, dependent = ~ Ozone, covariates = ~ Temp + Wind,
      modelTerms = interactionModel, miPooling = TRUE), view = FALSE, quiet = TRUE
  )[c("status", "results")]
})
interactionFits <- with(ozone$imp, lm(scale(Ozone) ~ scale(Temp) + scale(Wind) + scale(I(Temp * Wind))))
interactionTable <- ozone$poolJaspAnalysis(interactionRuns, reference = interactionRuns[[1]])$results$modelContainer$collection$modelContainer_coeffTable
checkBeta(interactionTable$data[[4]], interactionFits, "scale(I(Temp * Wind))")

# A structurally empty coefficient may stay empty in every run. A change in
# estimability between runs invalidates the pool, including the report.
partial <- ozone$jaspResults
partial[[2]]$results$modelContainer$collection$modelContainer_coeffTable$data[[3]]$standCoeff <- NULL
expect_error(ozone$poolJaspAnalysis(partial, reference = ozone$poolingReference), "Imputation 2.*defined estimates")

# Exercise the Fisher transform at an exact perfect fit and just inside the boundary.
changeR2 <- function(run, value) {
  run$results$modelContainer$collection$modelContainer_summaryTable$data[[2]]$R2 <- value
  run
}
perfect <- lapply(ozone$jaspResults, changeR2, value = 1)
expect_equal(ozone$poolJaspResults(perfect, reference = ozone$poolingReference)$modelContainer_summaryTable$modelFit$R2[2], 1)
perfect[[1]] <- ozone$jaspResults[[1]]
mixed <- ozone$poolJaspAnalysis(perfect, reference = ozone$poolingReference)$results$modelContainer$collection
expect_identical(mixed$modelContainer_summaryTable$data[[2]]$R2, "NA")
expect_identical(mixed$modelContainer_summaryTable$data[[2]]$R, "NA")
expect_identical(mixed$modelContainer_summaryTable$data[[2]]$R2c, "NA")
near <- lapply(ozone$jaspResults, changeR2, value = 1 - .Machine$double.eps)
nearR2 <- ozone$poolJaspResults(near, reference = ozone$poolingReference)$modelContainer_summaryTable$modelFit$R2[2]
expect_lt(nearR2, 1)
expect_equal(nearR2, 1 - .Machine$double.eps, tolerance = .Machine$double.eps)

# The signed-root transform admits individual negatives but cannot return a
# negative pooled adjusted R² after squaring. Keep those cases unavailable.
adjusted <- function(x) {
  rule <- ozone$.jaspPoolingRules$adjustedFisherR2
  rule$pool(lapply(x, function(a) list(estimate = a)), NULL, NULL, "")$R2
}
expect_error(adjusted(c(-0.2, -0.1)), "negative pooled root")
expect_error(adjusted(c(-1.1, 0.2)), "undefined Fisher transform")
expect_equal(adjusted(c(-0.04, 0.25)), tanh(mean(atanh(c(-0.2, 0.5))))^2)
mi <- jaspRegression:::mi
ineligible <- list(list(id = "m", label = "m", referenceOnly = FALSE, df = 8, fisherR2 = FALSE))
expect_error(jaspRegression:::.miTablePlan(list(m = mi("model"), root = mi("R"), adj = mi("R2", adjusted = TRUE)),
                                          ineligible), "requires raw R2")
expect_equal(names(ozone$.jaspPoolingRules$adjustedFisherR2$statistics), "R2")
badChange <- list(m = mi("model"), adj = mi("R2", adjusted = TRUE),
                  change = mi("derived", from = "adj", operation = "difference", ref = "previous", first = 0))
expect_error(jaspRegression:::.miTablePlan(badChange, ineligible), "raw R2 source")
pointPlan <- jaspRegression:::.miTablePlan(list(m = mi("model"), value = mi("gen")), ineligible)
expect_identical(jsonlite::parse_json(pointPlan$descriptor)$outputs[[1]]$rule, "meanPoint")

# The model-fit recipe is for ordinary regression with an intercept. Standardized
# slopes still use the coefficient that the individual JASP analysis displays.
for (variant in c("weighted", "noIntercept")) {
  runs <- lapply(1:3, function(i) {
    dat <- mice::complete(ozone$imp, i)
    dat$w <- 1 + seq_len(nrow(dat)) / nrow(dat)
    opts <- list(data = dat, dependent = ~ Ozone, covariates = ~ Temp,
                 modelTerms = ozone$models[2], miPooling = TRUE, covarianceMatrix = TRUE, collinearityDiagnostic = TRUE,
                 rSquaredChange = TRUE, partAndPartialCorrelation = TRUE)
    if (variant == "weighted") opts$weights <- ~ w else opts$interceptTerm <- FALSE
    jaspTools::runAnalysisSyntax(do.call(jaspRegression::RegressionLinear, opts),
                                 view = FALSE, quiet = TRUE)[c("status", "results")]
  })
  pooled <- ozone$poolJaspAnalysis(runs, reference = runs[[1]])$results$modelContainer$collection
  dat <- mice::complete(ozone$imp, 1)
  if (variant == "weighted") {
    dat$w <- 1 + seq_len(nrow(dat)) / nrow(dat)
    null <- lm(Ozone ~ 1, dat, weights = w)
  } else {
    null <- lm(Ozone ~ 0, dat)
    dimension <- pooled$modelContainer_collinearityTable$data[[1L]]
    expect_equal(unname(unlist(dimension[c("eigenvalue", "condIndex", "Temp")])), rep(1, 3L))
  }
  raw <- runs[[1]]$results$modelContainer$collection$modelContainer_summaryTable$data[[1]]
  expect_equal(raw$.miReferenceLogLik, as.numeric(logLik(null)))
  expect_true(is.finite(pooled$modelContainer_coeffCovMatrixTable$data[[1]]$Temp))
  expect_identical(pooled$modelContainer_summaryTable$data[[1]]$R2, "\u2014")
  expect_identical(pooled$modelContainer_summaryTable$data[[1]]$R2c, "\u2014")
  expect_identical(pooled$modelContainer_partialCorTable$data[[1]]$part, "NA")
  expect_identical(pooled$modelContainer_summaryTable$data[[1]]$R, "\u2014")
  lastSlope <- function(collection) tail(collection$modelContainer_coeffTable$data, 1)[[1]]$standCoeff
  slopes <- vapply(runs, function(run) lastSlope(run$results$modelContainer$collection), 0)
  expect_equal(lastSlope(pooled), mean(slopes), tolerance = 1e-10)
}

# Pool from a disk round trip, and reject reordered, missing or duplicated terms.
runs <- cholesterol$jaspResults
path <- tempfile(fileext = ".rds")
saveRDS(runs, path)
poolTables <- function(results, ..., reference = cholesterol$poolingReference)
  cholesterol$poolJaspResults(results, reference = reference, ...)
expect_equal(poolTables(readRDS(path)), cholesterol$jasp)
unlink(path)
tables <- runs[[1]]$results$modelContainer$collection
for (id in names(tables))
  tables[[id]]$data <- rev(tables[[id]]$data)
runs[[1]]$results$modelContainer$collection <- tables
expect_error(poolTables(runs), "Imputation 1.*order")
runs <- cholesterol$jaspResults
runs[[1]]$results$modelContainer$collection$modelContainer_coeffTable$data[[2]] <- NULL
expect_error(poolTables(runs), "Imputation 1")

duplicate <- cholesterol$jaspResults
rows <- duplicate[[2]]$results$modelContainer$collection$modelContainer_coeffTable$data
rows[[3]] <- rows[[2]]
duplicate[[2]]$results$modelContainer$collection$modelContainer_coeffTable$data <- rows
expect_error(poolTables(duplicate), "Imputation 2.*Duplicate row key")
for (field in c("unstandCoeff", "SE")) {
  broken <- cholesterol$jaspResults
  broken[[3]]$results$modelContainer$collection$modelContainer_coeffTable$data[[2]][[field]] <- NA_real_
  expect_error(poolTables(broken), paste0("Imputation 3.*", field))
}

# Same retained coefficient names but an aliased estimate in the completed fit.
aliased <- lm(mpg ~ wt + I(2 * wt), data = mtcars)
expect_error(jaspRegression:::registerMiModel(list(), "singular", aliased), "singular.*estimate.*SE")
# The fit signature also covers hidden coefficient tables.
changed <- cholesterol$jaspResults
for (i in seq_along(changed)) changed[[i]]$results$modelContainer$collection$modelContainer_coeffTable <- NULL
summaryTable <- changed[[2]]$results$modelContainer$collection$modelContainer_summaryTable
modelTerms <- jsonlite::parse_json(summaryTable$data[[1]]$.miModels)
modelTerms[[2L]] <- rev(modelTerms[[2L]])
summaryTable$data[[1]]$.miModels <- as.character(jsonlite::toJSON(modelTerms, auto_unbox = TRUE))
changed[[2]]$results$modelContainer$collection$modelContainer_summaryTable <- summaryTable
expect_error(poolTables(changed, reference = changed[[1]]), "Imputation 2.*ordered coefficient names")

# Identical options and n, but one completed dataset lost an age level.
summaryOnly <- function(dat) {
  runAnalysisSyntax(jaspRegression::RegressionLinear(data = dat, dependent = ~ chl,
    covariates = ~ bmi, factors = ~ age, modelTerms = cholesterol$models,
    coefficientEstimate = FALSE, modelFit = FALSE, fChange = TRUE, miPooling = TRUE),
    view = FALSE, quiet = TRUE)[c("status", "results")]
}
dat <- mice::complete(cholesterol$imp, 1)
full <- summaryOnly(dat)
dat$age[dat$age == levels(dat$age)[3L]] <- levels(dat$age)[2L]
dat$age <- droplevels(dat$age)
reduced <- summaryOnly(dat)
expect_identical(full$status, "complete")
expect_identical(reduced$status, "complete")
expect_error(poolTables(list(full, reduced), reference = full), "Imputation 2.*ordered coefficient names")

# The intended structure comes from the explicit reference even when a reduced
# model occurs first and is the majority. It contributes no data to the pool.
good <- cholesterol$jaspResults[1:6]
mixedRuns <- c(list(list(status = "error", results = list(errorMessage = "fit <failed>"))),
               list(duplicate[[2]]), good)
kept <- poolTables(mixedRuns, on_failure = "drop")
audit <- attr(kept, "imputations")
expect_identical(which(audit$retained), 3:8)
expect_identical(audit$code[1:2], c("analysis", "rows"))
attr(kept, "imputations") <- NULL
expect_identical(kept, poolTables(good))
report <- cholesterol$poolJaspAnalysis(mixedRuns, reference = cholesterol$poolingReference, on_failure = "drop")
expect_identical(attr(report, "imputations"), audit)
expect_match(introText(report), "6 of 8 imputations", fixed = TRUE)
expect_match(introText(report), "fit &lt;failed&gt;", fixed = TRUE)
expect_identical(report$results$modelContainer, cholesterol$poolJaspAnalysis(good, reference = cholesterol$poolingReference)$results$modelContainer)
names(mixedRuns) <- paste0("draw", seq_along(mixedRuns))
reversed <- poolTables(rev(mixedRuns), on_failure = "drop")
record <- attr(reversed, "imputations")
expect_setequal(record$id[record$retained], names(mixedRuns)[3:8])
expect_setequal(record$id[!record$retained], names(mixedRuns)[1:2])
attr(reversed, "imputations") <- NULL
expect_equal(reversed, kept, tolerance = 1e-10)
expect_error(poolTables(setNames(good, rep("same", length(good))), on_failure = "drop"),
             "Duplicate imputation IDs")
emptyRun <- good[[1]]
emptyRun$results <- list()
missingOutput <- c(list(emptyRun), good)
expect_error(cholesterol$poolJaspResults(missingOutput, on_failure = "drop"), "reference")
audited <- poolTables(missingOutput, on_failure = "drop", reference = good[[1]])
expect_identical(attr(audited, "imputations")$code[1], "missing_outputs")
otherAnalysis <- good
otherAnalysis[[2]]$name <- "Other analysis"
expect_error(poolTables(otherAnalysis, on_failure = "drop", reference = good[[1]]), "different analyses")

majorityReduced <- c(rep(list(reduced), 7), rep(list(full), 6))
expect_error(cholesterol$poolJaspResults(majorityReduced, reference = NULL), "reference")
verified <- poolTables(majorityReduced, on_failure = "drop", reference = full)
expect_identical(which(attr(verified, "imputations")$retained), 8:13)
expect_equal(nrow(attr(verified, "imputations")), length(majorityReduced))
attr(verified, "imputations") <- NULL
expect_identical(verified, poolTables(rep(list(full), 6), reference = full))
expect_error(poolTables(majorityReduced, on_failure = "drop", reference = reduced),
             "reference is missing coefficients")
expect_error(poolTables(list(reduced, full), on_failure = "drop", reference = full), "Retained 1 of 2")
expect_error(poolTables(rep(list(reduced), 2), on_failure = "drop", reference = full), "Retained 0 of 2")
expect_error(poolTables(good, on_failure = "drop", reference = list(status = "error")),
             "Invalid pooling reference")

# A two-coefficient D1 test is undefined, but the one-coefficient block change,
# three-coefficient omnibus test and the complete Coefficients table still work.
pair <- rep(good[1], 2)
strict <- poolTables(pair)
dropped <- poolTables(pair, on_failure = "drop", reference = good[[1]])
expect_true(all(attr(dropped, "imputations")$retained))
attr(dropped, "imputations") <- NULL
expect_identical(strict, dropped)
expect_true(all(is.na(strict$modelContainer_summaryTable$blockChange[2, c("F", "p", "df2")])))
reason <- attr(strict$modelContainer_summaryTable$blockChange, "poolingFailure")
expect_true(is.na(reason[1]))
expect_match(reason[2], "Finite-df D1 is undefined")
expect_true(is.finite(strict$modelContainer_summaryTable$blockChange$F[1]))
expect_true(all(is.finite(strict$modelContainer_anovaTable$overall$F)))
expect_true(all(is.finite(strict$modelContainer_coeffTable$coefficients$SE)))
report <- cholesterol$poolJaspAnalysis(pair, reference = cholesterol$poolingReference, on_failure = "drop")
expect_true(all(attr(report, "imputations")$retained))
summaryTable <- report$results$modelContainer$collection$modelContainer_summaryTable
for (field in c("Fc", "p", "df1", "df2")) {
  expect_identical(summaryTable$data[[2]][[field]], "NA")
  note <- tail(summaryTable$data[[2]]$.footnotes[[field]], 1L)[[1L]]
  expect_identical(summaryTable$footnotes[[note + 1L]]$text, reason[2])
}
expect_true(is.finite(summaryTable$data[[2]]$RMSE))

# An unusable covariance for an omnibus test also marks its related residual df.
singular <- good
tab <- singular[[1]]$results$modelContainer$collection$modelContainer_anovaTable
tab$data[[4]]$.miCovariance <- as.character(jsonlite::toJSON(matrix(1, 3, 3)))
singular[[1]]$results$modelContainer$collection$modelContainer_anovaTable <- tab
report <- cholesterol$poolJaspAnalysis(singular, reference = cholesterol$poolingReference, on_failure = "drop")
expect_true(all(attr(report, "imputations")$retained))
tab <- report$results$modelContainer$collection$modelContainer_anovaTable
expect_identical(tab$data[[4]]$F, "NA")
expect_identical(tab$data[[5]]$df, "NA")
note <- tail(tab$data[[5]]$.footnotes$df, 1L)[[1L]]
expect_match(tab$footnotes[[note + 1L]]$text, "singular")
expect_true(is.finite(tab$data[[4]]$MS))
expect_true(is.finite(tab$data[[1]]$F))
tab <- singular[[1]]$results$modelContainer$collection$modelContainer_anovaTable
covariance <- diag(3)
covariance[1, 2] <- covariance[2, 1] <- NA_real_
tab$data[[4]]$.miCovariance <- as.character(jsonlite::toJSON(covariance))
singular[[1]]$results$modelContainer$collection$modelContainer_anovaTable <- tab
values <- poolTables(singular)
expect_true(is.na(values$modelContainer_anovaTable$overall$F[2]))
expect_match(attr(values$modelContainer_anovaTable$overall, "poolingFailure")[2], "finite covariances")
expect_true(all(is.finite(values$modelContainer_summaryTable$blockChange$F)))

# Losing the last model's ANOVA test in every imputation must also be detected.
lostTests <- lapply(cholesterol$jaspResults, function(run) {
  rows <- run$results$modelContainer$collection$modelContainer_anovaTable$data
  run$results$modelContainer$collection$modelContainer_anovaTable$data <- Filter(
    function(row) !(row$.miRole == "overall" && row$.miModelId == "model1"), rows)
  run
})
expect_error(poolTables(lostTests), "key|hypothes")

identicalRuns <- poolTables(rep(cholesterol$jaspResults[1], 6))
expect_true(all(is.finite(identicalRuns$modelContainer_anovaTable$overall$F)))

# Changing BMI units by a factor of a billion must preserve its joint tests.
scaledRuns <- vector("list", 5)
for (i in seq_along(scaledRuns)) {
  dat <- mice::complete(cholesterol$imp, i)
  dat$bmi <- dat$bmi * 1e9
  scaledRuns[[i]] <- runAnalysisSyntax(
    jaspRegression::RegressionLinear(data = dat, dependent = ~ chl, covariates = ~ bmi, factors = ~ age,
                     modelTerms = cholesterol$models, covarianceMatrix = TRUE, descriptives = TRUE, collinearityDiagnostic = TRUE, partAndPartialCorrelation = TRUE, residualStatistic = TRUE, rSquaredChange = TRUE,
                     residualCasewiseDiagnostic = TRUE, residualCasewiseDiagnosticCooksDistanceThreshold = 4 / nrow(dat),
                     leverage = TRUE, miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )[c("status", "results")]
}
original <- poolTables(cholesterol$jaspResults[seq_along(scaledRuns)])
rescaled <- poolTables(scaledRuns, reference = scaledRuns[[1]])
expect_equal(rescaled$modelContainer_anovaTable$overall, original$modelContainer_anovaTable$overall, tolerance = 1e-10)
expect_equal(rescaled$modelContainer_summaryTable$blockChange, original$modelContainer_summaryTable$blockChange, tolerance = 1e-10)
expect_equal(rescaled$modelContainer_summaryTable$modelFit, original$modelContainer_summaryTable$modelFit, tolerance = 1e-10)
expect_equal(rescaled$modelContainer_coeffTable$standCoeff, original$modelContainer_coeffTable$standCoeff, tolerance = 1e-10)

# Feed the pooler the native result JSON as well as the parsed JASP tables.
rawResults <- lapply(seq_along(scaledRuns), function(i) {
  jaspSyntax::clearDatasetState()
  result <- jaspRegression::RegressionLinear(data = mice::complete(cholesterol$imp, i),
    dependent = ~ chl, covariates = ~ bmi, factors = ~ age,
    modelTerms = cholesterol$models, covarianceMatrix = TRUE, descriptives = TRUE, collinearityDiagnostic = TRUE, partAndPartialCorrelation = TRUE, residualStatistic = TRUE, rSquaredChange = TRUE,
    residualCasewiseDiagnostic = TRUE, residualCasewiseDiagnosticCooksDistanceThreshold = 4 / nrow(cholesterol$imp$data),
    leverage = TRUE, miPooling = TRUE)
  result$.__enclos_env__$private$getResults()
})
expect_equal(poolTables(rawResults, reference = scaledRuns[[1]]), original, tolerance = 1e-10)

# Exercise discovery on a native descriptive-statistics table with custom columns.
means <- runExample("mi-means.R")
poolTables <- function(results, ..., reference = means$poolingReference)
  means$poolJaspResults(results, reference = reference, ...)
expect_named(poolTables(means$runs)$descriptives, "pooledMeans")

# The same generic declarations work without regression models or fit metadata.
# Identical numerical column names in two tables remain independent outputs.
plainRun <- function(x, capture = TRUE, cutoff = c(-1, 1)) {
  native <- jaspBase:::create_cpp_jaspResults("Generic summaries", NULL)
  parent <- jaspBase:::jaspResultsR$new(native)
  if (capture) parent <- jaspRegression:::miCapture(parent, enabled = TRUE)
  for (id in c("left", "right")) {
    table <- jaspRegression:::createJaspTable(id, parent = parent, perFitFootnotes = id == "left")
    mi <- jaspRegression:::mi
    table$addColumnInfo(name = "case", type = "string", mi = mi("id"))
    table$addColumnInfo(name = "score", type = "number", overtitle = "Diagnostics", mi = mi("gen", threshold = cutoff))
    table$addColumnInfo(name = "scale", type = "number", mi = mi("gen", pool = "rms"))
    table$addColumnInfo(name = "N", type = "integer", mi = mi("gen", pool = "common"))
    rows <- data.frame(case = c("a < b & c", "b", "c"), score = c(x, -x, NA), scale = c(x, 2*x, NA), N = c(7L, 7L, NA))
    if (id == "left") {
      table$setData(rows[1, ])
      table$setData(rows)
    } else {
      table$addRows(rows[1, ])
      table$addRows(rows[2:3, ])
    }
    table$addFootnote(message = "A completed-fit note.", colNames = "score")
    parent[[id]] <- table
  }
  native$complete()
  native$getResults()
}
plain <- lapply(c(1, 3), plainRun)
ordinary <- jsonlite::parse_json(plainRun(1, capture = FALSE))$results
for (id in c("left", "right"))
  expect_false(any(startsWith(unlist(lapply(ordinary[[id]]$data, names)), ".mi")))
plainReport <- means$poolJaspAnalysis(plain, plain[[1]], diagnostics = TRUE)$results
plainValues <- means$poolJaspResults(plain, plain[[1]])
for (id in c("left", "right")) {
  expect_setequal(names(plainValues[[id]]), c("score", "scale", "N"))
  fields <- plainReport[[id]]$schema$fields
  namesInOrder <- vapply(fields, `[[`, "", "name")
  extra <- fields[[match("score", namesInOrder) + 1L]]
  expect_identical(extra$name, "score_threshold")
  expect_identical(extra$overTitle, "Diagnostics")
  expect_identical(extra$title, "score (|x| > 1)")
  expect_null(extra$.footnotes)
  expect_identical(fields[[match("score", namesInOrder)]]$.footnotes, if (id == "right") list(0L))
  expect_identical(plainReport[[paste0(id, "_diagnostics")]]$data[[1L]]$label, "a &lt; b &amp; c")
  expect_equal(plainValues[[id]]$score$score_threshold, c(.5, .5, NA_real_))
  expect_identical(plainReport[[id]]$data[[3L]]$score_threshold, "NA")
  expect_true(is.na(plainValues[[id]]$scale$scale[3]) && is.na(plainValues[[id]]$N$N[3]))
  rows <- plainReport[[id]]$data[1:2]
  expect_equal(vapply(rows, `[[`, 0, "score"), c(2, -2))
  expect_equal(vapply(rows, `[[`, 0, "scale"), c(1, 2) * sqrt(5))
  expect_equal(vapply(rows, `[[`, 0, "N"), c(7, 7))
}
partialThreshold <- lapply(plain, jsonlite::parse_json)
partialThreshold[[1L]]$results$left$data[[1L]]$score <- "NA"
partTable <- means$poolJaspAnalysis(partialThreshold, plain[[1L]])$results$left
expect_identical(partTable$data[[1L]]$score, "NA")
expect_equal(partTable$data[[1L]]$score_threshold, 1)
expect_true(any(grepl("defined diagnostic", vapply(partTable$footnotes, `[[`, "", "text"))))
# Each run stays below its own cutoff. Applying the first cutoff to both
# would incorrectly flag the second run.
varying <- list(plainRun(1, cutoff = 2), plainRun(3, cutoff = 4))
varyingTable <- means$poolJaspAnalysis(varying, varying[[1]])$results$left
expect_equal(varyingTable$data[[1]]$score_threshold, 0)
expect_match(varyingTable$schema$fields[[3L]]$title, "2\u20134 across fits", fixed = TRUE)
badBounds <- plainRun(1, cutoff = c(3, 1))
expect_error(means$validateJaspPoolingDeclarations(badBounds), "ordered bounds")
disagree <- lapply(plain, jsonlite::parse_json)
disagree[[2]]$results$left$data[[1]]$N <- 8L
localFailure <- means$poolJaspAnalysis(disagree, plain[[1]])$results
expect_identical(localFailure$left$data[[1]]$N, "NA")
expect_equal(localFailure$left$data[[1]]$score, 2)
expect_equal(localFailure$right$data[[1]]$N, 7)
expect_equal(vapply(means$pooledAnalysis$results$descriptives$data, `[[`, 0, "average"), means$reference$mean, tolerance = 1e-10)
expect_equal(means$pooled[names(means$reference)], means$reference, tolerance = 1e-10,
             ignore_attr = TRUE)
meanRuns <- lapply(means$runs, jsonlite::fromJSON, simplifyVector = FALSE)
reference <- meanRuns[[1]]
reference$results$descriptives$data <- lapply(reference$results$descriptives$data, function(row) {
  row$average <- NA_real_
  row$samplingSE <- NA_real_
  row$.miCompleteDf <- 4
  row
})
verified <- poolTables(meanRuns, on_failure = "drop", reference = reference)
expect_true(all(attr(verified, "imputations")$retained))
attr(verified, "imputations") <- NULL
expect_identical(verified, poolTables(meanRuns))
differentDf <- meanRuns
differentDf[[1]]$results$descriptives$data[[1]]$.miCompleteDf <- 5
expect_error(poolTables(differentDf, on_failure = "drop", reference = reference), "degrees of freedom")
reordered <- meanRuns
reordered[[2]]$results$descriptives$data <- rev(reordered[[2]]$results$descriptives$data)
expect_error(poolTables(reordered), "Imputation 2.*row keys")
reordered <- meanRuns
reordered[[2]]$results$descriptives$schema$fields <- rev(reordered[[2]]$results$descriptives$schema$fields)
expect_error(poolTables(reordered), "Imputation 2.*columns")
renamed <- lapply(meanRuns, function(run) {
  table <- run$results$descriptives
  # An unannotated lookalike contains an obviously wrong value.
  run$results$descriptives$data[[1]]$average <- 1e6
  run$results$descriptives$data <- lapply(run$results$descriptives$data, function(row) {
    row$.miPooling <- NULL
    row
  })
  # The descriptor moves with the table and binds a differently named SE.
  table$name <- "anotherPhysicalName"
  table$data[[1]]$.miPooling <- gsub("samplingSE", "uncertainty", table$data[[1]]$.miPooling, fixed = TRUE)
  for (j in seq_along(table$schema$fields))
    if (table$schema$fields[[j]]$name == "samplingSE")
      table$schema$fields[[j]]$name <- "uncertainty"
  table$data <- lapply(table$data, function(row) {
    names(row)[names(row) == "samplingSE"] <- "uncertainty"
    row
  })
  run$results$anotherPhysicalName <- table
  run
})
expect_equal(poolTables(renamed, reference = renamed[[1]])$anotherPhysicalName, poolTables(meanRuns)$descriptives)
wrongUnits <- meanRuns
wrongUnits[[2]]$results$descriptives$data[[1]]$unit <- "lb/in^2"
expect_error(poolTables(wrongUnits), "carried|estimands")
differentLabel <- meanRuns
for (i in seq_along(differentLabel)) {
  descriptor <- differentLabel[[i]]$results$descriptives$data[[1]]$.miPooling
  differentLabel[[i]]$results$descriptives$data[[1]]$.miPooling <- sub('"identity":["unit"]', '"identity":[]', descriptor, fixed = TRUE)
}
differentLabel[[2]]$results$descriptives$data[[1]]$unit <- "lb/in^2"
expect_error(poolTables(differentLabel, reference = differentLabel[[1]]), "carried")
unknownRule <- meanRuns
descriptor <- unknownRule[[2]]$results$descriptives$data[[1]]$.miPooling
unknownRule[[2]]$results$descriptives$data[[1]]$.miPooling <- sub("rubinScalar", "averagePValues", descriptor, fixed = TRUE)
expect_match(unname(attr(poolTables(unknownRule), "tableErrors")), "Unsupported pooling rule")
expect_true(all(attr(poolTables(unknownRule, on_failure = "drop"), "imputations")$retained))
expect_error(means$validateJaspPoolingDeclarations(unknownRule[[2]]), "descriptives: Unsupported pooling rule")
missingColumn <- meanRuns
missingColumn[[1]]$results$descriptives$data[[1]]$samplingSE <- NULL
expect_error(poolTables(missingColumn), "samplingSE")
duplicateCell <- meanRuns
row <- duplicateCell[[1]]$results$descriptives$data[[1]]
duplicateCell[[1]]$results$descriptives$data[[1]] <- c(list(average = 1e6), row)
expect_error(poolTables(duplicateCell), "ambiguous source data")
missingRows <- lapply(meanRuns, function(run) {
  run$results$descriptives$data <- NULL
  run
})
expect_error(poolTables(missingRows), "pooling metadata")
misspelled <- meanRuns
descriptor <- misspelled[[1]]$results$descriptives$data[[1]]$.miPooling
misspelled[[1]]$results$descriptives$data[[1]]$.miPooling <- sub('"outputs"', '"outputss"', descriptor, fixed = TRUE)
expect_match(unname(attr(poolTables(misspelled), "tableErrors")), "metadata")
tinyUnits <- lapply(meanRuns, function(run) {
  run$results$descriptives$data <- lapply(run$results$descriptives$data, function(row) {
    row$average <- row$average * 1e-161
    row$samplingSE <- row$samplingSE * 1e-161
    row
  })
  run
})
expect_equal(poolTables(tinyUnits)$descriptives$pooledMeans$df, means$pooled$df, tolerance = 1e-10)

# Use custom column names and a the registered model order.
# A first-model comparison skips itself. An external reference has no row.
comparisonRun <- function(dat, reference, onlyFirst = FALSE) {
  native <- jaspBase:::create_cpp_jaspResults("Model comparisons", NULL)
  parent <- jaspBase:::jaspResultsR$new(native)
  parent <- jaspRegression:::miCapture(parent, enabled = TRUE)
  register <- jaspRegression:::registerMiModel
  parent <- register(parent, "baseline", lm(chl ~ 1, dat), referenceOnly = TRUE)
  showNull <- identical(reference, "first") && !onlyFirst
  if (showNull) parent <- register(parent, "null", lm(chl ~ 1, dat))
  parent <- register(parent, "bmi", lm(chl ~ bmi, dat))
  if (!onlyFirst) parent <- register(parent, "full", lm(chl ~ bmi + age, dat))
  table <- jaspRegression:::createJaspTable("Change", parent = parent)
  mi <- jaspRegression:::mi
  table$addColumnInfo(name = "block", type = "string", mi = mi("model"))
  table$addColumnInfo(name = "change", type = "number", mi = mi("F", ref = reference))
  if (showNull) table$addRows(list(block = "null", change = NA_real_))
  table$addRows(list(block = "bmi", change = if (onlyFirst) NA_real_ else 1))
  if (!onlyFirst) table$addRows(list(block = "full", change = 1))
  parent[["comparisons"]] <- table
  native$complete()
  native$getResults()
}
completed <- mice::complete(cholesterol$imp, "all")
firstRuns <- lapply(completed, comparisonRun, reference = "first")
first <- poolTables(firstRuns, reference = firstRuns[[1]])$comparisons$blockChange
expect_identical(first$referenceModelId, rep("null", 2L))
checkTest(subset(first, modelId == "bmi"), scalarTest(cholesterol$reduced, "bmi"), "Rubin")
checkTest(subset(first, modelId == "full"), mice::D1(cholesterol$full)$result[1, 1:4], "D1")
externalRuns <- lapply(completed, comparisonRun, reference = jaspRegression:::miModel("baseline"))
external <- poolTables(externalRuns, reference = externalRuns[[1]])$comparisons$blockChange
expect_true(all(external$referenceModelId == "baseline"))
checkTest(subset(external, modelId == "bmi"), scalarTest(cholesterol$reduced, "bmi"), "Rubin")
checkTest(subset(external, modelId == "full"), mice::D1(cholesterol$full)$result[1, 1:4], "D1")
empty <- lapply(completed[1:2], comparisonRun, reference = "first", onlyFirst = TRUE)
expect_equal(nrow(poolTables(empty, reference = empty[[1]])$comparisons$blockChange), 0L)
badDeclaration <- comparisonRun(completed[[1L]], jaspRegression:::miModel("unknown"))
badReference <- cholesterol$jaspPoolingReference(badDeclaration)
expect_error(cholesterol$validateJaspPoolingDeclarations(badReference), "comparisons: Unregistered")
badReport <- cholesterol$poolJaspAnalysis(rep(list(badDeclaration), 2L), reference = badReference)
expect_match(badReport$results$comparisons$error$errorMessage, "Unregistered")

# Only the affected table becomes unavailable, in both modes and both interfaces.
breakTable <- function(run, problem) {
  tab <- run$results$modelContainer$collection$modelContainer_coeffTable
  spec <- jsonlite::parse_json(tab$data[[1]]$.miPooling)
  if (problem == "rule") spec$outputs[[1]]$rule <- "unknownRule"
  if (problem == "display") spec$outputs[[1]]$display$cells$SE <- "absentOutput"
  if (problem == "displayTarget") names(spec$outputs[[1]]$display$cells)[1L] <- "absentTarget"
  if (problem == "displayConfidence") spec$outputs[[1]]$display$confLevel <- 1
  if (problem == "binding") spec$outputs[[1]]$inputs$estimate <- "typo"
  tab$data[[1]]$.miPooling <- as.character(jsonlite::toJSON(spec, auto_unbox = TRUE))
  run$results$modelContainer$collection$modelContainer_coeffTable <- tab
  run
}
good <- cholesterol$jaspResults[1:6]
for (mode in c("error", "drop")) {
  expect_error(cholesterol$poolJaspAnalysis(good, on_failure = mode), "reference")
  expect_error(cholesterol$poolJaspResults(good, reference = NULL, on_failure = mode), "reference")
}
valid <- cholesterol$poolJaspResults(good, reference = cholesterol$poolingReference)
expect_true(cholesterol$validateJaspPoolingDeclarations(cholesterol$poolingReference))
expect_error(cholesterol$validateJaspPoolingDeclarations(breakTable(good[[1]], "displayTarget")), "absentTarget")
expect_error(cholesterol$validateJaspPoolingDeclarations(breakTable(good[[1]], "displayConfidence")),
             "conf.level must be between zero and one")
for (problem in c("rule", "display", "binding")) {
  broken <- lapply(good, breakTable, problem = problem)
  ref <- cholesterol$jaspPoolingReference(broken[[1]])
  expect_error(cholesterol$validateJaspPoolingDeclarations(ref), "coeffTable")
  for (mode in c("error", "drop")) {
    # Exercise both a broken module declaration and a single bad result.
    for (persistent in c(TRUE, FALSE)) {
      input <- if (persistent) broken else c(good[1], broken[2], good[3:6])
      reference <- if (persistent) ref else cholesterol$poolingReference
      values <- cholesterol$poolJaspResults(input, reference = reference, on_failure = mode)
      expect_named(attr(values, "tableErrors"), "modelContainer_coeffTable")
      expect_setequal(names(values), setdiff(names(valid), "modelContainer_coeffTable"))
      expect_identical(values$modelContainer_anovaTable$overall, valid$modelContainer_anovaTable$overall)
      if (mode == "drop") expect_true(all(attr(values, "imputations")$retained))
      report <- cholesterol$poolJaspAnalysis(input, reference = reference, on_failure = mode)
      tabs <- report$results$modelContainer$collection
      expect_match(tabs$modelContainer_coeffTable$error$errorMessage, "Pooling is unavailable")
      expect_length(tabs$modelContainer_coeffTable$data, 0L)
      expect_equal(tabs$modelContainer_anovaTable$data[[1]]$F, valid$modelContainer_anovaTable$overall$F[1L])
    }
  }
}

cat("All three examples and all table-pooling checks passed.\n")
