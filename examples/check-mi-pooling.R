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
  actual <- jasp$coefficients[jasp$coefficients$modelId == model, ]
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
checkTest(ozone$jasp$overall, slope, "Rubin")
checkTest(ozone$jasp$blockChange, slope, "Rubin")

cholesterol <- runExample("mi-cholesterol.R")
checkCoefficients(cholesterol$jasp, "model0", cholesterol$reduced)
checkCoefficients(cholesterol$jasp, "model1", cholesterol$full)
checkTest(subset(cholesterol$jasp$overall, modelId == "model0"), scalarTest(cholesterol$reduced, "bmi"), "Rubin")
checkTest(subset(cholesterol$jasp$overall, modelId == "model1"), mice::D1(cholesterol$full)$result[1, 1:4], "D1")
checkTest(subset(cholesterol$jasp$blockChange, modelId == "model0"), scalarTest(cholesterol$reduced, "bmi"), "Rubin")
checkTest(subset(cholesterol$jasp$blockChange, modelId == "model1"), mice::D1(cholesterol$full, cholesterol$reduced)$result[1, 1:4], "D1")

# The pooled report puts the numbers back in the existing regression cells.
native <- cholesterol$pooledAnalysis$results$modelContainer$collection
expect_setequal(names(native), paste0("modelContainer_", c("summaryTable", "anovaTable", "coeffTable")))
containsMi <- function(row) any(startsWith(names(row), ".mi"))
for (table in native)
  expect_false(any(vapply(table$data, containsMi, FALSE)))
coefRows <- native$modelContainer_coeffTable$data
expect_equal(vapply(coefRows, `[[`, 0, "unstandCoeff"), cholesterol$jasp$coefficients$unstandCoeff, tolerance = 1e-10)
expect_equal(vapply(coefRows, `[[`, 0, "lower"), cholesterol$jasp$coefficients$lower, tolerance = 1e-10)
expect_equal(vapply(native$modelContainer_summaryTable$data, `[[`, 0, "Fc"), cholesterol$jasp$blockChange$F, tolerance = 1e-10)
expect_equal(native$modelContainer_anovaTable$data[[5]]$df, cholesterol$jasp$overall$df2[2], tolerance = 1e-10)
expect_null(native$modelContainer_summaryTable$data[[2]]$R2)
expect_null(coefRows[[2]]$standCoeff)

# Pool from a disk round trip, match by key after reordering, and reject a lost term.
runs <- cholesterol$jaspResults
path <- tempfile(fileext = ".rds")
saveRDS(runs, path)
poolTables <- cholesterol$poolJaspResults
expect_equal(poolTables(readRDS(path)), cholesterol$jasp)
unlink(path)
tables <- runs[[1]]$results$modelContainer$collection
for (id in names(tables))
  tables[[id]]$data <- rev(tables[[id]]$data)
runs[[1]]$results$modelContainer$collection <- tables
expect_equal(poolTables(runs), cholesterol$jasp)
runs[[1]]$results$modelContainer$collection$modelContainer_coeffTable$data[[2]] <- NULL
expect_error(poolTables(runs), "Imputation 1")

# Losing the last model's ANOVA test in every imputation must also be detected.
lostTests <- lapply(cholesterol$jaspResults, function(run) {
  rows <- run$results$modelContainer$collection$modelContainer_anovaTable$data
  run$results$modelContainer$collection$modelContainer_anovaTable$data <- Filter(
    function(row) !(row$.miRole == "overall" && row$.miModelId == "model1"), rows)
  run
})
expect_error(poolTables(lostTests), "key|hypothes")

# With two identical imputations the finite-df age-block D1 reference is undefined.
expect_error(poolTables(rep(cholesterol$jaspResults[1], 2)), "Finite-df D1 is undefined")
identicalRuns <- poolTables(rep(cholesterol$jaspResults[1], 6))
expect_true(all(is.finite(identicalRuns$overall$F)))

# Changing BMI units by a factor of a billion must preserve its joint tests.
scaledRuns <- vector("list", 5)
for (i in seq_along(scaledRuns)) {
  dat <- mice::complete(cholesterol$imp, i)
  dat$bmi <- dat$bmi * 1e9
  scaledRuns[[i]] <- runAnalysisSyntax(
    jaspRegression::RegressionLinear(data = dat, dependent = ~ chl, covariates = ~ bmi, factors = ~ age,
                     modelTerms = cholesterol$models, miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )[c("status", "results")]
}
original <- poolTables(cholesterol$jaspResults[seq_along(scaledRuns)])
rescaled <- poolTables(scaledRuns)
expect_equal(rescaled$overall, original$overall, tolerance = 1e-10)
expect_equal(rescaled$blockChange, original$blockChange, tolerance = 1e-10)

# Feed the pooler the native result JSON as well as the parsed JASP tables.
rawResults <- lapply(seq_along(scaledRuns), function(i) {
  jaspSyntax::clearDatasetState()
  result <- jaspRegression::RegressionLinear(data = mice::complete(cholesterol$imp, i),
    dependent = ~ chl, covariates = ~ bmi, factors = ~ age,
    modelTerms = cholesterol$models, miPooling = TRUE)
  result$.__enclos_env__$private$getResults()
})
expect_equal(poolTables(rawResults), original, tolerance = 1e-10)

# Exercise discovery on a native descriptive-statistics table with custom columns.
means <- runExample("mi-means.R")
expect_named(means$poolJaspResults(means$runs), "pooledMeans")
expect_equal(vapply(means$pooledAnalysis$results$descriptives$data, `[[`, 0, "average"), means$reference$mean, tolerance = 1e-10)
expect_equal(means$pooled[names(means$reference)], means$reference, tolerance = 1e-10,
             ignore_attr = TRUE)
meanRuns <- lapply(means$runs, jsonlite::fromJSON, simplifyVector = FALSE)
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
  table$data <- rev(lapply(table$data, function(row) {
    names(row)[names(row) == "samplingSE"] <- "uncertainty"
    row
  }))
  run$results$anotherPhysicalName <- table
  run
})
expect_equal(poolTables(renamed), poolTables(meanRuns))
wrongUnits <- meanRuns
wrongUnits[[2]]$results$descriptives$data[[1]]$unit <- "lb/in^2"
expect_error(poolTables(wrongUnits), "carried|estimands")
differentLabel <- meanRuns
for (i in seq_along(differentLabel)) {
  descriptor <- differentLabel[[i]]$results$descriptives$data[[1]]$.miPooling
  differentLabel[[i]]$results$descriptives$data[[1]]$.miPooling <- sub('"identity":["unit"]', '"identity":[]', descriptor, fixed = TRUE)
}
differentLabel[[2]]$results$descriptives$data[[1]]$unit <- "lb/in^2"
expect_error(poolTables(differentLabel), "carried")
unknownRule <- meanRuns
descriptor <- unknownRule[[2]]$results$descriptives$data[[1]]$.miPooling
unknownRule[[2]]$results$descriptives$data[[1]]$.miPooling <- sub("rubinScalar", "averagePValues", descriptor, fixed = TRUE)
expect_error(poolTables(unknownRule), "Unsupported pooling rule")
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
expect_error(poolTables(misspelled), "metadata")
tinyUnits <- lapply(meanRuns, function(run) {
  run$results$descriptives$data <- lapply(run$results$descriptives$data, function(row) {
    row$average <- row$average * 1e-161
    row$samplingSE <- row$samplingSE * 1e-161
    row
  })
  run
})
expect_equal(poolTables(tinyUnits)$pooledMeans$df, means$pooled$df, tolerance = 1e-10)

cat("All three examples and all table-pooling checks passed.\n")
