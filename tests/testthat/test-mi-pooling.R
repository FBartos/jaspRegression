context("Multiple-imputation pooling")

# jaspBase tests the pooling itself. These tests check what Linear Regression supplies to it.

miCars <- lapply(1:4, function(i) {
  data     <- transform(mtcars, cyl = factor(cyl))
  rows     <- seq(i, 32, by = 5)
  data$mpg[rows] <- data$mpg[rows] + c(1, -2, 2, -1)[i]
  data$wt[rows]  <- data$wt[rows] * c(0.9, 1.1, 1, 1.2)[i]
  data
})

miBlocks <- list(
  list(name = "model0", title = "Weight",               components = list("wt")),
  list(name = "model1", title = "Weight and cylinders", components = list("wt", "cyl"))
)

miRegression <- function(data, ..., miPooling = TRUE) {
  jaspSyntax::clearDatasetState()
  jaspRegression::RegressionLinear(data = data, ..., miPooling = miPooling)
}
miTables <- function(result) {
  if (is.null(result$results)) result <- jsonlite::fromJSON(jaspBase::resultsJson(result), simplifyVector = FALSE)
  result$results$modelContainer$collection
}
miColumn <- function(table, name) vapply(table$data, function(row) if (is.numeric(row[[name]])) row[[name]] else NA_real_, 0)

miAllTables <- function(data, ...) miRegression(data, dependent = ~ mpg, covariates = ~ wt, factors = ~ cyl, modelTerms = miBlocks,
  rSquaredChange = TRUE, fChange = TRUE, coefficientCi = TRUE, vovkSellke = TRUE, descriptives = TRUE, partAndPartialCorrelation = TRUE,
  covarianceMatrix = TRUE, collinearityDiagnostic = TRUE, residualStatistic = TRUE, residualCasewiseDiagnostic = TRUE,
  residualCasewiseDiagnosticType = "allCases", dfbetas = TRUE, dffits = TRUE, covarianceRatio = TRUE, leverage = TRUE, mahalanobis = TRUE, ...)

test_that("Linear Regression tables are pooled", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mitml")

  runs   <- lapply(miCars, miAllTables)
  pooled <- jaspBase::poolJaspResults(runs, runs[[1L]])
  expect_null(attr(pooled, "tableErrors"))
  expect_setequal(names(pooled), names(miTables(runs[[1L]])))

  small    <- mice::as.mira(lapply(miCars, function(data) lm(mpg ~ wt, data)))
  large    <- mice::as.mira(lapply(miCars, function(data) lm(mpg ~ wt + cyl, data)))
  expected <- rbind(summary(mice::pool(small), conf.int = TRUE), summary(mice::pool(large), conf.int = TRUE))
  expect_equal(unname(as.matrix(pooled$modelContainer_coeffTable[c("unstandCoeff", "SE", "t", "p", "lower", "upper")])),
               unname(as.matrix(expected[c("estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high")])))

  summary <- pooled$modelContainer_summaryTable
  r2      <- c(mice::pool.r.squared(small)[1L], mice::pool.r.squared(large)[1L])
  expect_equal(summary$R2, r2)
  expect_equal(summary$R2c, c(r2[1L], diff(r2)))
  expect_equal(unlist(summary[2L, c("Fc", "df1", "df2", "p")], use.names = FALSE), as.numeric(mice::D1(large, small)$result[1L, 1:4]))

  # the overall test and its denominator degrees of freedom, which are in the residual row
  null  <- mice::as.mira(lapply(miCars, function(data) lm(mpg ~ 1, data)))
  test  <- as.numeric(mice::D1(large, null)$result[1L, 1:4])
  anova <- pooled$modelContainer_anovaTable[4:6, ]
  expect_equal(c(anova$F[1L], anova$df[1:2], anova$p[1L]), test)

  # the covariances are those of the pooled estimates
  covariance <- pooled$modelContainer_coeffCovMatrixTable
  expect_equal(sqrt(covariance$wt[1L]), expected$std.error[2L])

  cooks <- vapply(miCars, function(data) cooks.distance(lm(mpg ~ wt + cyl, data)), numeric(32))
  expect_equal(pooled$modelContainer_influenceTable$cooksDistance, unname(rowMeans(cooks)))
})

test_that("pooling data do not change the Linear Regression tables", {
  ordinary <- miTables(miAllTables(miCars[[1L]], miPooling = FALSE))
  captured <- lapply(miTables(miAllTables(miCars[[1L]])), function(table) { table$pooling <- NULL; table })
  expect_identical(captured, ordinary)
})

test_that("predictor names cannot be confused with table columns", {
  fields <- c("model", "name", "dimension", "eigenvalue", "condIndex", "column.2", 'my "\u010d"\\\\weight', "literal &amp; < x >", ".mileage")
  set.seed(8123)
  data   <- as.data.frame(matrix(rnorm(40 * length(fields)), 40, dimnames = list(NULL, fields)), check.names = FALSE)
  data$y <- rowSums(data) + rnorm(40)
  runs   <- lapply(0:2, function(i) miRegression(
    transform(data, y = y + i * cos(1:40), check.names = FALSE), dependent = ~ y,
    covariates = as.formula(call("~", Reduce(function(a, b) call("+", a, b), lapply(fields, as.name)))),
    modelTerms = list(list(name = "model0", title = "All", components = as.list(fields))),
    covarianceMatrix = TRUE, collinearityDiagnostic = TRUE, residualCasewiseDiagnostic = TRUE, residualCasewiseDiagnosticType = "allCases", dfbetas = TRUE))
  expect_null(attr(jaspBase::poolJaspResults(runs, runs[[1L]]), "tableErrors"))

  native <- miTables(runs[[1L]])
  report <- miTables(jaspBase::poolJaspAnalysis(runs, runs[[1L]]))
  names(data)[seq_along(fields)] <- paste0("x", seq_along(fields))
  fit    <- lm(y ~ ., data)
  shown   <- native$modelContainer_coeffCovMatrixTable$schema$fields[-(1:2)]
  columns <- vapply(shown, `[[`, "", "name")
  expect_identical(vapply(shown, `[[`, "", "title"), fields)
  expect_false(any(duplicated(columns)) || any(c("model", "name") %in% columns))
  expect_equal(unlist(native$modelContainer_coeffCovMatrixTable$data[[1L]][columns], use.names = FALSE), unname(vcov(fit)["x1", -1L]))
  for (id in c("modelContainer_coeffCovMatrixTable", "modelContainer_collinearityTable", "modelContainer_influenceTable"))
    expect_equal(lapply(report[[id]]$data, `[[`, "name"), lapply(native[[id]]$data, `[[`, "name"))
})

test_that("options and data that cannot be pooled are refused", {
  status <- function(...) jsonlite::fromJSON(jaspBase::resultsJson(miRegression(..., dependent = ~ mpg, covariates = ~ wt, modelTerms = miBlocks[1L])))$status
  expect_identical(status(miCars[[1L]]), "complete")
  expect_identical(status(miCars[[1L]], method = "backward"), "validationError")
  expect_identical(status(miCars[[1L]], coefficientBootstrap = TRUE, coefficientBootstrapSamples = 100), "validationError")
  incomplete <- miCars[[1L]]
  incomplete$wt[3L] <- NA
  expect_identical(status(incomplete), "validationError")
  expect_identical(status(incomplete, miPooling = FALSE), "complete")
})
