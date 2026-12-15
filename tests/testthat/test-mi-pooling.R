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
  total      <- function(fits) Reduce(`+`, lapply(fits, vcov)) / 4 + (1 + 1 / 4) * cov(t(vapply(fits, coef, coef(fits[[1L]]))))
  upper      <- total(large$analyses)[-1L, -1L]
  upper[lower.tri(upper)] <- NA
  expect_equal(unname(as.matrix(covariance[2:4, -(1:2)])), unname(upper))
  expect_equal(unlist(covariance[1L, -(1:2)], use.names = FALSE), c(total(small$analyses)["wt", "wt"], NA, NA))

  # the collinearity of the stacked scaled designs
  stacked <- svd(do.call(rbind, lapply(large$analyses, function(fit) scale(model.matrix(fit), FALSE, sqrt(colSums(model.matrix(fit)^2))))) / 2)
  shares  <- t(stacked$v^2) / stacked$d^2
  collinearity <- pooled$modelContainer_collinearityTable[3:6, ]
  expect_equal(collinearity$dimension, as.character(1:4))
  expect_equal(collinearity$eigenvalue, stacked$d^2)
  expect_equal(unname(as.matrix(collinearity[5:8])), unname(sweep(shares, 2L, colSums(shares), "/")))

  # the likelihood version
  likelihood <- jaspBase::poolJaspResults(runs, runs[[1L]], modelComparison = "likelihood")$modelContainer_summaryTable
  expect_equal(unlist(likelihood[2L, c("Fc", "df1", "df2", "p")], use.names = FALSE), as.numeric(mice::D2(large, small, use = "likelihood")$result[1L, 1:4]))

  cooks <- vapply(miCars, function(data) cooks.distance(lm(mpg ~ wt + cyl, data)), numeric(32))
  expect_equal(pooled$modelContainer_influenceTable$cooksDistance, unname(rowMeans(cooks)))
  expect_equal(pooled$modelContainer_influenceTable$caseN, as.character(1:32))
})

test_that("weighted regression and regression without intercept are pooled", {
  skip_if_not_installed("mice")
  data <- lapply(miCars, transform, weight = rep(1:4, 8))
  fit  <- list(
    weighted    = list(formula = mpg ~ wt + hp,     settings = list(weights = ~ weight)),
    noIntercept = list(formula = mpg ~ wt + hp - 1, settings = list(interceptTerm = FALSE))
  )
  for (name in names(fit)) {
    runs   <- lapply(data, function(data) do.call(miRegression, c(list(data, dependent = ~ mpg, covariates = ~ wt + hp, fChange = TRUE, rSquaredChange = TRUE,
      modelTerms = list(list(name = "model0", title = "All", components = list("wt", "hp")))), fit[[name]]$settings)))
    pooled <- jaspBase::poolJaspResults(runs, runs[[1L]])
    expect_null(attr(pooled, "tableErrors"), info = name)
    fits   <- lapply(data, function(data) if (name == "weighted") lm(fit[[name]]$formula, data, weights = weight) else lm(fit[[name]]$formula, data))
    expect_equal(unname(as.matrix(pooled$modelContainer_coeffTable[c("unstandCoeff", "SE", "t", "p")])),
                 unname(as.matrix(summary(mice::pool(mice::as.mira(fits)))[c("estimate", "std.error", "statistic", "p.value")])), info = name)
    expect_true(all(is.na(pooled$modelContainer_summaryTable$R2)), info = name)
    expect_true(is.finite(pooled$modelContainer_summaryTable$Fc), info = name)
  }
})

test_that("a model with only an intercept keeps its summary", {
  runs   <- lapply(miCars, miRegression, dependent = ~ mpg, modelTerms = list(list(name = "model0", title = "Intercept", components = list())), rSquaredChange = TRUE, fChange = TRUE)
  pooled <- jaspBase::poolJaspResults(runs, runs[[1L]])
  expect_null(attr(pooled, "tableErrors"))
  expect_equal(pooled$modelContainer_summaryTable$RMSE, sqrt(mean(vapply(miCars, function(data) var(data$mpg), 0))))
})

test_that("level 1 of factor g is not confused with the covariate g1", {
  skip_if_not_installed("mice")
  set.seed(11)
  data   <- data.frame(g = factor(rep(0:1, 20)), g1 = rnorm(40))
  data   <- lapply(1:4, function(i) transform(data, y = 2 * (g == "1") + g1 / 10 + rnorm(40)))
  runs   <- lapply(data, miRegression, dependent = ~ y, covariates = ~ g1, factors = ~ g, fChange = TRUE, covarianceMatrix = TRUE, collinearityDiagnostic = TRUE,
                   residualCasewiseDiagnostic = TRUE, dfbetas = TRUE, modelTerms = list(list(name = "model0", title = "All", components = list("g", "g1"))))
  pooled <- jaspBase::poolJaspResults(runs, runs[[1L]])
  # the ordinary influence table has one column DFBETAS_g1 for both
  expect_identical(names(attr(pooled, "tableErrors")), "modelContainer_influenceTable")
  expect_match(attr(pooled, "tableErrors"), "have the name DFBETAS_g1")
  # lm() gives both coefficients the name g1, which mice cannot tell apart either
  fits   <- mice::as.mira(lapply(data, function(data) lm(y ~ g + other, transform(data, other = g1))))
  null   <- mice::as.mira(lapply(data, function(data) lm(y ~ 1, data)))
  test   <- as.numeric(mice::D1(fits, null)$result[1L, 1:4])
  expect_equal(unlist(pooled$modelContainer_summaryTable[c("Fc", "df1", "df2", "p")], use.names = FALSE), test)
  expect_equal(pooled$modelContainer_coeffTable$SE, summary(mice::pool(fits))$std.error)
  stacked <- svd(do.call(rbind, lapply(fits$analyses, function(fit) scale(model.matrix(fit), FALSE, sqrt(colSums(model.matrix(fit)^2))))) / 2)
  shares  <- t(stacked$v^2) / stacked$d^2
  expect_equal(unname(as.matrix(pooled$modelContainer_collinearityTable[-(1:4)])), unname(sweep(shares, 2L, colSums(shares), "/")))
  total   <- Reduce(`+`, lapply(fits$analyses, vcov)) / 4 + (1 + 1 / 4) * cov(t(vapply(fits$analyses, coef, numeric(3))))
  covariance <- unname(as.matrix(pooled$modelContainer_coeffCovMatrixTable[-(1:2)]))
  expect_equal(covariance[upper.tri(covariance, diag = TRUE)], unname(total[-1L, -1L])[upper.tri(covariance, diag = TRUE)])
})

test_that("a threshold percentage does not replace the diagnostic of another variable", {
  data    <- lapply(miCars, function(data) data.frame(y = data$mpg, x = data$wt, x_threshold = data$hp))
  runs    <- lapply(data, miRegression, dependent = ~ y, covariates = ~ x + x_threshold, residualCasewiseDiagnostic = TRUE, dfbetas = TRUE,
                    modelTerms = list(list(name = "model0", title = "All", components = list("x", "x_threshold"))))
  pooled  <- jaspBase::poolJaspResults(runs, runs[[1L]])$modelContainer_influenceTable
  dfbetas <- vapply(data, function(data) dfbetas(lm(y ~ x + x_threshold, data))[, "x_threshold"], numeric(32))
  expect_equal(pooled$DFBETAS_x_threshold, unname(rowMeans(dfbetas)))
  expect_false(anyDuplicated(names(pooled)) > 0L)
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
  for (table in list(c("modelContainer_coeffCovMatrixTable", "name"), c("modelContainer_collinearityTable", "dimension"), c("modelContainer_influenceTable", "caseN"))) {
    rows <- lapply(native[[table[1L]]]$data, `[[`, table[2L])
    expect_false(any(vapply(rows, is.null, NA)))
    expect_equal(lapply(report[[table[1L]]]$data, `[[`, table[2L]), rows)
  }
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

test_that("part and partial correlations are left out where they have no common definition", {
  correlations <- function(data, ...) {
    runs   <- lapply(data, miRegression, dependent = ~ mpg, covariates = ~ wt + hp, factors = ~ cyl, partAndPartialCorrelation = TRUE,
                     modelTerms = list(list(name = "model0", title = "M0", components = list("wt")), list(name = "model1", title = "M1", components = list("wt", "hp", "cyl"))), ...)
    pooled <- jaspBase::poolJaspResults(runs, runs[[1L]])
    expect_null(attr(pooled, "tableErrors"))
    pooled$modelContainer_partialCorTable
  }
  part <- function(data, predictor, sign) {
    r2 <- function(terms) summary(lm(reformulate(terms, "mpg"), data))$r.squared
    sign * sqrt(r2(c("wt", "hp", "cyl")) - r2(setdiff(c("wt", "hp", "cyl"), predictor)))
  }

  pooled <- correlations(miCars)
  expect_equal(pooled$part[2:3], tanh(c(mean(vapply(miCars, function(data) atanh(part(data, "wt", -1)), 0)), mean(vapply(miCars, function(data) atanh(part(data, "hp", -1)), 0)))))
  expect_equal(pooled$part[4L], sqrt(mean(vapply(miCars, part, 0, predictor = "cyl", sign = 1)^2))) # a factor has no sign

  # with one value per group of cyl, hp is redundant in one imputation. The model itself cannot be pooled then.
  redundant <- miCars
  redundant[[2L]]$hp <- 100 * as.integer(redundant[[2L]]$cyl)
  expect_error(correlations(redundant), "Imputation 2: .*Each coefficient needs a finite estimate")

  # without an intercept, R-squared is not a squared correlation
  expect_true(all(is.na(correlations(miCars, interceptTerm = FALSE)$part)))
})
