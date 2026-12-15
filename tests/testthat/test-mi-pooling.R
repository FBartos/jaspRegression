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


# Logistic regression, correlation and the generalized linear model ----

miRun    <- function(analysis, data, ...) { jaspSyntax::clearDatasetState(); getExportedValue("jaspRegression", analysis)(data = data, ..., miPooling = TRUE) }
miPool   <- function(analysis, ..., data = miCars, modelComparison = "coefficient") {
  runs   <- lapply(data, function(data) miRun(analysis, data, ...))
  pooled <- jaspBase::poolJaspResults(runs, runs[[1L]], modelComparison = modelComparison)
  expect_null(attr(pooled, "tableErrors"))
  pooled
}
miResult <- function(result) if (is.null(result$results)) jsonlite::fromJSON(jaspBase::resultsJson(result), simplifyVector = FALSE) else result
miStatus <- function(...) miResult(miRun(...))$status
miReason <- function(table, column) unique(attr(table, "cells")$reason[attr(table, "cells")$column == column])
miMice   <- function(fits, ...) summary(mice::pool(mice::as.mira(fits), ...), conf.int = TRUE)
values   <- function(table, columns) unname(as.matrix(table[columns]))

miLogistic <- lapply(miCars, function(data) transform(data, vs = factor(vs), gear = factor(gear)))
logistic   <- function(..., data = miLogistic, modelComparison = "coefficient") miPool("RegressionLogistic", data = data, modelComparison = modelComparison, dependent = ~ vs,
  covariates = ~ wt + qsecs, oddsRatio = TRUE, coefficientCi = TRUE, modelTerms = list(list(name = "model0", title = "M0", components = list("wt")), list(name = "model1", title = "M1", components = list("wt", "qsecs"))), ...)
miLogistic <- lapply(miLogistic, function(data) transform(data, qsecs = round(qsec / 4 + rep(c(-1, 1), 16))))

test_that("Logistic Regression tables are pooled", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mitml")
  small    <- lapply(miLogistic, function(data) glm(vs ~ wt, binomial, data))
  large    <- lapply(miLogistic, function(data) glm(vs ~ wt + qsecs, binomial, data))
  expected <- rbind(miMice(small, dfcom = Inf), miMice(large, dfcom = Inf))

  pooled <- logistic(confusionMatrix = TRUE, accuracy = TRUE, descriptives = TRUE, multicollinearity = TRUE, coefficientStandardized = TRUE)
  table  <- pooled$estimatesTable
  expect_equal(values(table, c("est", "se", "zval", "pval")), values(expected, c("estimate", "std.error", "statistic", "p.value")))
  expect_equal(table$waldsta, expected$statistic^2)
  expect_equal(table$or, exp(expected$estimate))
  expect_equal(values(table, c("cilo", "ciup")), exp(values(expected, c("conf.low", "conf.high"))))
  expect_equal(values(logistic(coefficientCiAsOddsRatio = FALSE)$estimatesTable, c("cilo", "ciup")), values(expected, c("conf.low", "conf.high")))

  # M0 has no comparison in the ordinary table
  summary <- pooled$modelSummary
  expect_true(all(is.na(summary[1L, c("chi", "ddf", "pvl")])))
  expect_equal(unlist(summary[2L, c("chi", "ddf", "pvl")], use.names = FALSE), as.numeric(mitml::testModels(large, small, method = "D1")$test[c(1, 2, 4)]))
  likelihood <- logistic(modelComparison = "likelihood")$modelSummary
  expect_equal(unlist(likelihood[2L, c("chi", "ddf", "pvl")], use.names = FALSE), as.numeric(mice::D2(mice::as.mira(large), mice::as.mira(small), use = "likelihood")$result[1L, c(1, 2, 4)]))

  correct <- rowMeans(vapply(large, function(fit) { hit <- (fitted(fit) > 0.5) == (fit$model$vs == "1"); c(tapply(hit, fit$model$vs, mean), mean(hit)) }, numeric(3)))
  expect_equal(pooled$perfDiag_confusionMatrix$perCorrect, 100 * unname(correct))
  expect_equal(pooled$perfDiag_performanceMetrics$val, unname(correct[3L]))
})

test_that("the Wald statistic of Logistic Regression is left out if it does not use the robust standard errors", {
  robust <- logistic(robustSe = TRUE)$estimatesTable
  expect_true(all(is.finite(robust$zval)))
  expect_match(miReason(robust[4L, ], "waldsta"), "not the squared ratio", all = FALSE)
})

test_that("correlations are pooled as Fisher's z", {
  pairs   <- list(c("mpg", "wt"), c("mpg", "hp"), c("wt", "hp"))
  rubin   <- function(method, se) t(vapply(pairs, function(pair) {
    r      <- vapply(miCars, function(data) cor(data[[pair[1L]]], data[[pair[2L]]], method = method), 0)
    pooled <- mice::pool.scalar(atanh(r), vapply(r, se, 0)^2, n = Inf)
    z      <- c(pooled$qbar, sqrt(pooled$t))
    c(tanh(z[1L]), 2 * pt(-abs(z[1L] / z[2L]), pooled$df), tanh(z[1L] + c(-1, 1) * qt(0.975, pooled$df) * z[2L]))
  }, numeric(4)))
  kendall <- function(tau) sqrt(2 / (32 * 31) * (1 - tau^2 + 60 * (1 / 9 - 4 * asin(sin(pi / 2 * tau) / 2)^2 / pi^2))) / (1 - tau^2) # Xu et al. (2013), delta method
  columns <- function(test) paste(test, c("estimate", "p.value", "lower.ci", "upper.ci"), sep = "_")
  skip_if_not_installed("mice")

  pooled <- miPool("Correlation", variables = ~ mpg + wt + hp, spearman = TRUE, kendallsTauB = TRUE, ci = TRUE, effectSize = TRUE, sampleSize = TRUE, covariance = TRUE)$mainTable
  expect_equal(values(pooled, columns("pearson")), rubin("pearson", function(r) 1 / sqrt(29)))
  expect_equal(values(pooled, columns("kendall")), rubin("kendall", kendall))
  expect_equal(pooled$pearson_effect.size, atanh(pooled$pearson_estimate))
  expect_equal(pooled$sample.size, rep(32, 3))
  expect_equal(pooled$covariance[1L], mean(vapply(miCars, function(data) cov(data$mpg, data$wt), 0)))

  # the matrix has the same correlations above its diagonal, and does not need the effect sizes
  matrix <- miPool("Correlation", variables = ~ mpg + wt + hp, ci = TRUE, pairwiseDisplay = FALSE)$mainTable
  expect_equal(values(matrix[1L, ], paste0("wt_", columns("pearson"))), values(pooled[1L, ], columns("pearson")))
  expect_equal(values(matrix[1:2, ], paste0("hp_", columns("pearson"))), values(pooled[2:3, ], columns("pearson")))
})

test_that("correlations without a standard error or two-sided test keep their estimate", {
  oneSided <- miPool("Correlation", variables = ~ mpg + wt, ci = TRUE, alternative = "less")$mainTable
  expect_true(is.finite(oneSided$pearson_estimate))
  expect_true(all(is.na(oneSided[c("pearson_p.value", "pearson_lower.ci")])))
  expect_match(miReason(oneSided, "pearson_p.value"), "One-sided")

  partial <- miPool("Correlation", variables = ~ mpg + wt, partialOutVariables = ~ hp, spearman = TRUE)$mainTable
  expect_true(is.finite(partial$pearson_p.value))
  expect_true(is.finite(partial$spearman_estimate))
  expect_match(miReason(partial, "spearman_p.value"), "no standard error")
})

test_that("flagged correlations have the stars of the pooled p-value", {
  stars <- function(...) {
    runs   <- lapply(miCars, function(data) miRun("Correlation", data, variables = ~ mpg + wt, significanceFlagged = TRUE, ...))
    report <- miResult(jaspBase::poolJaspAnalysis(runs, runs[[1L]]))$results$mainTable
    names(Filter(function(markers) "***" %in% unlist(markers), report$data[[1L]]$.footnotes))
  }
  expect_identical(stars(), "pearson_p.value")
  expect_identical(stars(significanceReport = FALSE), "pearson_estimate")
})

miContrasts <- lapply(1:2, function(i) list(isContrast = TRUE, name = paste("Contrast", i), levels = list("4", "6", "8"), values = list(c("-1", "1", "0"), c("0", "-1", "1"))[[i]] |> as.list()))
miGlm       <- function(family, link, ..., dependent = ~ mpg, nuisance = FALSE) miPool("GeneralizedLinearModel", dependent = dependent, covariates = ~ wt, factors = ~ cyl,
  modelTerms = list(list(components = "wt", isNuisance = nuisance), list(components = "cyl", isNuisance = FALSE)), family = family, link = link, ...)

test_that("Generalized Linear Model tables are pooled", {
  skip_if_not_installed("mice")
  fits     <- lapply(miCars, function(data) glm(mpg ~ wt + cyl, Gamma("log"), data))
  expected <- miMice(fits)
  pooled   <- miGlm("gamma", "log", coefficientCi = TRUE, marginalMeansVars = list(list(variable = "cyl")), marginalMeansCi = TRUE, marginalMeansComparison = TRUE, marginalMeansComparisonWith = 3,
                    marginalMeansContrast = TRUE, contrasts = miContrasts, devianceGoodnessOfFit = TRUE, standardizedResidualOutlierTable = TRUE)
  expect_equal(values(pooled$estimatesTable, c("est", "se", "testStat", "pval", "ciLow", "ciUpp")), values(expected, c("estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high")))

  test <- function(reference) as.numeric(mice::D1(mice::as.mira(fits), mice::as.mira(lapply(miCars, function(data) glm(reference, Gamma("log"), data))))$result[1L, c(1, 2, 4)])
  expect_equal(unlist(pooled$modelSummary[2L, c("chi", "ddf", "pvl")], use.names = FALSE), test(mpg ~ 1))
  nuisance <- miGlm("gamma", "log", nuisance = TRUE)$modelSummary
  expect_equal(unlist(nuisance[2L, c("chi", "ddf", "pvl")], use.names = FALSE), test(mpg ~ wt))
  expect_true(all(is.na(nuisance[1L, c("chi", "ddf", "pvl")])))

  # marginal means are pooled on the scale of the link, and contrasts on the scale of the response
  rubin    <- function(emm) lapply(seq_len(nrow(emm[[1L]])), function(row)
    mice::pool.scalar(vapply(emm, function(x) x[row, "estimate"], 0), vapply(emm, function(x) x[row, "SE"]^2, 0), n = emm[[1L]]$df[1L] + 1))
  grids    <- lapply(fits, emmeans::emmeans, specs = "cyl")
  frame    <- function(x) { x <- as.data.frame(x); names(x)[names(x) %in% c("emmean", "response")] <- "estimate"; x }
  means    <- rubin(lapply(grids, frame))
  table    <- pooled$emmContainer_emmSummary
  estimate <- vapply(means, `[[`, 0, "qbar"); se <- sqrt(vapply(means, `[[`, 0, "t")); df <- vapply(means, `[[`, 0, "df")
  expect_equal(table$estimate, exp(estimate))
  expect_equal(table$se, exp(estimate) * se)
  expect_equal(table$lowerCI, exp(estimate - qt(0.975, df) * se))
  expect_equal(table$pval, 2 * pt(-abs((estimate - 3) / se), df))
  contrasts <- rubin(lapply(grids, function(grid) frame(emmeans::contrast(emmeans::regrid(grid), list(a = c(-1, 1, 0), b = c(0, -1, 1))))))
  table     <- pooled$emmContainer_contrastsTable
  expect_equal(table$estimate, vapply(contrasts, `[[`, 0, "qbar"))
  expect_equal(table$se, sqrt(vapply(contrasts, `[[`, 0, "t")))
  p         <- 2 * pt(-abs(table$estimate / table$se), vapply(contrasts, `[[`, 0, "df"))
  expect_equal(table$pval, p.adjust(p, "holm"))

  expect_match(miReason(pooled$modelFitTable, "pval"), "saturated model")
  expect_match(miReason(pooled$diagnosticsContainer_outlierTables_standardizedResidualOutlierTable, "residScore"), "influential cases")
})

test_that("marginal means at the levels of a covariate are pooled by their position", {
  contrasts <- lapply(miContrasts, function(contrast) { contrast$levels <- list("a", "b", "c"); contrast })
  for (adjustment in c("tukey", "scheffe", "mvt")) {
    pooled <- miGlm("gaussian", "identity", marginalMeansVars = list(list(variable = "wt")), marginalMeansContrast = TRUE, contrasts = contrasts, marginalMeansPAdjustment = adjustment)
    expect_equal(pooled$emmContainer_emmSummary$wt[2L], mean(vapply(miCars, function(data) mean(data$wt), 0)))
    expect_identical(all(is.finite(pooled$emmContainer_contrastsTable$pval)), adjustment != "mvt")
  }
})

test_that("multinomial and ordinal models are pooled", {
  data <- lapply(miLogistic, function(data) transform(data, rating = factor(rep(1:3, length.out = 32))))
  for (model in c("multinomialLogistic", "ordinalLogistic")) {
    arguments <- list(analysis = "GeneralizedLinearModel", data = data, dependent = ~ rating, covariates = ~ wt, modelTerms = list(list(components = "wt", isNuisance = FALSE)),
                      family = "other", otherGlmModel = model, coefficientCi = TRUE)
    pooled    <- do.call(miPool, arguments)
    fits      <- lapply(data, function(data) VGAM::vglm(rating ~ wt, if (model == "multinomialLogistic") VGAM::multinomial() else VGAM::cumulative(link = "logitlink", parallel = TRUE), data))
    estimates <- t(vapply(fits, VGAM::coef, VGAM::coef(fits[[1L]])))
    within    <- Reduce(`+`, lapply(fits, VGAM::vcov)) / 4
    expect_equal(pooled$estimatesTable$est, unname(colMeans(estimates)), info = model)
    expect_equal(pooled$estimatesTable$se, unname(sqrt(diag(within) + 5 / 4 * apply(estimates, 2, var))), info = model)
    slopes    <- grep("wt", colnames(estimates))
    if (requireNamespace("mitml", quietly = TRUE)) {

      d1      <- mitml::testConstraints(qhat = t(estimates), uhat = simplify2array(lapply(fits, VGAM::vcov)), constraints = paste0("`", colnames(estimates)[slopes], "`"), method = "D1")$test
      expect_equal(unlist(pooled$modelSummary[2L, c("chi", "ddf", "pvl")], use.names = FALSE), as.numeric(d1[c(1, 2, 4)]), info = model)
    }
    expect_true(is.finite(do.call(miPool, c(arguments, modelComparison = "likelihood"))$modelSummary$pvl[2L]), info = model)
  }
})

test_that("options of these analyses that cannot be pooled are refused", {
  logistic <- function(...) miStatus("RegressionLogistic", ..., dependent = ~ vs, covariates = ~ wt, modelTerms = list(list(name = "model0", title = "M0", components = list("wt"))))
  expect_identical(logistic(miLogistic[[1L]]), "complete")
  expect_identical(logistic(miLogistic[[1L]], method = "forward"), "validationError")
  expect_identical(logistic(miLogistic[[1L]], coefficientBootstrap = TRUE, coefficientBootstrapSamples = 100), "validationError")
  incomplete <- miLogistic[[1L]]
  incomplete$wt[3L] <- NA
  expect_identical(logistic(incomplete), "validationError")
  expect_identical(miStatus("Correlation", incomplete, variables = ~ mpg + wt), "validationError")
  expect_identical(miStatus("Correlation", miCars[[1L]], variables = ~ mpg + wt, ci = TRUE, ciBootstrap = TRUE, ciBootstrapSamples = 100), "validationError")
  model <- function(data, ...) miStatus("GeneralizedLinearModel", data, dependent = ~ vs, covariates = ~ wt, modelTerms = list(list(components = "wt", isNuisance = FALSE)), ...)
  expect_identical(model(incomplete, family = "bernoulli", link = "logit"), "validationError")
  expect_identical(model(miLogistic[[1L]], family = "other", otherGlmModel = "firthLogistic"), "validationError")
})

test_that("pooling data do not change the tables of these analyses", {
  strip <- function(x) if (is.list(x)) lapply(x[setdiff(names(x) %||% seq_along(x), "pooling")], strip) else x
  `%||%` <- function(a, b) if (is.null(a)) b else a
  compare <- function(analysis, data, ...) {
    run <- function(miPooling) { jaspSyntax::clearDatasetState(); miResult(getExportedValue("jaspRegression", analysis)(data = data, ..., miPooling = miPooling))$results }
    expect_identical(strip(run(TRUE)), strip(run(FALSE)), info = analysis)
  }
  compare("RegressionLogistic", miLogistic[[1L]], dependent = ~ vs, covariates = ~ wt, modelTerms = list(list(name = "model0", title = "M0", components = list("wt"))), oddsRatio = TRUE, coefficientCi = TRUE,
          vovkSellke = TRUE, confusionMatrix = TRUE, multicollinearity = TRUE, coefficientStandardized = TRUE)
  for (pairwise in c(TRUE, FALSE)) compare("Correlation", miCars[[1L]], variables = ~ mpg + wt + hp, kendallsTauB = TRUE, ci = TRUE, significanceFlagged = TRUE, sampleSize = TRUE, covariance = TRUE,
                                           assumptionCheckPairwiseShapiro = TRUE, pairwiseDisplay = pairwise)
  compare("GeneralizedLinearModel", miCars[[1L]], dependent = ~ mpg, covariates = ~ wt, factors = ~ cyl, modelTerms = list(list(components = "wt", isNuisance = FALSE), list(components = "cyl", isNuisance = FALSE)),
          family = "gamma", link = "log", coefficientCi = TRUE, marginalMeansVars = list(list(variable = "cyl")), marginalMeansContrast = TRUE, contrasts = miContrasts, tolerance = TRUE, vif = TRUE,
          devianceGoodnessOfFit = TRUE, quantileResidualOutlierTable = TRUE, setSeed = TRUE)
})
