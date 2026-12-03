# Run from the module root with the current jaspRegression installed and jaspTools set up.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))

jaspTools::setPkgOption("reinstall.modules", FALSE)

runCases <- function(args, analysis = jaspRegression::RegressionLinear, allMeasures = TRUE) {
  options <- list(residualCasewiseDiagnostic = TRUE, residualCasewiseDiagnosticType = "allCases",
                  dfbetas = allMeasures, dffits = allMeasures, covarianceRatio = allMeasures,
                  leverage = allMeasures, mahalanobis = TRUE)
  options[names(args)] <- args
  run <- jaspTools::runAnalysisSyntax(do.call(analysis, options), view = FALSE, quiet = TRUE)
  if (!identical(run$status, "complete"))
    stop(run$status, " ", run$results$errorMessage)
  if (identical(analysis, jaspRegression::RegressionLinear))
    run$results$modelContainer$collection$modelContainer_influenceTable
  else
    run$results$influenceTable
}

numbers <- function(table, field) {
  vapply(table$data, function(row) {
    value <- row[[field]]
    stopifnot(length(value) == 1L)
    if (is.numeric(value)) value else NA_real_
  }, 0)
}
same <- function(value, expected) {
  stopifnot(isTRUE(all.equal(unname(value), unname(expected), tolerance = 1e-10)))
}
flaggedCases <- function(table, field) {
  flagged <- vapply(table$data, function(row) length(row$.footnotes[[field]]) > 0L, FALSE)
  numbers(table, "caseN")[flagged]
}

checkMeasures <- function(table, fit, cases, unitLeverage = integer()) {
  ids <- as.character(cases)
  infl <- influence.measures(fit)
  rows <- match(ids, rownames(infl$infmat))
  metrics <- c(cooksDistance = "cook.d", dffits = "dffit", covarianceRatio = "cov.r", leverage = "hat")
  for (field in names(metrics)) {
    expected <- infl$infmat[rows, metrics[[field]]]
    expected[is.nan(expected)] <- NA_real_
    same(numbers(table, field), expected)
    same(flaggedCases(table, field), cases[which(infl$is.inf[rows, metrics[[field]]])])
  }
  dfb <- dfbetas(fit)
  for (term in names(coef(fit))) {
    field <- paste0("DFBETAS_", term)
    if (term %in% colnames(dfb)) {
      expected <- dfb[match(ids, rownames(dfb)), term]
      expected[is.nan(expected) | cases %in% unitLeverage] <- NA_real_
      same(numbers(table, field), expected)
      flagged <- abs(expected) > 1
      same(flaggedCases(table, field), cases[which(flagged)])
    } else {
      stopifnot(all(is.na(numbers(table, field))), !length(flaggedCases(table, field)))
    }
  }
  standardized <- rstandard(fit)
  standardized[is.nan(standardized)] <- NA_real_
  same(numbers(table, "stdResidual"), standardized[match(ids, names(standardized))])
  same(numbers(table, "caseN"), cases)
  response <- model.response(model.frame(fit))
  frameRows <- match(ids, rownames(model.frame(fit)))
  if (is.factor(response))
    stopifnot(identical(vapply(table$data, `[[`, "", "dependent"), as.character(response[frameRows])))
  else
    same(numbers(table, "dependent"), response[frameRows])
  same(numbers(table, "predicted"), fit$fitted.values[frameRows])
  same(numbers(table, "residual"), fit$residuals[frameRows])
}

modelBlock <- function(...) list(list(name = "model0", title = "Full model", components = list(...)))

cars <- data.frame(y = mtcars$mpg, x = mtcars$wt, w = rep(c(0, 1, 2, 1), 8))
weighted <- list(data = cars, dependent = ~ y, covariates = ~ x, weights = ~ w, modelTerms = modelBlock("x"),
                 residualCasewiseDiagnosticType = "cooksDistance", residualCasewiseDiagnosticCooksDistanceThreshold = 0.4,
                 coefficientEstimate = FALSE)
fit <- lm(y ~ x, cars, weights = w)
captured <- runCases(c(weighted, list(miPooling = TRUE)))
checkMeasures(captured, fit, seq_len(nrow(cars)))
stopifnot(isTRUE(jsonlite::fromJSON(captured$data[[1L]]$.miPooling)$version == 3))
same(numbers(captured, "mahalanobis"), (cars$x - mean(cars$x))^2 / var(cars$x))

# The Cook's-distance filter selects a single row after a case has been dropped.
cars$y[2L] <- NA
weighted$data <- cars
fit <- lm(y ~ x, cars, weights = w)
distances <- cooks.distance(fit)
selected <- as.numeric(names(distances)[which(distances > 0.4)])
stopifnot(identical(selected, 15))
checkMeasures(runCases(weighted), fit, selected)
weighted$residualCasewiseDiagnosticType <- "outliersOutside"
weighted$residualCasewiseDiagnosticZThreshold <- 1.5
standardized <- rstandard(fit)
selected <- as.numeric(names(standardized)[which(abs(standardized) > 1.5)])
checkMeasures(runCases(weighted), fit, selected)

cars <- data.frame(y = mtcars$mpg, x = mtcars$wt, z = mtcars$disp, f = factor(rep(0:1, 16)))
cars$x[cars$f == 0] <- 1
aliased <- list(data = cars, dependent = ~ y, covariates = ~ x + z, factors = ~ f,
               modelTerms = modelBlock("x", "z", "f", c("x", "f"), c("z", "f")), coefficientEstimate = FALSE)
fit <- lm(y ~ x + z + f + x:f + z:f, cars)
stopifnot(anyNA(coef(fit)), !is.na(coef(fit)[["z:f1"]]))
table <- runCases(aliased)
checkMeasures(table, fit, seq_len(nrow(cars)))
stopifnot(all(is.na(numbers(table, "mahalanobis"))))

cars <- data.frame(y = mtcars$mpg, x = mtcars$wt, z = mtcars$disp * 1e6)
names(cars)[1L] <- "Fuel efficiency"
x <- as.matrix(cars[c("x", "z")])
stopifnot(inherits(try(solve(cov(x)), silent = TRUE), "try-error"))
table <- runCases(list(data = cars, dependent = ~ `Fuel efficiency`, covariates = ~ x + z,
                       modelTerms = modelBlock("x", "z")), allMeasures = FALSE)
scaled <- scale(x)
same(numbers(table, "mahalanobis"), mahalanobis(scaled, FALSE, cov(scaled)))
same(numbers(table, "cooksDistance"), cooks.distance(lm(`Fuel efficiency` ~ x + z, cars)))
same(numbers(table, "dependent"), cars[["Fuel efficiency"]])

cars <- data.frame(y = mtcars$mpg, x = mtcars$wt, f = factor(seq_len(nrow(mtcars)) == 8L))
fit <- lm(y ~ x + f, cars)
table <- runCases(list(data = cars, dependent = ~ y, covariates = ~ x, factors = ~ f, modelTerms = modelBlock("x", "f")))
checkMeasures(table, fit, seq_len(nrow(cars)), unitLeverage = 8L)

cars <- data.frame(y = factor(mtcars$am), x = mtcars$wt)
fit <- glm(y ~ x, family = binomial(), data = cars)
table <- runCases(list(data = cars, dependent = ~ y, covariates = ~ x, modelTerms = modelBlock("x")),
                  jaspRegression::RegressionLogistic)
checkMeasures(table, fit, seq_len(nrow(cars)))

cat("Influential cases passed for zero weights, ordinary filters, aliased and unit-leverage fits, scaling, and logistic regression.\n")
