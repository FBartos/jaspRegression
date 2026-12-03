# Does age group explain cholesterol after adjusting for BMI?
source("inst/examples/mi-setup.R", local = TRUE)
source("inst/examples/poolJaspResults.R", local = TRUE)

# Age has three levels. BMI and cholesterol both have missing observations.
imp <- mice(nhanes2[c("age", "bmi", "chl")], m = 20, maxit = 10, seed = 42, printFlag = FALSE)
models <- list(
  list(name = "model0", title = "BMI", components = list("bmi")),
  list(name = "model1", title = "BMI and age", components = list("bmi", "age"))
)

# Store the ordinary JASP results with pooling information attached to their rows.
analyse <- function(dat, coefficients = TRUE, ...) {
  result <- runAnalysisSyntax(
    jaspRegression::RegressionLinear(data = dat, dependent = ~ chl, covariates = ~ bmi,
                     factors = ~ age, modelTerms = models, coefficientEstimate = coefficients,
                     descriptives = TRUE, covarianceMatrix = TRUE, collinearityDiagnostic = TRUE, coefficientCi = TRUE, fChange = TRUE,
                     partAndPartialCorrelation = TRUE, residualStatistic = TRUE, rSquaredChange = TRUE,
                     residualCasewiseDiagnostic = TRUE, residualCasewiseDiagnosticCooksDistanceThreshold = 4 / nrow(dat),
                     leverage = TRUE, miPooling = TRUE, ...),
    view = FALSE, quiet = TRUE
  )
  list(name = "RegressionLinear", status = result$status, results = result$results)
}

# The runner supplies the intended layout once, before analysing the imputations.
# Keep the original case roster for the casewise table. These placeholders
# allow a reference fit and contribute no values to the pooled report.
referenceData <- imp$data[c("chl", "bmi", "age")]
for (variable in c("chl", "bmi"))
  referenceData[[variable]][is.na(referenceData[[variable]])] <- mean(referenceData[[variable]], na.rm = TRUE)
stopifnot(identical(levels(droplevels(referenceData$age)), levels(imp$data$age)))
poolingReference <- jaspPoolingReference(analyse(referenceData))
jaspResults <- lapply(seq_len(imp$m), function(i) analyse(complete(imp, i)))

# View the pooled regression report with jaspTools::view(pooledAnalysis).
pooledAnalysis <- poolJaspAnalysis(jaspResults, reference = poolingReference)
# Compare the adjusted coefficients and 95% intervals in the console.
jasp <- poolJaspResults(jaspResults, reference = poolingReference)
full <- with(imp, lm(chl ~ bmi + age))
reduced <- with(imp, lm(chl ~ bmi))
reference <- summary(pool(full), conf.int = TRUE)
cat("\nJASP\n")
print(subset(jasp$modelContainer_coeffTable$coefficients, modelId == "model1",
             select = c(name, unstandCoeff, SE, t, df, p, lower, upper)))
cat("\nmice\n")
print(reference[c("term", "estimate", "std.error", "statistic", "df", "p.value", "conf.low", "conf.high")])

# Compare the overall three-df test, then the two-df test for adding age.
cat("\nJASP\n")
print(subset(jasp$modelContainer_anovaTable$overall, modelId == "model1"))
cat("\nmice\n")
print(D1(full))
cat("\nJASP\n")
print(subset(jasp$modelContainer_summaryTable$blockChange, modelId == "model1"))
cat("\nmice\n")
print(D1(full, reduced))
