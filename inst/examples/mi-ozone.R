# Does mean ozone concentration increase with temperature?
source("inst/examples/mi-setup.R", local = TRUE)
source("inst/examples/poolJaspResults.R", local = TRUE)

# Use wind as an additional predictor when imputing the missing ozone readings.
imp <- mice(airquality[c("Ozone", "Temp", "Wind")], m = 10, seed = 804, printFlag = FALSE)
models <- list(
  list(name = "model0", title = "Intercept only", components = list()),
  list(name = "model1", title = "Temperature", components = list("Temp"))
)

# The JASP syntax wrapper runs the QML form and regression on each completed dataset.
analyse <- function(dat) {
  result <- runAnalysisSyntax(
    jaspRegression::RegressionLinear(data = dat, dependent = ~ Ozone, covariates = ~ Temp,
                     modelTerms = models, coefficientCi = TRUE, fChange = TRUE, rSquaredChange = TRUE, miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )
  list(name = "RegressionLinear", status = result$status, results = result$results)
}

# The runner supplies the intended layout once, before analysing the imputations.
referenceData <- na.omit(imp$data[c("Ozone", "Temp")])
poolingReference <- jaspPoolingReference(analyse(referenceData))
jaspResults <- lapply(seq_len(imp$m), function(i) analyse(complete(imp, i)))

# View the pooled regression report with jaspTools::view(pooledAnalysis).
pooledAnalysis <- poolJaspAnalysis(jaspResults, reference = poolingReference)
# Compare the temperature model's coefficients and 95% intervals in the console.
jasp <- poolJaspResults(jaspResults, reference = poolingReference)
fits <- with(imp, lm(Ozone ~ Temp))
reference <- summary(pool(fits), conf.int = TRUE)
cat("\nJASP\n")
print(subset(jasp$modelContainer_coeffTable$coefficients, modelId == "model1",
             select = c(name, unstandCoeff, SE, t, df, p, lower, upper)))
cat("\nmice\n")
print(reference[c("term", "estimate", "std.error", "statistic", "df", "p.value", "conf.low", "conf.high")])

# Compare the model fit and the temperature slope after standardizing each dataset.
miceR2 <- mice::pool.r.squared(fits)[1L, "est"]
modelSummary <- jasp$modelContainer_summaryTable
cat("\nModel fit\n")
print(rbind(JASP = c(R = modelSummary$modelFit$R[2], R2 = modelSummary$modelFit$R2[2],
                     adjustedR2 = modelSummary$adjustedFit$adjR2[2], RMSE = modelSummary$RMSE$RMSE[2]),
            reference = c(R = sqrt(miceR2), R2 = miceR2,
                          adjustedR2 = mice::pool.r.squared(fits, adjusted = TRUE)[1, "est"],
                          RMSE = sqrt(mean(vapply(fits$analyses, sigma, 0)^2)))))

standardizedFits <- with(imp, lm(scale(Ozone) ~ scale(Temp)))
standardizedReference <- summary(mice::pool(standardizedFits))
cat("\nStandardized temperature slope\n")
print(c(JASP = subset(jasp$modelContainer_coeffTable$standCoeff, modelId == "model1" & termId == "Temp")$standCoeff,
        mice = subset(standardizedReference, term == "scale(Temp)")$estimate))

# Adding one slope tests the same hypothesis as its two-sided t test.
cat("\nJASP\n")
print(modelSummary$blockChange)
cat("\nmice\n")
print(with(subset(reference, term == "Temp"),
           data.frame(F = statistic^2, df1 = 1, df2 = df, p = p.value)))
