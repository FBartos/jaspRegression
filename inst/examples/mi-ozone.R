# Does mean ozone concentration increase with temperature?
source("inst/examples/mi-setup.R", local = TRUE)
source("inst/examples/poolJaspResults.R", local = TRUE)
source("inst/examples/renderPooledJasp.R", local = TRUE)

# Use wind as an additional predictor when imputing the missing ozone readings.
imp <- mice(airquality[c("Ozone", "Temp", "Wind")], m = 10, seed = 804, printFlag = FALSE)
models <- list(
  list(name = "model0", title = "Intercept only", components = list()),
  list(name = "model1", title = "Temperature", components = list("Temp"))
)

# The JASP syntax wrapper runs the QML form and regression on each completed dataset.
jaspResults <- vector("list", imp$m)
for (i in seq_len(imp$m)) {
  jaspResults[[i]] <- runAnalysisSyntax(
    jaspRegression::RegressionLinear(data = complete(imp, i), dependent = ~ Ozone, covariates = ~ Temp,
                     modelTerms = models, coefficientCi = TRUE, fChange = TRUE, miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )[c("status", "results")]
}

# View the pooled regression report with jaspTools::view(pooledAnalysis).
pooledAnalysis <- poolJaspAnalysis(jaspResults)
# Compare the temperature model's coefficients and 95% intervals in the console.
jasp <- poolJaspResults(jaspResults)
fits <- with(imp, lm(Ozone ~ Temp))
reference <- summary(pool(fits), conf.int = TRUE)
cat("\nJASP\n")
print(subset(jasp$coefficients, modelId == "model1",
             select = c(name, unstandCoeff, SE, t, df, p, lower, upper)))
cat("\nmice\n")
print(reference[c("term", "estimate", "std.error", "statistic", "df", "p.value", "conf.low", "conf.high")])

# Adding one slope tests the same hypothesis as its two-sided t test.
cat("\nJASP\n")
print(jasp$blockChange)
cat("\nmice\n")
print(with(subset(reference, term == "Temp"),
           data.frame(F = statistic^2, df1 = 1, df2 = df, p = p.value)))
