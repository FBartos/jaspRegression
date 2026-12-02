# Does mean ozone concentration increase with temperature?
# Install this jaspRegression branch and jaspTools >= 0.21.0 before running.
library(jaspTools)
library(mice)
source(system.file("examples", "poolJaspResults.R", package = "jaspRegression", mustWork = TRUE), local = TRUE)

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
                     modelTerms = models, miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )[c("status", "results")]
}

# Compare the temperature model's coefficients and 95% intervals.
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
