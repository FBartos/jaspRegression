# Does age group explain cholesterol after adjusting for BMI?
# Install this jaspRegression branch and jaspTools >= 0.21.0 before running.
library(jaspTools)
library(mice)
source(system.file("examples", "poolJaspResults.R", package = "jaspRegression", mustWork = TRUE), local = TRUE)

# Age has three levels. BMI and cholesterol both have missing observations.
imp <- mice(nhanes2[c("age", "bmi", "chl")], m = 20, maxit = 10, seed = 42, printFlag = FALSE)
models <- list(
  list(name = "model0", title = "BMI", components = list("bmi")),
  list(name = "model1", title = "BMI and age", components = list("bmi", "age"))
)

# Store the ordinary JASP results with their additional pooling tables.
jaspResults <- vector("list", imp$m)
for (i in seq_len(imp$m)) {
  jaspResults[[i]] <- runAnalysisSyntax(
    jaspRegression::RegressionLinear(data = complete(imp, i), dependent = ~ chl, covariates = ~ bmi,
                     factors = ~ age, modelTerms = models, miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )[c("status", "results")]
}

# Compare the adjusted coefficients and 95% intervals.
jasp <- poolJaspResults(jaspResults)
full <- with(imp, lm(chl ~ bmi + age))
reduced <- with(imp, lm(chl ~ bmi))
reference <- summary(pool(full), conf.int = TRUE)
cat("\nJASP\n")
print(subset(jasp$coefficients, modelId == "model1",
             select = c(name, unstandCoeff, SE, t, df, p, lower, upper)))
cat("\nmice\n")
print(reference[c("term", "estimate", "std.error", "statistic", "df", "p.value", "conf.low", "conf.high")])

# Compare the overall three-df test, then the two-df test for adding age.
cat("\nJASP\n")
print(subset(jasp$overall, modelId == "model1"))
cat("\nmice\n")
print(D1(full))
cat("\nJASP\n")
print(jasp$blockChange)
cat("\nmice\n")
print(D1(full, reduced))
