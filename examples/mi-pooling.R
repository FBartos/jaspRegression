# Pool a linear regression over multiply imputed data sets, and compare the result with mice.
library(mice)
library(jaspBase)

imp       <- mice(nhanes2[c("age", "bmi", "chl")], m = 20, maxit = 10, seed = 42, printFlag = FALSE)
completed <- complete(imp, "all")

# One ordinary analysis per completed data set, always with the same options
analyse <- function(data) {
  jaspRegression::RegressionLinear(
    data       = data,
    dependent  = ~ chl,
    covariates = ~ bmi,
    factors    = ~ age,
    modelTerms = list(
      list(name = "model0", title = "BMI",         components = list("bmi")),
      list(name = "model1", title = "BMI and age", components = list("bmi", "age"))
    ),
    rSquaredChange = TRUE,
    fChange        = TRUE,
    coefficientCi  = TRUE,
    miPooling      = TRUE
  )
}
runs <- lapply(completed, analyse)

# The pooled JASP report: jaspTools::view(report)
report <- poolJaspAnalysis(runs, reference = runs[[1]], diagnostics = TRUE)

# The pooled numbers, one data frame per table
pooled <- poolJaspResults(runs, reference = runs[[1]])

reduced <- with(imp, lm(chl ~ bmi))
full    <- with(imp, lm(chl ~ bmi + age))

print(pooled$modelContainer_coeffTable) # both models
print(summary(pool(reduced), conf.int = TRUE))
print(summary(pool(full), conf.int = TRUE))

print(pooled$modelContainer_summaryTable)
print(D1(full, reduced))
print(pool.r.squared(full))

# The likelihood-ratio version of the model comparison
print(poolJaspResults(runs, reference = runs[[1]], modelComparison = "likelihood")$modelContainer_summaryTable)
print(D2(full, reduced, use = "likelihood"))
