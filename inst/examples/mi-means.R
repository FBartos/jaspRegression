# Annotate a descriptive-statistics table and pool it across imputations.
source("inst/examples/mi-setup.R", local = TRUE)
source("inst/examples/poolJaspResults.R", local = TRUE)
source("R/jaspBasePoolingMock.R", local = TRUE)

imp <- mice(nhanes2, m = 5, maxit = 5, seed = 127, printFlag = FALSE)
measures <- c("bmi", "chl")
recipe <- list(
  id = "pooledMeans", rule = "rubinScalar", keys = "measure", identity = "unit",
  inputs = list(estimate = "average", stdError = "samplingSE", completeDf = ".miCompleteDf"),
  carry = list(variable = "measure", unit = "unit"),
  columns = list(mean = "estimate", SE = "se", df = "df", lower = "lower", upper = "upper"),
  display = list(labels = list("measure", "unit"), cells = list(average = "mean", samplingSE = "SE"))
)

# A module normally receives its result container from JASP. Create one here
# so this example can generate the same table JSON from a standalone R session.
analyse <- function(dat) {
  rows <- data.frame(measure = measures, unit = c("kg/m^2", "mg/dL"), average = colMeans(dat),
                     samplingSE = vapply(dat, sd, 0) / sqrt(nrow(dat)))
  rows$.miCompleteDf <- nrow(dat) - 1L
  rows$.miPooling <- c(.jaspPoolingDescriptor(recipe), "")
  table <- jaspBase::createJaspTable("Sample means", data = rows)
  native <- jaspBase:::create_cpp_jaspResults("Descriptive statistics", NULL)
  result <- jaspBase:::jaspResultsR$new(native)
  result[["descriptives"]] <- table
  native$complete()
  native$getResults()
}

poolingReference <- jaspPoolingReference(analyse(na.omit(imp$data[measures])))
runs <- lapply(seq_len(imp$m), function(i) analyse(complete(imp, i)[measures]))

cat("\nJASP\n")
pooledAnalysis <- poolJaspAnalysis(runs, reference = poolingReference)
pooled <- poolJaspResults(runs, reference = poolingReference)$descriptives$pooledMeans
print(pooled)

cat("\nmice\n")
completed <- complete(imp, "all")
reference <- do.call(rbind, lapply(measures, function(variable) {
  q <- vapply(completed, function(dat) mean(dat[[variable]]), 0)
  u <- vapply(completed, function(dat) var(dat[[variable]]) / nrow(dat), 0)
  fit <- pool.scalar(q, u, n = nrow(completed[[1]]), k = 1L)
  margin <- qt(0.975, fit$df) * sqrt(fit$t)
  data.frame(variable, mean = fit$qbar, SE = sqrt(fit$t), df = fit$df,
             lower = fit$qbar - margin, upper = fit$qbar + margin)
}))
print(reference)
