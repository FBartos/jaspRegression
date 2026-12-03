# Scalar EMM contrasts on a fixed grid, using the same row layout as a GLM
# contrasts table. Run from the demo checkout in its restored R environment.
source("inst/examples/poolJaspResults.R", local = TRUE)
source("R/jaspBasePoolingMock.R", local = TRUE)
imp <- mice::mice(mice::nhanes2[c("age", "bmi", "chl")], m = 10, seed = 42, printFlag = FALSE)
# In a module these come from the results container and the shared options form.
tableId <- "contrasts"
contrastOptions <- list(marginalMeansPAdjustment = "holm")

contrastRows <- function(dat) {
  fit <- lm(chl ~ bmi * age, data = dat)
  grid <- emmeans::emmeans(fit, ~ age, at = list(bmi = 25))
  comparisons <- emmeans::contrast(grid, "trt.vs.ctrl", ref = 1)
  as.data.frame(summary(comparisons, infer = c(TRUE, TRUE), adjust = "none"))
}

analyse <- function(dat, options = contrastOptions) {
  native <- jaspBase:::create_cpp_jaspResults("Age contrasts at BMI 25", NULL)
  results <- jaspBase:::jaspResultsR$new(native)
  results <- miCapture(results, enabled = TRUE)
  table <- createJaspTable("Age contrasts at BMI 25", parent = results)
  table$addColumnInfo(name = "contrast", type = "string", mi = mi("id"))
  table$addColumnInfo(name = "estimate", type = "number", mi = mi("coef"))
  table$addColumnInfo(name = "SE",       type = "number", mi = mi("se"))
  table$addColumnInfo(name = "df",       type = "number", mi = mi("df"))
  table$addColumnInfo(name = "t.ratio",  type = "number", mi = mi("t"))
  table$addColumnInfo(name = "p.value",  type = "pvalue", mi = mi("p"))
  table$addColumnInfo(name = "lower.CL", type = "number", mi = mi("lower", level = 0.95))
  table$addColumnInfo(name = "upper.CL", type = "number", mi = mi("upper"))
  table$mi(family = tableId, adjust = options$marginalMeansPAdjustment)
  table$setData(contrastRows(dat))
  results[[tableId]] <- table
  native$complete()
  native$getResults()
}

referenceData <- na.omit(imp$data)
stopifnot(identical(levels(droplevels(referenceData$age)), levels(imp$data$age)))
reference <- jaspPoolingReference(analyse(referenceData))
validateJaspPoolingDeclarations(reference)
datasets <- mice::complete(imp, "all")
runs <- lapply(datasets, analyse)
pooled <- poolJaspResults(runs, reference)[[tableId]][[tableId]]
pooledAnalysis <- poolJaspAnalysis(runs, reference)
print(pooled, row.names = FALSE)

# Independent reference: combine the unadjusted contrast estimates and SEs,
# then adjust the two pooled p-values as one family. Intervals are pointwise.
observed <- do.call(rbind, lapply(datasets, contrastRows))
referenceTable <- transform(observed, term = contrast, std.error = SE, df.residual = df)
check <- mice::pool.table(referenceTable[c("term", "estimate", "std.error", "df.residual")],
                          dfcom = observed$df[1], conf.int = TRUE)
check <- check[match(pooled$contrast, check$term), ]
stopifnot(isTRUE(all.equal(pooled$estimate, check$estimate)),
          isTRUE(all.equal(pooled$SE, check$std.error)),
          isTRUE(all.equal(pooled$p.value, p.adjust(check$p.value, contrastOptions$marginalMeansPAdjustment))),
          isTRUE(all.equal(pooled$lower.CL, check$conf.low)),
          isTRUE(all.equal(pooled$upper.CL, check$conf.high)))
