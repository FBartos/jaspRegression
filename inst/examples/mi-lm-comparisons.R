# Run in the project's R environment. Uses mice and ordinary lm fits only.
library(mice)
imp <- mice(nhanes2[c("age", "bmi", "chl")], m = 20, maxit = 10, seed = 42, printFlag = FALSE)
null <- with(imp, lm(chl ~ 1))
bmi <- with(imp, lm(chl ~ bmi))
full <- with(imp, lm(chl ~ bmi + age))

# For classical, unweighted, nested Gaussian lm fits on the same observations,
# the two complete-data D2 inputs can be recovered from the ordinary F row.
compare <- function(reduced, label) {
  rows <- do.call(rbind, Map(function(small, large) {
    test <- anova(small, large)[2L, ]
    data.frame(F = test$F, q = test$Df, df2 = df.residual(large), n = nobs(large))
  }, reduced$analyses, full$analyses))
  q <- unique(rows$q)
  stopifnot(length(q) == 1L)
  wald <- q * rows$F
  lr <- rows$n * log1p(wald / rows$df2)
  directLR <- mapply(function(small, large) 2 * as.numeric(logLik(large) - logLik(small)),
                     reduced$analyses, full$analyses)
  stopifnot(isTRUE(all.equal(lr, unname(directLR), tolerance = 1e-10)))

  # Use the same D2 kernel as mice to check the table-derived operands.
  methods <- list(D1 = D1(full, reduced), D2_Wald = D2(full, reduced, use = "wald"),
                  D2_LR = D2(full, reduced, use = "likelihood"), D3 = D3(full, reduced))
  for (method in c("D2_Wald", "D2_LR")) {
    d <- if (method == "D2_Wald") wald else lr
    test <- getFromNamespace(".D2", "mitml")(d, q)
    fromTable <- c(test$F, q, test$v, pf(test$F, q, test$v, lower.tail = FALSE), test$r)
    stopifnot(isTRUE(all.equal(fromTable, as.numeric(methods[[method]]$result), tolerance = 1e-10)))
  }
  do.call(rbind, lapply(names(methods), function(method) {
    x <- as.numeric(methods[[method]]$result)
    data.frame(table = label, method = method, F = x[1], df1 = x[2], df2 = x[3], p = x[4])
  }))
}

# The first comparison tests all three slopes. The second tests the two age
# contrasts after BMI. Each set of four methods answers the same null hypothesis.
print(rbind(compare(null, "ANOVA: full vs intercept"),
            compare(bmi, "F Change: add age after BMI")), row.names = FALSE, digits = 5)

# Example of a companion diagnostics table keyed to the ordinary coefficient rows.
diagnostics <- pool(full)$pooled
print(diagnostics[c("term", "m", "dfcom", "df", "ubar", "b", "riv", "lambda", "fmi")],
      row.names = FALSE, digits = 4)
