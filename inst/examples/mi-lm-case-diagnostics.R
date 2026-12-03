# Worked summaries of the analysis-model diagnostics from completed mice fits.
# These choices illustrate possible JASP tables; they are not mice::pool() rules.
library(mice)
imp <- mice(nhanes2[c("age", "bmi", "chl")], m = 20, maxit = 10, seed = 42, printFlag = FALSE)
fits <- with(imp, lm(chl ~ bmi + age))$analyses

# This example keeps all original cases and the same factor coding in every fit.
ids <- rownames(model.frame(fits[[1L]]))
terms <- names(coef(fits[[1L]]))
stopifnot(all(vapply(fits, function(fit) identical(rownames(model.frame(fit)), ids) &&
                       identical(names(coef(fit)), terms), FALSE)))
n <- length(ids)
res <- vapply(fits, residuals, numeric(n))
cook <- vapply(fits, cooks.distance, numeric(n))
summaryRow <- function(x) c(min = min(x), max = max(x), mean = mean(x), SD = sd(x))
fitSummaries <- apply(res, 2L, summaryRow)
pooledSummary <- rowMeans(fitSummaries)
pooledSummary["SD"] <- sqrt(mean(fitSummaries["SD", ]^2))
print(rbind(pooled_fit_summaries = pooledSummary,
            summary_of_case_means = summaryRow(rowMeans(res))), digits = 4)

# Report magnitude and frequency separately. The cutoff is illustrative.
cases <- data.frame(case = ids, meanCook = rowMeans(cook),
                    flagged = rowSums(cook > 4 / n), imputations = ncol(cook))
print(head(cases[order(-cases$flagged, -cases$meanCook), ], 5L), row.names = FALSE)

# Same columns as the native collinearity table, for a defined combined design:
# normalize each X column to unit length (as JASP does), then average its Gram matrix.
scaled <- lapply(fits, function(fit) {
  x <- model.matrix(fit)
  sweep(x, 2L, sqrt(colSums(x^2)), "/")
})
gram <- Reduce(`+`, lapply(scaled, crossprod)) / length(fits)
eig <- eigen(gram, symmetric = TRUE)
stopifnot(all(eig$values > 0))
contributions <- sweep(eig$vectors^2, 2L, eig$values, "/")
proportions <- contributions / rowSums(contributions)
varianceProportions <- t(proportions)
colnames(varianceProportions) <- terms
print(data.frame(dimension = seq_along(terms), eigenvalue = eig$values,
                 conditionIndex = sqrt(eig$values[1L] / eig$values), varianceProportions,
                 check.names = FALSE), digits = 4, row.names = FALSE)
# This is the decomposition of the stacked normalized designs with equal weight.
stacked <- do.call(rbind, scaled) / sqrt(length(fits))
stopifnot(isTRUE(all.equal(eig$values, svd(stacked, nu = 0, nv = 0)$d^2)),
          isTRUE(all.equal(unname(rowSums(proportions)), rep(1, length(terms)))))
