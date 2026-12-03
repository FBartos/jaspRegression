# Run from the module root with the documented example dependencies available.
source("inst/examples/poolJaspResults.R")

same <- function(value, expected) {
  stopifnot(isTRUE(all.equal(unname(value), unname(expected), tolerance = 1e-10)))
}
expectFailure <- function(expr, reason) {
  failure <- tryCatch(force(expr), jaspPoolingUndefined = identity)
  stopifnot(inherits(failure, "jaspPoolingUndefined"), grepl(reason, conditionMessage(failure), fixed = TRUE))
}

# Report standard errors and Monte Carlo errors even if their squares are outside the double range.
sampleMean <- function(q) .jaspPoolingRules$sampleMean$pool(
  lapply(q, function(x) list(estimate = x, stdError = 0)), 19, NULL, "")
q <- c(-2, 1, 4)
for (units in c(1e-200, 1, 1e200)) {
  result <- sampleMean(q * units)
  same(result$estimate / units, mean(q))
  same(result$se / units, sd(q) * sqrt(1 + 1 / length(q)))
  same(result$diagnostics$mcse / units, sd(q) / sqrt(length(q)))
  same(result$diagnostics$mcseRatio, 1 / sqrt(length(q) + 1))
  if (units != 1L)
    stopifnot(is.na(result$diagnostics$between), is.na(result$diagnostics$total))
}
constant <- sampleMean(rep(7, 3))
stopifnot(constant$se == 0, constant$diagnostics$mcse == 0, constant$diagnostics$between == 0)
expectFailure(sampleMean(c(-1.6e308, 1.6e308)), "standard error is outside the numerical range")
large <- c(-1.6, rep(1.6, 9L))
same(sampleMean(large * 1e308)$se / 1e308, sampleMean(large)$se)
unbalanced <- .poolJaspScalar(c(-1e100, 1e100), c(1e300, 1e300), 19, NULL)
same(unbalanced$se / 1e300, 1)
same(unbalanced$diagnostics$between / 1e200, 2)
same(unbalanced$diagnostics$mcse / 1e100, 1)
same(unbalanced$diagnostics$mcseRatio / 1e-200, 1)
stopifnot(is.na(unbalanced$diagnostics$within), is.na(unbalanced$diagnostics$total))

# mitml's likelihood-based D2 can return a negative F statistic.
x <- c(-1, -1, 1, 1)
e <- c(-1, 1, -1, 1)
data <- lapply(c(0, 3), function(slope) data.frame(y = e + slope * x, x = x))
full <- lapply(data, function(d) lm(y ~ x, d))
reduced <- lapply(data, function(d) lm(y ~ 1, d))
likelihoods <- Map(function(f, r) list(full = as.numeric(logLik(f)), reduced = as.numeric(logLik(r)), testDf = 1),
                   full, reduced)
d2 <- function(rows) .jaspPoolingRules$likelihoodD2$pool(rows, NULL, NULL, "")
reference <- mitml::testModels(full, reduced, method = "D2", use = "likelihood")$test[1L, 1:4]
stopifnot(reference[1L] < 0, reference[4L] == 1)
same(unlist(d2(likelihoods)[c("F", "df1", "df2", "p")]), reference)
limit <- d2(rep(likelihoods[2L], 2))
stopifnot(is.infinite(limit$df2), limit$diagnostics$d2Riv == 0)
same(limit$p, pchisq(limit$F * limit$df1, limit$df1, lower.tail = FALSE))
expectFailure(d2(list(likelihoods[[1L]], list(full = NA_real_, reduced = 0, testDf = 1))), "requires finite")
expectFailure(d2(list(likelihoods[[1L]], list(full = -2, reduced = 0, testDf = 1))), "lower log-likelihood")
expectFailure(d2(list(likelihoods[[1L]], list(full = 1e308, reduced = 0, testDf = 1))), "likelihood-ratio statistic")
expectFailure(d2(list(likelihoods[[1L]], list(full = 1e-200, reduced = 0, testDf = 1))), "valid denominator df")

# A dual-method row preserves its likelihood comparison and defers Wald-only failures.
readComparison <- function(i, terms, estimates, covariance) {
  .jaspPoolingRules$modelComparison$readInputs(
    c(list(termIds = terms, estimates = estimates, covariance = covariance, completeDf = 19), likelihoods[[i]]),
    "comparison")
}
records <- lapply(seq_along(likelihoods), function(i) list(
  readComparison(i, "[]", "[]", "[]"),
  readComparison(i, '["x"]', "[3]", NULL),
  readComparison(i, '["x"]', "[4]", "[[malformed]]"),
  readComparison(i, '["x"]', "[5]", "[[0.5]]")
))
poolComparisons <- function(rule) {
  outputs <- lapply(records, function(rows) {
    list(rows = rows, rule = rule, keys = as.character(seq_along(rows)),
         columns = c(F = "F", df1 = "df1", df2 = "df2", p = "p"), carry = list())
  })
  .poolJaspTable(list(comparison = outputs), 0.95)$comparison
}
wald <- poolComparisons("jointZero")
stopifnot(all(is.na(wald$F[1:3])), is.finite(wald$F[4L]))
reasons <- attr(wald, "poolingFailure")
stopifnot(grepl("subset of coefficients", reasons[1L], fixed = TRUE),
          all(grepl("valid covariance", reasons[2:3], fixed = TRUE)), is.na(reasons[4L]))
lr <- poolComparisons("likelihoodD2")
stopifnot(is.null(attr(lr, "poolingFailure")))
same(lr$F, rep(reference[1L], nrow(lr)))
brokenTerms <- tryCatch(readComparison(1L, '["x"]', "[]", NULL), jaspImputationFailure = identity)
stopifnot(inherits(brokenTerms, "jaspImputationFailure"))

# D1 results survive different units across tested coefficients.
q <- rbind(c(1, 2, 3, 4), c(-1, 2, 1, 3))
u <- matrix(c(1, 0.2, 0.2, 2), 2)
joint <- function(units) lapply(seq_len(ncol(q)), function(i) {
  list(termIds = c("x", "z"), estimates = q[, i] * units, covariance = u * outer(units, units))
})
jointRows <- joint(c(1, 1))
reference <- mitml:::.D1(q, array(rep(u, ncol(q)), c(2, 2, ncol(q))), 50)
d1 <- .jaspPoolingRules$jointZero$pool(joint(c(1e-145, 1e145)), 50, NULL, "")
same(d1$F, drop(reference$F))
same(d1$df2, reference$v)
jointRows[[1L]]$covariance <- matrix(1, 2, 2)
expectFailure(.jaspPoolingRules$jointZero$pool(jointRows, 50, NULL, ""), "singular")

# The two covariance components can offset after an intermediate overflow.
beta <- sqrt(8e307) * c(-1, 1)
stopifnot(is.infinite(1.5 * cov(beta, -beta)))
rows <- lapply(beta, function(x) list(estimate = 1.6e308, rowBeta = x, columnBeta = -x))
same(.jaspPoolingRules$coefficientCovariance$pool(rows, NULL, NULL, "")$covariance / 1e307, -8)

design <- function(...) {
  jobs <- lapply(list(...), function(gram) {
    packed <- gram[lower.tri(gram, diag = TRUE)]
    list(block = list(jsonlite::toJSON(packed)), columns = c(eigenvalue = "eigenvalue"),
         keys = as.character(seq_len(ncol(gram))), carry = list())
  })
  .jaspPoolingRules$combinedDesign$poolBlock(jobs)
}
# Valid singular designs can have a nonsingular average, but a valid average cannot hide a bad input.
same(design(matrix(1, 2, 2), matrix(c(1, -1, -1, 1), 2, 2))$eigenvalue, c(1, 1))
malformed <- matrix(-0.75, 3, 3)
diag(malformed) <- 1
stopifnot(min(eigen((malformed + diag(3)) / 2, symmetric = TRUE)$values) > 0)
stopifnot(all(is.na(design(malformed, diag(3))$eigenvalue)),
          all(is.na(design(diag(c(0.9, 1, 1)), diag(3))$eigenvalue)))

# The correlation scale explains why a value is missing when that information is available.
correlationRun <- function(scales, estimates) {
  recipe <- list(id = "correlation", rule = "correlationPoint", missing = "cell",
                 keys = list("term"), carry = list(term = "term"), inputs = list(estimate = "r", scale = ".miScale"),
                 columns = list(r = "estimate", method = "method"),
                 display = list(labels = list("term"), cells = list(r = "r")))
  rows <- Map(function(term, r, scale) list(term = term, r = r, .miScale = scale), letters[1:5], estimates, scales)
  rows[[1L]]$.miPooling <- as.character(jsonlite::toJSON(list(version = 3L, outputs = list(recipe)), auto_unbox = TRUE))
  table <- list(name = "correlations", title = "Correlations", status = "complete", data = unname(rows),
                schema = list(fields = list(list(name = "term", type = "string"), list(name = "r", type = "number"))))
  list(status = "complete", results = list(name = "demo", correlations = table,
                                           .meta = list(list(name = "correlations", type = "table"))))
}
reference <- correlationRun(rep("signed", 5), rep(0.2, 5))
second <- correlationRun(c("redundant", "ambiguous", "unsupportedFit", "signed", "signed"), c(rep(NA_real_, 4), 0.6))
report <- poolJaspAnalysis(list(reference, second), reference)$results$correlations
text <- vapply(report$data[1:4], function(row) {
  stopifnot(identical(row$r, "NA"), length(row$.footnotes$r) == 1L)
  report$footnotes[[row$.footnotes$r[[1L]] + 1L]]$text
}, "")
stopifnot(grepl("rank unchanged", text[1L], fixed = TRUE),
          grepl("no common signed contrast", text[2L], fixed = TRUE),
          grepl("requires an unweighted model", text[3L], fixed = TRUE),
          identical(text[4L], "This value is undefined in at least one retained imputation."))
same(report$data[[5L]]$r, tanh(mean(atanh(c(0.2, 0.6)))))

cat("Pooling rule checks passed for extreme scales, D1 and D2 failures, design cross-products, and missing correlations.\n")
