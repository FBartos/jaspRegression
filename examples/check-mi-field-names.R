# Run from the module root with the current jaspRegression installed and jaspTools set up.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
jaspTools::setPkgOption("reinstall.modules", FALSE)
source("inst/examples/poolJaspResults.R")

same <- function(value, expected) {
  stopifnot(isTRUE(all.equal(unname(value), unname(expected), tolerance = 1e-10)))
}

terms <- c("model", "name", "dimension", "eigenvalue", "condIndex", "modelId",
           "modelId.1", "column.2", ".miPooling", ".miModels", ".miModelId", ".miGram", ".miTermId", ".miBeta")
transport <- c(".miPooling", ".miModels", ".miModelId", ".miGram", ".miTermId", ".miBeta")
stopifnot(identical(jaspRegression:::.miDynamicFieldNames(".mileage", character()), ".mileage"))
first <- c("model", "name", "modelId", ".miModelId")
blocks <- list(first, unique(c(first, terms)))
modelTerms <- list(
  list(name = "model0", title = "Reduced", components = as.list(first)),
  list(name = "model1", title = "Full", components = as.list(blocks[[2L]]))
)
set.seed(8123L)
x <- matrix(rnorm(80L * length(terms)), 80L, dimnames = list(NULL, terms))
data <- as.data.frame(x)
data$y <- drop(x %*% seq_along(terms) / length(terms)) + rnorm(nrow(x))
completed <- lapply(0:2, function(i) {
  out <- data
  out$y <- out$y + i * cos(seq_len(nrow(out))) / 3
  out$modelId <- out$modelId + i * sin(seq_len(nrow(out))) / 10
  out
})
fits <- lapply(blocks, function(terms) lapply(completed, function(data) lm(reformulate(terms, "y"), data)))
run <- function(data, capture = TRUE, covariance = TRUE, design = TRUE) {
  result <- jaspTools::runAnalysisSyntax(jaspRegression::RegressionLinear(
    data = data, dependent = ~ y, covariates = reformulate(terms), modelTerms = modelTerms,
    modelFit = FALSE, rSquaredChange = FALSE, fChange = FALSE, coefficientEstimate = FALSE,
    covarianceMatrix = covariance, collinearityDiagnostic = design, miPooling = capture), view = FALSE, quiet = TRUE)
  if (!identical(result$status, "complete")) stop(result$status, " ", result$results$errorMessage)
  result
}
tables <- function(result) result$results$modelContainer$collection
covId <- "modelContainer_coeffCovMatrixTable"
designId <- "modelContainer_collinearityTable"
columnNames <- function(table, titles) {
  fields <- table$schema$fields
  stopifnot(!anyDuplicated(vapply(fields, `[[`, "", "name")))
  headings <- vapply(fields, function(field) if (is.null(field$title)) "" else field$title, "")
  stopifnot(all(titles %in% headings), !anyDuplicated(headings[headings %in% titles]))
  setNames(vapply(fields[match(titles, headings)], `[[`, "", "name"), titles)
}
nativeRows <- function(table, cols) {
  vapply(table$data, function(row) {
    vapply(cols, function(col) if (is.numeric(row[[col]])) row[[col]] else NA_real_, 0)
  }, numeric(length(cols)))
}
assertTable <- function(table, cols, expected) {
  matched <- nativeRows(table, cols)
  difference <- all.equal(unname(matched), unname(t(expected)), tolerance = 1e-10)
  if (!isTRUE(difference)) stop(table$name, ": ", paste(difference, collapse = " / "))
}

ordinary <- tables(run(completed[[1L]], capture = FALSE))
runs <- lapply(completed, run)
reference <- jaspPoolingReference(runs[[1L]])
stopifnot(validateJaspPoolingDeclarations(reference))
values <- poolJaspResults(runs, reference)
stopifnot(is.null(attr(values, "tableErrors")))
reported <- tables(poolJaspAnalysis(runs, reference))
stopifnot(is.null(reported$modelContainer_coeffTable))

covFields <- columnNames(ordinary[[covId]], terms)
stopifnot(all(covFields[c("model", "name", transport)] != c("model", "name", transport)),
          identical(unname(covFields[c("modelId", "column.2")]), c("modelId", "column.2")))
covInLayout <- function(cov, block) {
  layout <- matrix(NA_real_, length(block), length(terms), dimnames = list(block, terms))
  layout[block, block] <- cov[block, block]
  order <- unique(c(first, terms))
  layout[outer(match(block, order), match(terms, order), `>`)] <- NA_real_
  layout
}
within <- Map(function(fits, block) covInLayout(vcov(fits[[1L]]), block), fits, blocks)
total <- Map(function(fits, block) {
  u <- Reduce(`+`, lapply(fits, vcov)) / length(fits)
  q <- do.call(rbind, lapply(fits, coef))
  covInLayout(u + (1 + 1 / nrow(q)) * cov(q), block)
}, fits, blocks)
assertTable(ordinary[[covId]], covFields, do.call(rbind, within))
assertTable(reported[[covId]], covFields, do.call(rbind, total))
stopifnot(identical(vapply(reported[[covId]]$data, `[[`, "", "name"), unlist(blocks)))

designFields <- columnNames(ordinary[[designId]], c("(Intercept)", terms))
stopifnot(all(designFields[c("model", "dimension", "eigenvalue", "condIndex", transport)] !=
                c("model", "dimension", "eigenvalue", "condIndex", transport)),
          identical(unname(designFields[c("modelId", "modelId.1", "name", "column.2")]),
                    c("modelId", "modelId.1", "name", "column.2")))
gram <- function(fit) {
  x <- model.matrix(fit)
  crossprod(sweep(x, 2L, sqrt(colSums(x^2)), "/"))
}
designInLayout <- function(gram) {
  eig <- eigen(gram, symmetric = TRUE)
  p <- sweep(eig$vectors^2, 2L, eig$values, "/")
  layout <- matrix(NA_real_, nrow(gram), length(designFields), dimnames = list(NULL, names(designFields)))
  layout[, rownames(gram)] <- t(p / rowSums(p))
  cbind(dimension = seq_len(nrow(gram)), eigenvalue = eig$values,
        condIndex = sqrt(eig$values[1L] / eig$values), layout)
}
singleDesign <- lapply(fits, function(fits) designInLayout(gram(fits[[1L]])))
averageDesign <- lapply(fits, function(fits) designInLayout(Reduce(`+`, lapply(fits, gram)) / length(fits)))
assertTable(ordinary[[designId]], c("dimension", "eigenvalue", "condIndex", designFields), do.call(rbind, singleDesign))
assertTable(reported[[designId]], c("dimension", "eigenvalue", "condIndex", designFields), do.call(rbind, averageDesign))
spec <- jsonlite::parse_json(tables(runs[[1L]])[[designId]]$data[[1L]]$.miPooling)
alias <- vapply(spec$outputs, function(output) output$display$cells$modelId, "")
stopifnot(length(unique(alias)) == 1L, !alias[1L] %in% c("modelId", "modelId.1"))
for (i in seq_along(blocks)) {
  result <- values[[designId]][[paste0("collinearity:model", i - 1L)]]
  stopifnot(identical(result$modelId, rep(paste0("model", i - 1L), nrow(result))))
  same(result[[alias[i]]], averageDesign[[i]][, "modelId"])
}

# Each matrix must also work as the only requested model-level diagnostic.
for (tableId in c(covId, designId)) {
  isolated <- lapply(completed[1:2], run, covariance = tableId == covId, design = tableId == designId)
  report <- tables(poolJaspAnalysis(isolated, isolated[[1L]]))
  stopifnot(is.null(report[[tableId]]$error), length(report[[tableId]]$data) > 0L,
            is.null(report[[if (tableId == covId) designId else covId]]))
}

cat("Native and pooled covariance and collinearity checks passed for colliding predictor names.\n")
