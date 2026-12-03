# Fast wire/selection tests, independent of module builds, imputation and plots.
miReader <- new.env(parent = globalenv())
miScript <- testthat::test_path("..", "..", "inst", "examples", "poolJaspResults.R")
if (!file.exists(miScript)) miScript <- system.file("examples", "poolJaspResults.R", package = "jaspRegression")
sys.source(miScript, miReader)

miReaderTable <- function(id, score = 3, df = 10) {
  recipe <- list(id = "score", rule = "meanPoint", keys = list("case"), identity = list("df"),
                 carry = list(case = "case"), inputs = list(estimate = "score"), columns = list(score = "estimate"),
                 display = list(labels = list("case"), cells = list(score = "score")))
  marker <- jsonlite::toJSON(list(version = 3L, outputs = list(recipe)), auto_unbox = TRUE)
  list(name = id, status = "complete", schema = list(fields = list(
    list(name = "case", type = "integer"), list(name = "df", type = "integer"), list(name = "score", type = "number"))),
    data = list(list(case = 1L, df = df, score = score, .miPooling = as.character(marker))))
}

miReaderRun <- function(score = 3) {
  entries <- lapply(c("first", "second"), function(id) list(name = id, type = "table"))
  list(status = "complete", results = list(name = "demo", .meta = entries, first = miReaderTable("first", score),
                                           second = miReaderTable("second", score)))
}

test_that("only participating outputs can exclude an imputation", {
  ref <- miReaderRun()
  other <- miReaderRun(9)
  other$results$illustration <- list(name = "illustration", error = list(errorMessage = "No plot"))
  for (policy in c("error", "drop")) {
    pooled <- miReader$poolJaspResults(list(ref, other, ref), ref, on_failure = policy)
    expect_equal(pooled$first$score$score, 5)
  }
  other$results$first$error <- list(errorMessage = "Fit failed")
  dropped <- miReader$poolJaspResults(list(ref, other, ref), ref, on_failure = "drop")
  expect_identical(attr(dropped, "imputations")$retained, c(TRUE, FALSE, TRUE))
  expect_match(attr(dropped, "imputations")$reason[2], "Fit failed")
  fatal <- list(status = "fatalError", results = list(errorMessage = "Singular fit.<br><b>Stack trace</b><br>internal()"))
  dropped <- miReader$poolJaspResults(list(ref, fatal, ref), ref, on_failure = "drop")
  expect_identical(attr(dropped, "imputations")$reason[2],
                   "The JASP analysis did not complete successfully. Reason: Singular fit.")
})

test_that("the stored analysis identity and the value of numeric keys survive JSON transport", {
  ref <- miReaderRun()
  other <- miReaderRun(9)
  other$results$first$data[[1L]]$case <- 1.0
  expect_equal(miReader$poolJaspResults(list(ref, other), ref)$first$score$score, 6)
  other$results$name <- "different"
  expect_error(miReader$poolJaspResults(list(ref, other), ref), "different analyses")
})

test_that("a table with a declaration error and no registry cannot exclude healthy results", {
  ref <- miReaderRun(3)
  ref$results$first$data[[1L]]$.miModels <- '{"model1":["(Intercept)","x"]}'
  bad <- miReaderRun(9)
  bad$results$first$data[[1L]]$.miPooling <- '{"version":3,"error":"Register the model before creating its table."}'
  for (reference in list(ref, bad)) {
    for (policy in c("error", "drop")) {
      out <- miReader$poolJaspResults(list(ref, bad, ref), reference, on_failure = policy)
      expect_named(attr(out, "tableErrors"), "first")
      expect_equal(out$second$score$score, 5)
      if (policy == "drop") expect_true(all(attr(out, "imputations")$retained))
    }
  }
  bad$results$first$data[[1L]]$.miModels <- '{"model1":["(Intercept)"]}'
  expect_error(miReader$poolJaspResults(list(ref, bad), ref), "ordered coefficient names")
})

test_that("every available registry agrees when the intended registry is unavailable", {
  unknown <- miReaderRun(9)
  unknown$results$first$data[[1L]]$.miPooling <- '{"version":3,"error":"Missing registry"}'
  withModel <- function(term) {
    run <- miReaderRun()
    run$results$first$data[[1L]]$.miModels <- as.character(jsonlite::toJSON(list(model = c("(Intercept)", term))))
    run
  }
  known <- list(withModel("wt"), withModel("hp"))
  for (position in 0:2) {
    runs <- append(known, list(unknown), after = position)
    for (policy in c("error", "drop"))
      expect_error(miReader$poolJaspResults(runs, unknown, on_failure = policy), "different known model signatures")
  }
})

test_that("a malformed schema stays on its table and preserves readable model signatures", {
  ref <- miReaderRun(3)
  ref$results$first$data[[1L]]$.miModels <- '{"m":["(Intercept)","x"]}'
  broken <- miReaderRun(9)
  broken$results$first$data[[1L]]$.miModels <- ref$results$first$data[[1L]]$.miModels
  broken$results$first$schema$fields[[1L]]$name <- NULL
  for (reference in list(ref, broken)) {
    for (policy in c("error", "drop")) {
      inputs <- list(broken, ref)
      out <- miReader$poolJaspResults(inputs, reference, on_failure = policy)
      expect_named(attr(out, "tableErrors"), "first")
      expect_match(unname(attr(out, "tableErrors")), "schema field needs a name")
      expect_equal(out$second$score$score, 6)
      report <- miReader$poolJaspAnalysis(inputs, reference, on_failure = policy)
      expect_match(report$results$first$error$errorMessage, "schema field needs a name")
      expect_length(report$results$first$schema$fields, 0)
      expect_equal(report$results$second$data[[1L]]$score, 6)
    }
  }
  broken$results$first$data[[1L]]$.miModels <- '{"m":["(Intercept)","z"]}'
  expect_error(miReader$poolJaspResults(list(ref, broken), ref), "ordered coefficient names")
  # The registry lives in the data, even when a saved schema is absent or damaged.
  for (schema in list(NULL, "broken", list(fields = "broken"))) {
    broken$results$first$schema <- schema
    compatible <- broken
    compatible$results$first$data[[1L]]$.miModels <- ref$results$first$data[[1L]]$.miModels
    out <- miReader$poolJaspResults(list(ref, compatible), compatible)
    expect_named(attr(out, "tableErrors"), "first")
    expect_equal(out$second$score$score, 6)
    for (pool in list(miReader$poolJaspResults, miReader$poolJaspAnalysis)) {
      expect_error(pool(list(ref, broken, ref), ref), "ordered coefficient names")
      out <- pool(list(ref, broken, ref), ref, on_failure = "drop")
      expect_identical(attr(out, "imputations")$retained, c(TRUE, FALSE, TRUE))
      expect_error(pool(list(ref, ref), broken), "ordered coefficient names")
    }
  }
})

test_that("excluding a failed run restores tables with healthy retained declarations", {
  ref <- miReaderRun()
  broken <- miReaderRun(9)
  broken$results$first$data[[1L]]$.miPooling <- "invalid declaration"
  broken$results$second$data[[1L]]$score <- NULL
  for (order in list(c(1L, 2L, 3L), c(3L, 2L, 1L))) {
    runs <- list(broken, ref, miReaderRun(7))[order]
    out <- miReader$poolJaspResults(runs, ref, on_failure = "drop")
    expect_null(attr(out, "tableErrors"))
    expect_identical(attr(out, "imputations")$retained, order != 1L)
    expect_equal(out$first$score$score, 5)
  }
})

test_that("a broken declaration has the same table-local scope in either recipe or input order", {
  ref <- miReaderRun()
  badDf <- ref
  badDf$results$first$data[[1L]]$df <- 5L
  for (reverseRecipes in c(FALSE, TRUE)) {
    broken <- miReaderRun(9)
    row <- broken$results$first$data[[1L]]
    d <- jsonlite::parse_json(row$.miPooling)
    invalid <- d$outputs[[1L]]
    invalid$id <- "broken"
    invalid$rule <- "unknown"
    d$outputs <- c(d$outputs, list(invalid))
    if (reverseRecipes) d$outputs <- rev(d$outputs)
    row$.miPooling <- as.character(jsonlite::toJSON(d, auto_unbox = TRUE))
    row$score <- "unusable"
    broken$results$first$data[[1L]] <- row
    for (inputs in list(list(broken, ref, badDf), list(ref, badDf, broken))) {
      out <- miReader$poolJaspResults(inputs, ref, on_failure = "drop")
      expect_identical(attr(out, "imputations")$retained, rep(TRUE, 3))
      expect_named(attr(out, "tableErrors"), "first")
      expect_equal(out$second$score$score, 5)
    }
  }
})
