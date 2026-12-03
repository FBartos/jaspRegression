context("Multiple-imputation table capture")

# The reader is a standalone example. Loading its functions needs no MI setup.
reader <- testthat::test_path("..", "..", "inst", "examples", "poolJaspResults.R")
if (!file.exists(reader)) reader <- system.file("examples", "poolJaspResults.R", package = "jaspRegression")
source(reader, local = TRUE)
mi <- jaspRegression:::mi

test_that("capture refreshes registered fits on a reused container", {
  # Reuse one native container as the analysis does after a display option change.
  fit <- lm(mpg ~ wt, mtcars)
  native <- jaspBase:::create_cpp_jaspResults("Capture checks", NULL)
  cached <- jaspBase:::jaspResultsR$new(native)
  cached <- jaspRegression:::miCapture(cached, enabled = TRUE)
  cached <- jaspRegression:::registerMiModel(cached, "fit", fit)
  expect_error(jaspRegression:::registerMiModel(cached, "fit", fit), "distinct")
  cached <- jaspRegression:::miCapture(cached, enabled = TRUE)
  cached <- jaspRegression:::registerMiModel(cached, "fit", fit)
  expect_named(attr(cached, "miModels"), "fit")
})

captureNativeTables <- function(fit, enabled = TRUE, register = TRUE, missingContrast = FALSE) {
  native <- jaspBase:::create_cpp_jaspResults("Native writes", NULL)
  parent <- jaspRegression:::miCapture(jaspBase:::jaspResultsR$new(native), enabled = enabled)
  if (register) parent <- jaspRegression:::registerMiModel(parent, "fit", fit, label = "Fit A")
  makeTable <- function(id, declarations) {
    table <- jaspRegression:::createJaspTable(id, parent = parent)
    for (field in names(declarations)) {
      role <- declarations[[field]]$stat
      type <- if (length(role) == 1L && role %in% c("model", "id")) "string" else "number"
      table$addColumnInfo(field, type = type, mi = declarations[[field]])
    }
    parent[[id]] <- table
    table
  }

  cases <- data.frame(case = c("B", "A"), score = c(2, 4))
  batch <- function(rows) setNames(lapply(seq_len(nrow(rows)), function(i) as.list(rows[i, , drop = FALSE])),
                                   paste0("row", seq_len(nrow(rows))))
  plain <- makeTable("plain", list(case = mi("id"), score = mi("gen")))
  plain$addRows(batch(cases))

  coefficient <- list(fitted = mi("model"), term = mi("id"), p = mi("coef"), std = mi("se"),
                      prob = mi("p"), freedom = mi("df"), ratio = mi("t"), lo = mi("lower"),
                      hi = mi("upper", level = 0.90))
  rows <- data.frame(fitted = "Fit A", term = names(coef(fit)), p = unname(coef(fit)),
                     std = unname(coef(summary(fit))[, 2L]), prob = 0, freedom = 0, ratio = 0, lo = 0, hi = 0)
  for (id in c("frame", "columns", "batch", "append", "replaced", "translated", "broken")) {
    table <- makeTable(id, coefficient)
    switch(id,
      frame = table$setData(rows),
      columns = table$setData(as.list(rows)),
      batch = table$addRows(batch(rows)),
      append = { table$setData(rows[FALSE, ]); table$addRows(rows[1, ]); table$addRows(rows[2, ]) },
      replaced = {
        table$addRows(rows, miKey = "wrong length")
        table$setData(NULL)
        table$setData(rows[2:1, ])
        table$setData(rows)
      },
      translated = table$setData(transform(rows, term = c("Constant", "Poids")), miKey = rows$term),
      broken = {
        table$addRows(rows[1L, ])
        table$addRows(rows[2L, ], miKey = "mispelled")
      })
  }
  bad <- makeTable("bad", list(case = mi(c("id", "gen")), score = mi("gen")))
  bad$setData(cases)
  ci <- coefficient
  ci$lo <- mi("lower", level = 0.95)
  makeTable("conflict", ci)$setData(rows)
  cov <- makeTable("typo", list(fitted = mi("model"), term = mi("id"), score = mi("cov", term = "wtt")))
  cov$addRows(list(fitted = "Fit A", term = "wt", score = 2))

  cor <- makeTable("cor", list(fitted = mi("model"), term = mi("id"), effect = mi("cor")))
  cor$setData(data.frame(fitted = "Fit A", term = "Poids", effect = 0.5), miKey = "wt", miScale = "signed")

  if (register) parent <- jaspRegression:::registerMiModel(parent, "second", fit, label = "Fit B")
  summary <- makeTable("summary", list(fitted = mi("model"), score = mi("gen")))
  summary$addRows(data.frame(fitted = c("Fit A", "Fit B"), score = c(7, 3)))
  alias <- makeTable("alias", list(fitted = mi("model"), modelId = mi("R2"), model = mi("gen"),
    change = mi("derived", from = "modelId", operation = "difference", ref = "previous", first = 0)))
  alias$setData(data.frame(fitted = c("Fit A", "Fit B"), modelId = c(0.25, 0.36), model = 2:3,
                           change = c(0.25, 0.11)))

  contrast <- makeTable("contrast", list(case = mi("id"), beta = mi("coef"), se = mi("se"),
                                        df = mi("df"), point = mi("gen", threshold = 1)))
  contrast$mi(family = "pair")
  contrast$setData(data.frame(case = "B - A", beta = 2, se = 1, df = 12,
                              point = if (missingContrast) NA_real_ else 2))
  late <- makeTable("late", list(case = mi("id"), beta = mi("gen")))
  late$addRows(list(case = "A", beta = 2))
  late$addColumnInfo("extra", type = "number", mi = mi("gen"))
  late$addRows(list(case = "B", beta = 3, extra = 4))
  noLevel <- coefficient
  noLevel$hi <- mi("upper")
  makeTable("noLevel", noLevel)$setData(rows)
  native$complete()
  jsonlite::parse_json(native$getResults())
}

test_that("native replacements, appends and named batches preserve and pool their displayed rows", {
  fit <- lm(mpg ~ wt, mtcars)
  on <- captureNativeTables(fit)
  off <- captureNativeTables(fit, enabled = FALSE)
  for (id in names(on$results)) {
    captured <- on$results[[id]]
    ordinary <- off$results[[id]]
    if (!is.list(captured) || is.null(captured$schema)) next
    expect_identical(captured$schema, ordinary$schema)
    visible <- lapply(captured$data, function(row) row[!startsWith(names(row), ".mi")])
    expect_identical(visible, ordinary$data)
  }
  ref <- jaspPoolingReference(on)
  expect_setequal(names(.jaspDeclarationIssues(ref$groups)), c("bad", "broken", "conflict", "typo", "late", "noLevel"))
  expect_match(ref$groups$broken$error, "mispelled")
  expect_match(ref$groups$conflict$error, "confidence level")
  expect_match(ref$groups$typo$error, "wtt")
  expect_match(ref$groups$bad$error, "column case")
  expect_match(ref$groups$late$error, "before filling")
  expect_match(ref$groups$noLevel$error, "confidence level")
  unregistered <- jaspPoolingReference(captureNativeTables(fit, register = FALSE))
  expect_match(unregistered$groups$frame$error, "Register the model")
  expect_null(unregistered$groups$plain$error)

  runs <- list(on, captureNativeTables(fit, missingContrast = TRUE))
  values <- poolJaspResults(runs, ref, conf.level = 0.90)
  report <- poolJaspAnalysis(runs, ref)
  expect_equal(values$contrast$pair$beta, 2)
  expect_true(is.na(values$contrast$point$point))
  expect_equal(values$contrast$point$point_threshold, 1)
  expect_identical(values$plain$score$case, c("B", "A"))
  expect_identical(values$summary$score$modelId, c("fit", "second"))
  expect_equal(values$alias$modelFit$modelId.1, c(0.25, 0.36))
  expect_equal(values$alias$model$model.1, 2:3)
  expect_equal(values$alias$change$change, c(0.25, 0.11))
  expect_identical(values$cor$effect$termId, "wt")
  for (id in c("frame", "columns", "batch", "append", "replaced", "translated")) {
    out <- values[[id]]$coefficients
    expect_equal(out$p, unname(coef(fit)))
    expect_equal(out$ratio, out$p / out$std)
    expect_equal(out$prob, 2 * pt(-abs(out$ratio), out$freedom))
    expect_equal(out$hi, out$p + qt(.95, out$freedom) * out$std)
    expect_identical(out$termId, names(coef(fit)))
    for (field in c("p", "ratio", "freedom", "prob", "lo", "hi"))
      expect_equal(vapply(report$results[[id]]$data, `[[`, 0, field), out[[field]])
  }
})

test_that("recoded nested models retain likelihood inputs", {
  # Adding main effects recodes the existing factor interaction. These are
  # nested model spaces even though a subset of coefficient names cannot express
  # the Wald test. The likelihood inputs still describe the actual nested fit.
  cars <- transform(mtcars, cyl = factor(cyl))
  reduced <- lm(mpg ~ wt:cyl, cars)
  full <- lm(mpg ~ wt + cyl + wt:cyl, cars)
  parent <- jaspRegression:::registerMiModel(list(), "reduced", reduced)
  parent <- jaspRegression:::registerMiModel(parent, "full", full)
  models <- attr(parent, "miModels")
  joint <- jaspRegression:::.miJointRow(models$full, models$reduced, "blockChange")
  expect_identical(joint$.miRole, "blockChange")
  expect_identical(joint$.miTermIds, "[]")
  expect_identical(joint$.miEstimates, "[]")
  expect_identical(joint$.miCovariance, "[]")
  expect_equal(joint$.miTestDf, full$rank - reduced$rank)
  expect_equal(joint$.miLogLik, as.numeric(logLik(full)))
  expect_equal(joint$.miReferenceLogLik, as.numeric(logLik(reduced)))
  expect_identical(jaspRegression:::.miJointRow(models$full, models$full, "blockChange")$.miRole, "skip")
  unrelated <- jaspRegression:::registerMiModel(list(), "other", lm(mpg ~ hp, cars))
  expect_error(jaspRegression:::.miJointRow(models$full, attr(unrelated, "miModels")$other, "blockChange"), "not nested")
})

test_that("external comparison models use the same response, weights and offsets", {
  dat <- transform(mtcars, w = rep(c(1, 2), 16), off = wt / 10)
  run <- function(full, base = NULL) {
    cpp <- jaspBase:::create_cpp_jaspResults("Comparison checks", NULL)
    parent <- jaspRegression:::miCapture(jaspBase:::jaspResultsR$new(cpp), enabled = TRUE)
    if (!is.null(base))
      parent <- jaspRegression:::registerMiModel(parent, "base", base, referenceOnly = TRUE)
    parent <- jaspRegression:::registerMiModel(parent, "full", full)
    tab <- jaspRegression:::createJaspTable("Comparison", parent = parent)
    tab$addColumnInfo("model", type = "string", mi = mi("model"))
    comparison <- if (is.null(base)) "previous" else jaspRegression:::miModel("base")
    tab$addColumnInfo("F", type = "number", mi = mi("F", ref = comparison))
    tab$addRows(list(model = "full", F = 1))
    parent[["comparison"]] <- tab
    cpp$complete()
    jsonlite::parse_json(cpp$getResults())
  }
  full <- lm(mpg ~ wt + hp, dat)
  zero <- rep(0, nrow(dat))
  equivalent <- lm(mpg ~ wt, dat, weights = 1 + zero, offset = zero)
  weighted <- lm(mpg ~ wt + hp, dat, weights = w, offset = off)
  reduced <- lm(mpg ~ wt, dat, weights = w, offset = off)
  for (pair in list(list(full, equivalent), list(weighted, reduced))) {
    native <- run(pair[[1L]], pair[[2L]])
    expect_true(validateJaspPoolingDeclarations(native))
    values <- poolJaspResults(list(native, native), native, rules = list(model_comparison = "likelihood"))
    expect_equal(values$comparison$blockChange$F,
                 2 * as.numeric(logLik(pair[[1L]]) - logLik(pair[[2L]])))
  }
  invalid <- list(response = lm(disp ~ wt, dat), weights = lm(mpg ~ wt, dat, weights = w),
                  offsets = lm(mpg ~ wt, dat, offset = off))
  for (reason in names(invalid)) {
    native <- run(full, invalid[[reason]])
    expect_identical(native$status, "complete")
    expect_error(validateJaspPoolingDeclarations(native), paste0("comparison: .*", reason))
  }

  # The original call is not a record of the data. These fits share a call
  # environment, but it held different responses and designs when they ran.
  train <- transform(dat, y = disp, cyl = factor(cyl))
  wrongY <- lm(y ~ wt, train, model = FALSE, x = TRUE, y = TRUE)
  train$y <- train$mpg
  base <- lm(y ~ wt:cyl, train, model = FALSE, x = TRUE, y = TRUE)
  full <- lm(y ~ wt + disp + wt:cyl, train, model = FALSE, x = TRUE, y = TRUE)
  frame <- lm(y ~ wt:cyl, train)
  onlyY <- lm(y ~ wt + hp, train, weights = w, offset = off, model = FALSE, y = TRUE)
  baseline <- lm(y ~ 1, train, weights = w, offset = off)
  onlyX <- lm(y ~ wt, train, model = FALSE, x = TRUE)
  neither <- lm(y ~ wt, train, model = FALSE)
  train$wt <- train$hp ^ 2
  wrongX <- lm(y ~ wt, train, model = FALSE, x = TRUE, y = TRUE)
  expect_error(validateJaspPoolingDeclarations(run(full, wrongY)), "comparison: .*same response")
  expect_error(validateJaspPoolingDeclarations(run(full, wrongX)), "comparison: .*not nested")
  rm(train)

  for (ref in list(base, frame)) {
    native <- run(full, ref)
    expect_true(validateJaspPoolingDeclarations(native))
    values <- poolJaspResults(list(native, native), native, rules = list(model_comparison = "likelihood"))
    expect_equal(values$comparison$blockChange$F, 2 * as.numeric(logLik(full) - logLik(ref)))
  }
  native <- run(onlyY)
  values <- poolJaspResults(list(native, native), native, rules = list(model_comparison = "likelihood"))
  expect_equal(values$comparison$blockChange$F, 2 * as.numeric(logLik(onlyY) - logLik(baseline)) / 2)
  expect_error(validateJaspPoolingDeclarations(run(full, onlyX)), "comparison: .*base must retain its response")
  expect_error(validateJaspPoolingDeclarations(run(onlyY, base)), "comparison: .*full must retain its design")
  expect_error(validateJaspPoolingDeclarations(run(neither)), "comparison: .*full must retain its response")
})

test_that("covariance, design and case diagnostics preserve escaped predictor names", {
  fields <- c('my "\u010d"\\\\weight', "distance & weight", "literal &amp; < x > &lt;", ".mileage")
  dat <- mtcars
  names(dat)[match(c("wt", "disp", "hp", "drat"), names(dat))] <- fields
  predictors <- as.formula(call("~", Reduce(function(a, b) call("+", a, b), lapply(fields, as.name))))
  model <- list(list(name = "model0", title = "A", components = as.list(fields)))
  result <- jaspTools::runAnalysisSyntax(jaspRegression::RegressionLinear(data = dat, dependent = ~ mpg,
    covariates = predictors, modelTerms = model, covarianceMatrix = TRUE, collinearityDiagnostic = TRUE,
    residualCasewiseDiagnostic = TRUE, residualCasewiseDiagnosticType = "allCases", dfbetas = TRUE,
    miPooling = TRUE), view = FALSE, quiet = TRUE)
  expect_identical(result$status, "complete")
  reference <- jaspPoolingReference(result)
  expect_true(validateJaspPoolingDeclarations(reference))
  out <- poolJaspResults(list(result, result), reference)
  expect_null(attr(out, "tableErrors"))
  covariance <- out$modelContainer_coeffCovMatrixTable
  expect_identical(names(covariance), paste0("covariance:", fields))
  expect_identical(covariance[[1L]]$termId, fields)
  expect_true(all(fields %in% names(out$modelContainer_collinearityTable[[1L]])))
  dfbetas <- paste0("DFBETAS_", fields)
  expect_true(all(dfbetas %in% names(out$modelContainer_influenceTable)))

  native <- result$results$modelContainer$collection
  report <- poolJaspAnalysis(list(result, result), reference)$results$modelContainer$collection
  columns <- list(modelContainer_coeffCovMatrixTable = fields,
                  modelContainer_collinearityTable = fields,
                  modelContainer_influenceTable = dfbetas)
  for (id in names(columns)) {
    schema <- vapply(report[[id]]$schema$fields, function(field) field$name, "")
    row <- report[[id]]$data[[1L]]
    expect_true(all(columns[[id]] %in% schema))
    expect_equal(row[columns[[id]]], native[[id]]$data[[1L]][columns[[id]]], tolerance = 1e-10)
    expect_false(any(startsWith(setdiff(names(row), schema), ".mi")))
  }
  labels <- function(table) lapply(table$data, function(row) row$name)
  expect_identical(labels(report$modelContainer_coeffCovMatrixTable),
                   labels(native$modelContainer_coeffCovMatrixTable))
})

test_that("nonestimable fits return a JASP validation reason", {
  register <- jaspRegression:::registerMiModel
  dat <- transform(mtcars, g = factor(cyl), h = factor(cyl))
  expect_error(register(list(), "m", lm(mpg ~ wt + g + h, dat), label = "Confounded"),
               "Confounded.*finite estimate.*positive SE", class = "validationError")
  expect_error(register(list(), "saturated", lm(y ~ x, data.frame(y = 1:2, x = 1:2))),
               "residual degrees of freedom", class = "validationError")
  expect_error(register(list(), "constant", lm(y ~ 1, data.frame(y = rep(0, 4)))),
               "positive SE", class = "validationError")

  blocks <- list(list(name = "model0", title = "Confounded", components = list("wt", "g", "h")))
  run <- function(capture) {
    jaspTools::runAnalysisSyntax(jaspRegression::RegressionLinear(data = dat, dependent = ~ mpg,
      covariates = ~ wt, factors = ~ g + h, modelTerms = blocks, miPooling = capture), view = FALSE, quiet = TRUE)
  }
  expect_identical(run(FALSE)$status, "complete")
  failed <- run(TRUE)
  expect_identical(failed$status, "validationError")
  expect_match(failed$results$errorMessage, "finite estimate.*positive SE")
  expect_false(grepl("Stack trace|terminated unexpectedly", failed$results$errorMessage))
})

test_that("visible case fields cannot be mistaken for a model registry", {
  ids <- c(".miModelsLabel", ".miModels")
  jaspSyntax::loadDataSet(setNames(data.frame(a = 1:2, b = 1:2), ids))
  on.exit(jaspSyntax::clearDatasetState())
  encoded <- names(jaspSyntax::readLoadedDataset(decode = FALSE))
  for (field in encoded) {
    id <- jaspBase::decodeColNames(field)
    cpp <- jaspBase:::create_cpp_jaspResults("Case summaries", NULL)
    parent <- jaspRegression:::miCapture(jaspBase:::jaspResultsR$new(cpp), enabled = TRUE)
    tab <- jaspRegression:::createJaspTable("Case summaries", parent = parent)
    tab$addColumnInfo(field, type = "string", mi = mi("id"))
    tab$addColumnInfo("score", type = "number", mi = mi("gen"))
    tab$setData(setNames(data.frame("Case A", 9), c(field, "score")))
    parent[["cases"]] <- tab
    cpp$complete()
    run <- jsonlite::parse_json(parent$.__enclos_env__$private$getResults())
    expect_true(id %in% vapply(run$results$cases$schema$fields, `[[`, "", "name"))
    inputs <- list(run, run)
    expect_identical(poolJaspResults(inputs, run)$cases$score[[id]], "Case A")
    row <- poolJaspAnalysis(inputs, run)$results$cases$data[[1L]]
    expect_identical(row[[id]], "Case A")
    expect_equal(row$score, 9)
  }
})
