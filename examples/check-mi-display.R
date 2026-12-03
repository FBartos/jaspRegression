# From the module root, with the analysis dependencies and jaspTools resources ready:
# Rscript examples/check-mi-display.R <output-directory> <Chromium-executable>
# Optional Chromium flags can follow the executable.

# jaspTools writes the HTML in the current locale. Use UTF-8 for JASP table labels.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
if (!l10n_info()[["UTF-8"]])
  stop("Run the display check with a UTF-8 character locale.")

scenarios <- list(
  defaults = list(modelTerms = list(
    list(name = "model0", title = "Intercept only", components = list()),
    list(name = "model1", title = "Weight", components = list("wt"))
  )),
  blocks = list(modelTerms = list(
    list(name = "model0", title = "Weight", components = list("wt")),
    list(name = "model1", title = "Weight and cylinders", components = list("wt", "cyl"))
  ), factors = ~ cyl, fChange = TRUE, rSquaredChange = TRUE, residualStatistic = TRUE, partAndPartialCorrelation = TRUE, coefficientCi = TRUE, covarianceMatrix = TRUE,
     descriptives = TRUE, collinearityDiagnostic = TRUE, residualCasewiseDiagnostic = TRUE,
     residualCasewiseDiagnosticType = "allCases", dfbetas = TRUE, dffits = TRUE, covarianceRatio = TRUE,
     leverage = TRUE, mahalanobis = TRUE, vovkSellke = TRUE)
)
scenarios$noCoefficients <- c(scenarios$blocks, list(coefficientEstimate = FALSE))

runModule <- function(lib, output, variants) {
  .libPaths(c(lib, .libPaths()))
  stopifnot(identical(normalizePath(dirname(find.package("jaspRegression"))), normalizePath(lib)))
  library(jaspRegression)
  message("Using jaspBase ", utils::packageVersion("jaspBase"), ", jaspSyntax ",
          utils::packageVersion("jaspSyntax"), ", and jaspTools ", utils::packageVersion("jaspTools"))
  jaspTools::setPkgOption("reinstall.modules", FALSE)

  cars <- transform(mtcars, cyl = factor(cyl))
  results <- list()
  for (scenario in names(scenarios)) {
    for (variant in variants) {
      name <- paste(scenario, variant, sep = "-")
      options <- c(list(data = cars, dependent = ~ mpg, covariates = ~ wt), scenarios[[scenario]])
      if (variant != "original")
        options$miPooling <- identical(variant, "on")
      message("Running ", name)
      result <- jaspTools::runAnalysisSyntax(
        do.call(jaspRegression::RegressionLinear, options), view = FALSE, quiet = TRUE
      )
      if (!identical(result$status, "complete"))
        stop(name, " failed: ", result$status, " ", result$results$errorMessage)

      html <- jaspTools:::makeHtmlFromList(result)
      stopifnot(file.copy(html, file.path(dirname(html), paste0(name, ".html"))))
      results[[name]] <- result$results
    }
  }
  for (path in list.files(dirname(html), full.names = TRUE))
    file.copy(path, output, recursive = TRUE, overwrite = TRUE)
  saveRDS(results, file.path(output, paste0(variants[[1L]], ".rds")))
}

compareModuleDisplay <- function(output, chromium, chromeFlags) {
  baseline <- "90a8f2c695e81d0525225d21ce49363deee18e92"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  output <- normalizePath(output, winslash = "/", mustWork = TRUE)
  scratch <- tempfile("regression-display-")
  dir.create(scratch)
  archive <- file.path(scratch, "original.zip")
  original <- file.path(scratch, "original")
  revised <- file.path(scratch, "revised")
  dir.create(original)
  dir.create(revised)
  processx::run("git", c("archive", "--format=zip", paste0("--output=", archive), baseline))
  utils::unzip(archive, exdir = original)
  stopifnot(all(file.copy(c("DESCRIPTION", "NAMESPACE", "R", "inst", "man", "po", "src"),
                          revised, recursive = TRUE)))

  script <- normalizePath("examples/check-mi-display.R", winslash = "/", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  for (variant in c("original", "revised")) {
    lib <- file.path(scratch, paste0(variant, "-lib"))
    dir.create(lib)
    utils::install.packages(file.path(scratch, variant), lib = lib, repos = NULL, type = "source",
                           INSTALL_opts = c("--no-multiarch", "--preclean", "--clean"))
    stopifnot(file.exists(file.path(lib, "jaspRegression", "DESCRIPTION")))
    processx::run(rscript, c("--vanilla", script, "--worker", lib, output,
                            if (variant == "original") "original" else c("off", "on")),
                  wd = scratch, echo = TRUE)
  }

  tables <- function(node) {
    if (!is.list(node))
      return(list())
    if (!is.null(node$schema$fields))
      return(setNames(list(node), node$name))
    do.call(c, unname(lapply(node, tables)))
  }

  isPoolingField <- function(names) startsWith(names, ".mi")
  stripPooling <- function(table) {
    table$data <- lapply(table$data, function(row) row[!isPoolingField(names(row))])
    table
  }
  stripFootnoteSortKeys <- function(table) {
    # jaspBase uses the total column count when assigning these keys. Preserve the resulting note order.
    if (length(table$footnotes))
      table$footnotes <- lapply(table$footnotes, function(footnote) {
        footnote$myOrder <- NULL
        footnote
      })
    table
  }

  domTables <- function(name) {
    html <- file.path(output, paste0(name, ".html"))
    uri <- paste0(if (.Platform$OS.type == "windows") "file:///" else "file://", utils::URLencode(html))
    args <- c("--headless", "--disable-gpu", "--no-first-run", "--no-default-browser-check",
              "--disable-background-networking", "--allow-file-access-from-files", "--dump-dom",
              "--virtual-time-budget=5000", paste0("--user-data-dir=", file.path(scratch, "chrome")),
              chromeFlags, uri)
    dom <- processx::run(chromium, args, timeout = 30000)$stdout
    writeLines(dom, file.path(output, paste0(name, "-dom.html")), useBytes = TRUE)
    nodes <- xml2::xml_find_all(xml2::read_html(dom),
      "//div[contains(concat(' ', normalize-space(@class), ' '), ' jasp-table ')][.//table]")
    vapply(nodes, as.character, "")
  }

  old <- readRDS(file.path(output, "original.rds"))
  new <- readRDS(file.path(output, "off.rds"))
  for (scenario in names(scenarios)) {
    runs <- paste(scenario, c("original", "off", "on"), sep = "-")
    oldTables <- tables(old[[runs[1L]]])
    offTables <- tables(new[[runs[2L]]])
    onTables <- tables(new[[runs[3L]]])
    stopifnot(length(oldTables) >= 2L)
    if (!identical(oldTables, offTables))
      stop(scenario, ": ordinary result tables differ with pooling disabled.")
    if (!identical(lapply(oldTables, stripFootnoteSortKeys),
                   lapply(lapply(onTables, stripPooling), stripFootnoteSortKeys)))
      stop(scenario, ": ordinary result tables differ with pooling enabled.")
    stopifnot(identical("modelContainer_coeffTable" %in% names(onTables), scenario != "noCoefficients"))
    for (table in onTables) {
      fields <- vapply(table$schema$fields, `[[`, "", "name")
      stopifnot(!any(isPoolingField(fields)))
    }
    metadata <- sum(vapply(onTables, function(table) {
      sum(vapply(table$data, function(row) is.character(row$.miPooling) && startsWith(row$.miPooling, "{"), FALSE))
    }, 0L))
    stopifnot(identical(metadata, switch(scenario, blocks = 9L, noCoefficients = 8L, defaults = 3L)))

    originalDom <- domTables(runs[1L])
    if (length(originalDom) != length(oldTables))
      stop(scenario, ": Chromium did not render every original result table.")
    if (!identical(originalDom, domTables(runs[2L])) || !identical(originalDom, domTables(runs[3L])))
      stop(scenario, ": Chromium rendered a different table, title, cell or note.")
    cat(scenario, "passed:", length(originalDom), "identical rendered tables and",
        metadata, "schema-hidden pooling bindings\n")
  }

  # Exercise the real percentage formatter and the colspan of a grouped
  # source header. One of the two fits exceeds the Cook's distance cutoff.
  source("inst/examples/poolJaspResults.R", local = TRUE)
  run <- list(status = "complete", results = new[["blocks-on"]])
  id <- "modelContainer_influenceTable"
  inputs <- lapply(c(0, 2), function(d) {
    tab <- run$results$modelContainer$collection[[id]]
    j <- match("cooksDistance", vapply(tab$schema$fields, `[[`, "", "name"))
    tab$schema$fields[[j]]$overTitle <- "Influence measures"
    tab$data[[1L]]$cooksDistance <- d
    run$results$modelContainer$collection[[id]] <- tab
    run
  })
  pooled <- poolJaspAnalysis(inputs, inputs[[1L]])
  html <- jaspTools:::makeHtmlFromList(pooled)
  stopifnot(file.copy(html, file.path(output, "pooled-percent.html"), overwrite = TRUE))
  domTables("pooled-percent")
  doc <- xml2::read_html(file.path(output, "pooled-percent-dom.html"))
  group <- xml2::xml_find_all(doc, "//tr[contains(@class,'over-title')]/th[normalize-space(.)='Influence measures']")
  stopifnot(length(group) == 1L, as.integer(xml2::xml_attr(group, "colspan")) >= 2L)
  tab <- xml2::xml_find_first(group[[1L]], "ancestor::table[1]")
  cells <- xml2::xml_text(xml2::xml_find_all(tab, ".//td[contains(@class,'percentage')]"))
  stopifnot(any(grepl("^50([.,]0+)?[[:space:]\u2009\u00a0]*%$", trimws(cells))))
  cat("Pooled threshold rendered as a percentage under the source overtitle.\n")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[[1L]] == "--worker") {
  runModule(args[[2L]], args[[3L]], args[-(1:3)])
} else {
  if (length(args) < 2L)
    stop("Supply an output directory and a Chromium executable.")
  compareModuleDisplay(args[[1L]], args[[2L]], args[-(1:2)])
}
