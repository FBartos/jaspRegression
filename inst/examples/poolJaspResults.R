# Pool one completed JASP analysis per imputation. Supply result envelopes, JSON
# strings, or JSON file paths. The first retained analysis provides the report layout.
poolJaspAnalysis <- function(results, conf.level = NULL, on_failure = c("error", "drop"), reference = NULL) {
  # 1. Identify the annotated tables and match them across imputations.
  on_failure <- match.arg(on_failure)
  analysis <- .findJaspPoolingTables(results, on_failure, reference)
  conf.level <- .jaspReportConfidenceLevel(analysis$tables, conf.level)

  # 2. Pool each table and write its statistics into their native rows and columns.
  pooledTables <- list()
  for (name in names(analysis$tables)) {
    table <- analysis$tables[[name]]
    values <- .poolJaspTable(table$outputs, conf.level)
    pooledTables[[name]] <- .renderJaspPoolingTable(table$sources, table$outputs, values)
  }

  # 3. Return the tables to their original collections and add the method legend.
  report <- .assembleJaspReport(analysis$template, pooledTables, analysis$audit, on_failure)
  if (on_failure == "drop") attr(report, "imputations") <- analysis$audit
  report
}

# Numerical interface: one data frame per declared output.
poolJaspResults <- function(results, conf.level = 0.95, on_failure = c("error", "drop"), reference = NULL) {
  .checkJaspConfidenceLevel(conf.level)
  on_failure <- match.arg(on_failure)
  analysis <- .findJaspPoolingTables(results, on_failure, reference)
  pooled <- list()
  for (table in analysis$tables) {
    values <- .poolJaspTable(table$outputs, conf.level)
    pooled[names(values)] <- values
  }
  if (on_failure == "drop") {
    attr(pooled, "imputations") <- analysis$audit
    if (any(!analysis$audit$retained))
      message("Pooled ", sum(analysis$audit$retained), " of ", nrow(analysis$audit),
              " imputations. See attr(result, \"imputations\") for the exclusions.")
  }
  pooled
}

# Apply the declared rule to each matched row ----
.poolJaspTable <- function(outputs, conf.level) {
  pooled <- list()
  for (id in names(outputs)) {
    imputations <- outputs[[id]]
    job <- imputations[[1L]]
    rule <- .jaspPoolingRules[[job$rule]]
    rows <- lapply(seq_along(job$rows), function(i) {
      inputs <- lapply(imputations, function(imputation) imputation$rows[[i]])
      rule$pool(inputs, inputs[[1L]]$completeDf, conf.level, paste(id, job$keys[i]))
    })
    pooled[[id]] <- .jaspOutputDataFrame(rows, job, rule, id)
  }
  pooled
}

.jaspOutputDataFrame <- function(rows, job, rule, id) {
  computed <- lapply(job$columns, function(statistic) {
    values <- vapply(rows, `[[`, rule$statistics[[statistic]], statistic)
    if (is.numeric(values)) {
      unavailable <- isTRUE(rule$allowMissing) & is.na(values) & !is.nan(values)
      if (any(!is.finite(values) & !unavailable))
        stop("The requested statistic ", statistic, " is outside the numerical range for ", id, ".", call. = FALSE)
    }
    values
  })
  as.data.frame(c(job$carry, computed), optional = TRUE)
}

.checkJaspConfidenceLevel <- function(conf.level) {
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1)
    stop("conf.level must be between zero and one.", call. = FALSE)
}

# Source sibling scripts into the caller's environment, also when the entry
# point was sourced by absolute path or via sys.source() outside the checkout.
(function(target) {
  directory <- "inst/examples"
  for (i in rev(seq_along(sys.frames()))) {
    frame <- sys.frame(i)
    if (identical(sys.function(i), base::source)) {
      path <- frame$ofile
    } else if (identical(sys.function(i), base::sys.source)) {
      path <- frame$file
    } else next
    if (is.character(path) && identical(basename(path), "poolJaspResults.R")) {
      directory <- if (isTRUE(frame$chdir)) "." else dirname(path)
      break
    }
  }
  for (file in c("jaspPoolingInputs.R", "jaspPoolingRules.R", "jaspPoolingLegacy.R", "renderPooledJasp.R"))
    sys.source(file.path(directory, file), envir = target)
})(environment())
