# Pool one completed JASP analysis per imputation. Supply result envelopes, JSON
# strings, or JSON file paths. The first retained analysis provides the report layout.
poolJaspAnalysis <- function(results, reference, conf.level = NULL, on_failure = c("error", "drop"),
                             diagnostics = FALSE, rules = list()) {
  # 1. Identify the annotated tables and match them across imputations.
  on_failure <- match.arg(on_failure)
  if (!is.logical(diagnostics) || length(diagnostics) != 1L || is.na(diagnostics))
    stop("diagnostics must be TRUE or FALSE.", call. = FALSE)
  analysis <- .findJaspPoolingTables(results, on_failure, reference, rules)
  if (!is.null(conf.level)) .checkJaspConfidenceLevel(conf.level)

  # 2. Pool each table and write its statistics into their native rows and columns.
  pooledTables <- list()
  for (name in names(analysis$tables)) {
    table <- analysis$tables[[name]]
    if (is.null(table$error)) {
      level <- .jaspReportConfidenceLevel(list(table), conf.level)
      values <- .poolJaspTable(table$outputs, level, keepDiagnostics = TRUE)
      rendered <- tryCatch(.renderJaspPoolingTable(table$sources, table$outputs, values, diagnostics), error = identity)
      if (!inherits(rendered, "error")) {
        pooledTables[[name]] <- rendered
        next
      }
      table$error <- conditionMessage(rendered)
    }
    # The schema itself can be the reason for the table error.
    source <- table$sources[[1L]]
    source$schema <- list(fields = list())
    source$data <- list()
    source$footnotes <- list()
    source$error <- list(errorMessage = paste0("Pooling is unavailable for this table. ",
                                               .escapeJaspPoolingText(table$error)))
    pooledTables[[name]] <- list(table = source, methods = character())
  }

  # 3. Return the tables to their original collections and add the method legend.
  report <- .assembleJaspReport(analysis$template, pooledTables, analysis$audit, on_failure)
  if (on_failure == "drop") attr(report, "imputations") <- analysis$audit
  report
}

# Numerical interface: table ID -> output ID -> data frame.
poolJaspResults <- function(results, reference, conf.level = NULL, on_failure = c("error", "drop"),
                            rules = list()) {
  if (!is.null(conf.level)) .checkJaspConfidenceLevel(conf.level)
  on_failure <- match.arg(on_failure)
  analysis <- .findJaspPoolingTables(results, on_failure, reference, rules)
  pooled <- list()
  for (name in names(analysis$tables)) {
    table <- analysis$tables[[name]]
    if (!is.null(table$error)) next
    level <- .jaspReportConfidenceLevel(list(table), conf.level)
    pooled[[name]] <- .poolJaspTable(table$outputs, level)
  }
  issues <- .jaspDeclarationIssues(analysis$tables)
  if (length(issues)) attr(pooled, "tableErrors") <- issues
  if (on_failure == "drop") {
    attr(pooled, "imputations") <- analysis$audit
    if (any(!analysis$audit$retained))
      message("Pooled ", sum(analysis$audit$retained), " of ", nrow(analysis$audit),
              " imputations. See attr(result, \"imputations\") for the exclusions.")
  }
  pooled
}

# Apply the declared rule to each matched row ----
.poolJaspTable <- function(outputs, conf.level, keepDiagnostics = FALSE) {
  pooled <- list()
  derived <- list()
  for (id in names(outputs)) {
    imputations <- outputs[[id]]
    job <- imputations[[1L]]
    rule <- .jaspPoolingRules[[job$rule]]
    if (!is.null(rule$derive)) {
      derived[[id]] <- job
      next
    }
    if (!is.null(rule$poolBlock)) {
      pooled[[id]] <- rule$poolBlock(imputations)
      next
    }
    rows <- lapply(seq_along(job$rows), function(i) {
      inputs <- lapply(imputations, function(imputation) imputation$rows[[i]])
      tryCatch({
        if (identical(job$declaration$missing, "cell") && !isTRUE(rule$checksMissingInputs) &&
            anyNA(vapply(inputs, `[[`, 0, "estimate")))
          .jaspUndefined("This value is undefined in at least one retained imputation.")
        result <- rule$pool(inputs, inputs[[1L]]$completeDf, conf.level, paste(id, job$keys[i]))
        for (statistic in job$columns) {
          value <- result[[statistic]]
          # D2 has a chi-square limit when the likelihood ratios agree exactly.
          if (job$rule == "likelihoodD2" && statistic == "df2" && identical(value, Inf)) next
          if (is.numeric(value) && !is.finite(value) &&
              !(isTRUE(rule$allowMissing) && is.na(value) && !is.nan(value)))
            .jaspUndefined("The pooled ", statistic, " is outside the numerical range.")
        }
        result
      }, jaspPoolingUndefined = identity)
    })
    pooled[[id]] <- .jaspOutputDataFrame(rows, job, rule)
    if (length(job$threshold))
      pooled[[id]] <- .jaspAddThresholdRate(pooled[[id]], imputations)
    family <- job$declaration$contrast
    if (!is.null(family) && family$adjust != "none") {
      for (column in names(job$columns)[job$columns == "p"])
        pooled[[id]][[column]] <- stats::p.adjust(pooled[[id]][[column]], method = family$adjust, n = length(rows))
    }
    if (keepDiagnostics)
      attr(pooled[[id]], "diagnostics") <- lapply(rows, `[[`, "diagnostics")
  }
  for (id in names(derived)) {
    job <- derived[[id]]
    pooled[[id]] <- .jaspPoolingRules[[job$rule]]$derive(job, pooled)
  }
  pooled
}

# Compare before averaging. A missing mean and a defined threshold frequency
# can coexist when only some of the completed fits supply the diagnostic.
.jaspAddThresholdRate <- function(values, imputations) {
  exceeded <- defined <- integer(nrow(values))
  for (job in imputations) {
    x <- vapply(job$rows, `[[`, 0, "estimate")
    bounds <- job$threshold
    flag <- if (length(bounds) == 1L) x > bounds[1L] else x < bounds[1L] | x > bounds[2L]
    defined <- defined + !is.na(flag)
    exceeded <- exceeded + (!is.na(flag) & flag)
  }
  source <- imputations[[1L]]$declaration$inputs[["estimate"]]
  field <- tail(make.unique(c(names(values), paste0(source, "_threshold"))), 1L)
  rate <- exceeded / defined
  rate[defined == 0L] <- NA_real_
  values[[field]] <- rate
  attr(values, "thresholdColumn") <- field
  attr(values, "thresholdIncomplete") <- any(defined < length(imputations))
  values
}

.jaspOutputDataFrame <- function(rows, job, rule) {
  failed <- vapply(rows, inherits, FALSE, "jaspPoolingUndefined")
  reasons <- rep(NA_character_, length(rows))
  if (any(failed)) {
    reasons[failed] <- vapply(rows[failed], conditionMessage, "")
    missing <- lapply(rule$statistics, function(prototype) prototype[NA_integer_])
    rows[failed] <- rep(list(missing), sum(failed))
  }
  computed <- lapply(job$columns, function(statistic) {
    vapply(rows, `[[`, rule$statistics[[statistic]], statistic)
  })
  output <- as.data.frame(c(job$carry, computed), optional = TRUE)
  if (any(failed)) attr(output, "poolingFailure") <- reasons
  output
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
  for (file in c("jaspPoolingInputs.R", "jaspPoolingRules.R", "renderPooledJasp.R"))
    sys.source(file.path(directory, file), envir = target)
})(environment())
