# Validate the same bindings that will be used to render the pooled table.
.validateJaspDisplay <- function(source, jobs) {
  .jaspReportConfidenceLevel(list(list(outputs = lapply(jobs, list))), NULL)
  .jaspDisplayBindings(source, jobs)
  invisible(TRUE)
}

# Use the confidence level requested by the native tables.
.jaspReportConfidenceLevel <- function(tables, conf.level) {
  displays <- list()
  for (table in tables) {
    for (id in names(table$outputs))
      displays[[length(displays) + 1L]] <- .jaspDisplayRecipe(table$outputs[[id]][[1L]], id)
  }
  levels <- unique(Filter(Negate(is.null), lapply(displays, `[[`, "confLevel")))
  if (length(levels) > 1L)
    stop("The native tables request different confidence levels.", call. = FALSE)
  if (is.null(conf.level))
    conf.level <- if (length(levels)) levels[[1L]] else 0.95
  if (length(levels) && !isTRUE(all.equal(conf.level, levels[[1L]])))
    stop("Use the native table's confidence level or omit conf.level.", call. = FALSE)
  .checkJaspConfidenceLevel(conf.level)
  conf.level
}

.jaspDisplayRecipe <- function(job, id) {
  display <- job$declaration$display
  if (!is.list(display) || anyDuplicated(names(display)) ||
      !all(c("labels", "cells") %in% names(display)) ||
      !all(names(display) %in% c("labels", "cells", "related", "confLevel", "note")))
    stop("Expected a native display recipe for ", id, ".", call. = FALSE)
  if (!is.null(display$note))
    .jaspPoolingString(display$note, "display note")
  if (!is.null(display$confLevel))
    .checkJaspConfidenceLevel(display$confLevel)
  display
}

# Assemble the native report after each table has been pooled and formatted.
.assembleJaspReport <- function(template, pooledTables, audit, on_failure) {
  rendered <- methods <- character()

  retain <- function(nodes, metadata, properties = character()) {
    keep <- logical(length(metadata))
    for (i in seq_along(metadata)) {
      entry <- metadata[[i]]
      name <- entry[["name"]]
      node <- nodes[[name]]
      if (is.null(node)) next
      if (identical(entry[["type"]], "table") && name %in% names(pooledTables)) {
        table <- pooledTables[[name]]
        nodes[[name]] <- table$table
        metadata[[i]]$title <- table$table$title
        methods <<- union(methods, table$methods)
        rendered <<- c(rendered, name)
        keep[i] <- TRUE
      } else if (identical(entry[["type"]], "collection")) {
        children <- retain(node[["collection"]], entry[["meta"]])
        if (!length(children$meta)) next
        node[["collection"]] <- children$nodes
        entry[["meta"]] <- children$meta
        nodes[[name]] <- node
        metadata[[i]] <- entry
        keep[i] <- TRUE
      }
    }
    entries <- list()
    for (entry in metadata[keep]) {
      entries[[length(entries) + 1L]] <- entry
      companion <- pooledTables[[entry$name]]$diagnostics
      if (is.null(companion)) next
      companion$name <- tail(make.unique(c(names(nodes), paste0(entry$name, "_diagnostics"))), 1L)
      nodes[[companion$name]] <- companion
      entries[[length(entries) + 1L]] <- list(name = companion$name, title = companion$title, info = "", type = "table")
    }
    retained <- vapply(entries, `[[`, "", "name")
    list(nodes = nodes[names(nodes) %in% c(properties, retained)], meta = entries)
  }

  retained <- retain(template[["results"]], template[["results"]][[".meta"]],
                     properties = c("name", "title", "citation", ".meta"))
  if (anyDuplicated(rendered) || !setequal(rendered, names(pooledTables)))
    stop("Could not bind each pooled table to its native results metadata.", call. = FALSE)

  result <- template[names(template) %in% c("id", "name", "title", "status", "revision", "results")]
  result[["results"]] <- retained$nodes
  introId <- tail(make.unique(c(names(retained$nodes), "poolingIntroduction")), 1L)
  intro <- .jaspPoolingIntro(introId, audit, on_failure, methods)
  result[["results"]][[introId]] <- intro
  introMeta <- list(name = introId, title = intro$title, info = "", type = "htmlNode")
  result[["results"]][[".meta"]] <- c(list(introMeta), as.list(retained$meta))
  .stripJaspPoolingFields(result)
}

.jaspDisplayBindings <- function(table, jobs) {
  source <- table$data
  fields <- table$schema$fields
  columns <- vapply(fields, `[[`, "", "name")
  displays <- Map(.jaspDisplayRecipe, jobs, names(jobs))
  labels <- lapply(displays, function(display) .jaspPoolingNames(display$labels, "display labels"))
  allLabels <- unique(unlist(labels, use.names = FALSE))
  if (!all(allLabels %in% columns))
    stop("A display label is missing from the schema of ", table$name, ".", call. = FALSE)

  select <- function(where, id) {
    if (is.null(where)) return(seq_along(source))
    if (!is.list(where) || length(where) != 2L || !setequal(names(where), c("field", "value")))
      stop("Invalid display row selector for ", id, ".", call. = FALSE)
    field <- .jaspPoolingString(where$field, "display selector field")
    if (length(source) && !all(vapply(source, function(row) field %in% names(row), FALSE)))
      stop("A display row selector uses a missing field ", field, " for ", id, ".", call. = FALSE)
    value <- .jaspPoolingValue(where$value, "display selector value")
    which(vapply(source, function(row) identical(.jaspPoolingValue(row[[field]], field), value), FALSE))
  }

  occupied <- matrix(FALSE, length(source), length(columns), dimnames = list(NULL, columns))
  bindings <- list()
  for (id in names(jobs)) {
    job <- jobs[[id]]
    display <- displays[[id]]
    mainRows <- select(job$declaration$where, id)
    if (!identical(.jaspDisplayKeys(source[mainRows], job$declaration$keys), job$keys))
      stop("Could not bind the pooled rows for ", id, ".", call. = FALSE)
    targets <- list(list(rows = mainRows, cells = display$cells))

    related <- display$related
    if (!is.null(related) && (!is.list(related) || !is.null(names(related))))
      stop("Invalid related display rows for ", id, ".", call. = FALSE)
    for (binding in related) {
      if (!is.list(binding) || length(binding) != 3L || !setequal(names(binding), c("where", "by", "cells")))
        stop("Invalid related display rows for ", id, ".", call. = FALSE)
      by <- .jaspPoolingNames(binding$by, "related row keys", named = TRUE)
      if (!length(by) || !all(by %in% names(job$carry)))
        stop("Invalid related display row keys for ", id, ".", call. = FALSE)
      candidates <- select(binding$where, id)
      keys <- .jaspDisplayKeys(source[candidates], names(by))
      if (anyDuplicated(keys))
        stop("Ambiguous related display rows for ", id, ".", call. = FALSE)
      carry <- job$carry[unname(by)]
      pooledKeys <- vapply(seq_along(mainRows), function(i) {
        .jaspPoolingKey(lapply(carry, `[[`, i))
      }, "")
      targets[[length(targets) + 1L]] <- list(rows = candidates[match(pooledKeys, keys)], cells = binding$cells)
    }

    for (i in seq_along(targets)) {
      target <- targets[[i]]$rows
      cells <- .jaspPoolingNames(targets[[i]]$cells, "display cells", named = TRUE)
      if (!all(cells %in% names(job$columns)) || any(names(cells) %in% allLabels))
        stop("Invalid display cells for ", id, ".", call. = FALSE)
      absent <- setdiff(names(cells), columns)
      if (length(absent))
        stop("Display columns for ", id, " are missing from the schema: ", paste(absent, collapse = ", "), ".", call. = FALSE)
      if (anyNA(target) || anyDuplicated(target) || any(occupied[target, names(cells), drop = FALSE]))
        stop("Could not uniquely bind pooled cells for ", id, ".", call. = FALSE)
      occupied[target, names(cells)] <- TRUE
      targets[[i]]$cells <- cells
    }
    bindings[[id]] <- list(targets = targets, labels = labels[[id]], note = display$note)
  }
  list(bindings = bindings, labels = allLabels)
}

.renderJaspPoolingTable <- function(sources, outputs, pooled, diagnostics = FALSE) {
  table <- sources[[1L]]
  jobs <- lapply(outputs, `[[`, 1L)
  if (any(vapply(jobs, function(job) identical(job$rule, "combinedDesign"), FALSE)))
    table$title <- gettext("Collinearity diagnostics of the combined design")
  layout <- .jaspDisplayBindings(table, jobs)
  table <- .jaspPoolingPlaceholders(table, sources, layout$labels)
  cells <- .jaspRenderPooledCells(table, jobs, pooled, layout$bindings, sources[[1L]]$data)
  threshold <- .jaspRenderThresholds(cells$table, outputs, pooled, layout$bindings)

  table <- threshold$table
  notes <- cells$notes
  if (threshold$incomplete)
    notes <- union(notes, gettext("Threshold percentages use only imputations with a defined diagnostic. NA in a threshold column indicates that none were defined."))
  summaries <- .jaspSummarizeDisplay(sources[[1L]], jobs, pooled, layout$bindings, length(sources), diagnostics)
  footnotes <- c(table$footnotes, lapply(notes, function(note) {
    list(symbol = "<em>Note.</em>", text = .escapeJaspPoolingText(note))
  }))
  if (length(summaries$warnings)) {
    message <- gettextf(paste0("The estimated Monte Carlo error exceeds 10%% of the pooled standard error for %1$s ",
                               "(%2$d retained imputations). More imputations would improve Monte Carlo precision."),
                        paste(summaries$warnings, collapse = ", "), length(sources))
    footnotes[[length(footnotes) + 1L]] <- list(
      symbol = "<em>Warning:</em>", text = .escapeJaspPoolingText(message, preserveEntities = TRUE))
  }
  if (length(footnotes))
    table$footnotes <- footnotes
  list(table = table, methods = cells$methods,
       diagnostics = if (length(summaries$rows)) .jaspDiagnosticsTable(table$title, summaries$rows))
}

.jaspPoolingPlaceholders <- function(table, sources, labels) {
  fields <- table$schema$fields
  columns <- vapply(fields, `[[`, "", "name")
  rowFormat <- c(".isNewGroup", ".isNewSubGroup", ".rowLevel", ".footnotes")
  if (any(vapply(table$data, function(row) identical(row$.miPerFitFootnotes, "true"), FALSE)))
    table <- .clearJaspFootnotes(table)
  blank <- stats::setNames(lapply(fields[!columns %in% labels], function(field) {
    # JASP expects a typed value object in a mixed column, including blanks.
    if (identical(field$type, "mixed")) list(type = "string", value = "") else NULL
  }), columns[!columns %in% labels])
  rows <- lapply(table$data, function(row) c(row[names(row) %in% c(labels, rowFormat)], blank))

  # A dash marks an unpooled number. Cells that were empty in every fit stay blank.
  available <- Reduce(`|`, lapply(sources, function(run) .jaspNumericCellPresence(run$data, fields, columns)))
  available[, columns %in% labels] <- FALSE
  dashCells <- which(available, arr.ind = TRUE)
  for (i in seq_len(nrow(dashCells))) {
    row <- dashCells[i, "row"]
    column <- dashCells[i, "col"]
    dash <- "\u2014"
    value <- if (identical(fields[[column]]$type, "mixed")) list(type = "string", value = dash) else dash
    rows[[row]][columns[column]] <- list(value)
  }
  table$data <- rows
  table
}

.clearJaspFootnotes <- function(table) {
  table$footnotes <- list()
  table$schema$fields <- lapply(table$schema$fields, function(field) {
    field[[".footnotes"]] <- NULL
    field
  })
  table$data <- lapply(table$data, function(row) {
    row[[".footnotes"]] <- NULL
    row
  })
  table
}

.jaspRenderPooledCells <- function(table, jobs, pooled, bindings, source) {
  rows <- table$data
  fields <- table$schema$fields
  columns <- vapply(fields, `[[`, "", "name")
  footnotes <- as.list(table$footnotes)
  failures <- notes <- methods <- character()
  for (id in names(jobs)) {
    values <- pooled[[id]]
    binding <- bindings[[id]]
    if (nrow(values) != length(binding$targets[[1L]]$rows))
      stop("Could not bind the pooled rows for ", id, ".", call. = FALSE)
    failure <- attr(values, "poolingFailure", exact = TRUE)
    rowMethods <- rep("", nrow(values))
    for (target in binding$targets) {
      for (column in names(target$cells)) {
        statistic <- target$cells[[column]]
        result <- values[[statistic]]
        reasons <- if (is.matrix(failure)) failure[, statistic] else failure
        position <- match(column, columns)
        field <- fields[[position]]
        if (identical(field$type, "integer") && is.numeric(result) && any(result != trunc(result), na.rm = TRUE)) {
          field$type <- "number"
          if (!is.null(field$format))
            field$format <- sub("(^|;)dp:0(;|$)", "\\1dp:3\\2", field$format)
          fields[[position]] <- field
        }
        mixed <- identical(field$type, "mixed")
        writable <- !is.na(result)
        if (!is.null(reasons))
          writable <- writable | !is.na(reasons)
        for (i in which(writable)) {
          row <- target$rows[i]
          reason <- if (!is.null(reasons)) reasons[i]
          if (!is.null(reason) && !is.na(reason)) {
            index <- match(reason, failures)
            if (is.na(index)) {
              failures <- c(failures, reason)
              index <- length(footnotes) + 1L
              footnotes[[index]] <- list(symbol = index - 1L, text = .escapeJaspPoolingText(reason))
            } else {
              index <- length(table$footnotes) + index
            }
            marker <- index - 1L # Native references to the table's notes are zero-based.
            value <- if (mixed) list(type = "string", value = "NA") else "NA"
          } else {
            if (!nzchar(rowMethods[i]))
              rowMethods[i] <- .jaspPoolingMethod(jobs[[id]], values, i)
            marker <- .jaspPoolingLegend[[rowMethods[i]]]$symbol
            value <- .jaspNativeInfinity(result[[i]])
            if (mixed) {
              cell <- source[[row]][[column]]
              if (!is.list(cell)) cell <- list(type = if (is.numeric(value)) "number" else "string")
              value <- c(cell[names(cell) %in% c("type", "format")], list(value = value))
            }
          }
          rows[[row]][column] <- list(value)
          existing <- rows[[row]][[".footnotes"]][[column]]
          rows[[row]][[".footnotes"]][[column]] <- c(as.list(existing), list(marker))
        }
      }
    }
    if (any(nzchar(rowMethods)) && !is.null(binding$note))
      notes <- union(notes, binding$note)
    methods <- union(methods, rowMethods[nzchar(rowMethods)])
  }
  table$schema$fields <- fields
  table$data <- rows
  if (length(footnotes))
    table$footnotes <- footnotes
  list(table = table, methods = methods, notes = notes)
}

.jaspRenderThresholds <- function(table, outputs, pooled, bindings) {
  fields <- table$schema$fields
  rows <- table$data
  incomplete <- FALSE
  for (id in names(outputs)) {
    values <- pooled[[id]]
    rate <- attr(values, "thresholdColumn", exact = TRUE)
    if (is.null(rate)) next
    column <- outputs[[id]][[1L]]$declaration$inputs[["estimate"]]
    columns <- vapply(fields, `[[`, "", "name")
    position <- match(column, columns)
    if (is.na(position)) next
    extra <- fields[[position]]
    extra$name <- tail(make.unique(c(columns, paste0(column, "_threshold"))), 1L)
    title <- if (is.null(extra$title) || !nzchar(extra$title)) column else extra$title
    label <- .jaspThresholdLabel(lapply(outputs[[id]], `[[`, "threshold"))
    extra$title <- paste0(title, " (", label, ")")
    extra$type <- "number"
    extra$format <- "pc"
    extra$combine <- NULL
    extra[[".footnotes"]] <- NULL
    fields <- append(fields, list(extra), after = position)
    target <- bindings[[id]]$targets[[1L]]$rows
    for (i in seq_along(target)) {
      value <- values[[rate]][i]
      rows[[target[i]]][[extra$name]] <- if (is.na(value)) "NA" else value
    }
    incomplete <- incomplete || isTRUE(attr(values, "thresholdIncomplete", exact = TRUE))
  }
  table$schema$fields <- fields
  table$data <- rows
  list(table = table, incomplete = incomplete)
}

.jaspSummarizeDisplay <- function(table, jobs, pooled, bindings, m, diagnostics) {
  rows <- list()
  warnings <- character()
  fields <- table$schema$fields
  columns <- vapply(fields, `[[`, "", "name")
  for (id in names(jobs)) {
    job <- jobs[[id]]
    scalar <- job$rule %in% c("rubinScalar", "sampleMean")
    if (!diagnostics && !scalar) next
    binding <- bindings[[id]]
    main <- binding$targets[[1L]]
    if (!length(main$cells)) next
    values <- pooled[[id]]
    details <- attr(values, "diagnostics", exact = TRUE)
    titles <- vapply(fields[match(names(main$cells), columns)], function(field) {
      if (is.null(field$title) || !nzchar(field$title)) .escapeJaspPoolingText(field$name) else field$title
    }, "")
    statistics <- job$columns[main$cells]
    quantity <- switch(job$rule,
      sampleMean =, rubinScalar = if ("estimate" %in% statistics) titles[match("estimate", statistics)] else titles[1L],
      jointZero =, likelihoodD2 = if ("F" %in% statistics) titles[match("F", statistics)] else .escapeJaspPoolingText(id),
      paste(titles, collapse = " / ")
    )
    for (i in seq_along(main$rows)) {
      if (all(is.na(values[i, unname(main$cells), drop = FALSE]))) next
      labels <- lapply(table$data[[main$rows[i]]][binding$labels], function(value) {
        if (is.list(value)) value$value else value
      })
      labels <- unlist(labels, use.names = FALSE)
      if (all(c("termId", "name") %in% names(values)) && !nzchar(values$name[i]))
        labels <- c(labels, values$termId[i])
      label <- paste(labels[nzchar(labels)], collapse = " / ")
      if (!nzchar(label)) label <- id
      d <- details[[i]]
      if (scalar && isTRUE(d$mcseRatio > 0.10))
        warnings <- c(warnings, sprintf("%s (%.1f%%)", label, 100 * d$mcseRatio))
      if (diagnostics) {
        method <- .jaspPoolingMethod(job, values, i)
        method <- switch(method, meanPoint = "Arithmetic mean", rmsPoint = "Root mean square",
                         commonValue = "Common value", fisherZ = "Fisher z", combinedDesign = "Combined design",
                         coefficientCovariance = "Total covariance", method)
        rows[[length(rows) + 1L]] <- c(
          list(label = .escapeJaspPoolingText(label, preserveEntities = TRUE), quantity = quantity, method = method, m = m),
          lapply(d, .jaspNativeInfinity))
      }
    }
  }
  list(rows = rows, warnings = warnings)
}

.jaspThresholdLabel <- function(bounds) {
  boundLabel <- function(x) {
    limits <- unique(range(x))
    label <- paste(format(limits, digits = 8, trim = TRUE), collapse = "\u2013")
    if (length(limits) == 1L) label else gettextf("%s across fits", label)
  }
  lower <- vapply(bounds, `[[`, 0, 1L)
  if (length(bounds[[1L]]) == 1L) return(paste(">", boundLabel(lower)))
  upper <- vapply(bounds, `[[`, 0, 2L)
  if (all(lower == -upper)) return(paste("|x| >", boundLabel(upper)))
  gettextf("outside [%1$s, %2$s]", boundLabel(lower), boundLabel(upper))
}

.jaspDiagnosticsTable <- function(title, rows) {
  field <- function(name, title, type = "string") list(name = name, title = title, type = type)
  fields <- list(field("label", "Row"), field("quantity", "Quantity"), field("method", "Pooling rule"),
                 field("m", "Imputations", "integer"))
  groups <- list("Rubin pooling" = c(within = "Within variance", between = "Between variance",
                  total = "Total variance", dfcom = "Complete-data df", df = "Pooled df", riv = "RIV",
                  lambda = "Lambda", fmi = "FMI", mcse = "MC error", mcseRatio = "MC error / SE"),
                 "D1 pooling" = c(restrictions = "Restrictions", jointRiv = "Joint RIV", denominatorDf = "Denominator df"),
                 "D2 likelihood" = c(d2Restrictions = "Restrictions", d2Riv = "RIV", d2Df = "Denominator df"))
  used <- unique(unlist(lapply(rows, names), use.names = FALSE))
  for (group in names(groups)) {
    labels <- groups[[group]]
    for (key in intersect(names(labels), used))
      fields[[length(fields) + 1L]] <- c(field(key, labels[[key]], "number"), overTitle = group, format = "sf:4")
  }
  list(title = paste(title, "— Pooling diagnostics"), status = "complete",
       schema = list(fields = fields), data = rows, casesAcrossColumns = FALSE)
}

.jaspNumericCellPresence <- function(rows, fields, columns) {
  present <- lapply(rows, function(row) {
    vapply(seq_along(fields), function(i) {
      type <- fields[[i]]$type
      value <- row[[columns[i]]]
      if (identical(type, "mixed") && is.list(value)) {
        type <- value$type
        value <- value$value
      }
      if (is.character(value))
        value <- suppressWarnings(as.numeric(value))
      isTRUE(type %in% c("number", "integer", "pvalue")) &&
        is.numeric(value) && length(value) == 1L && is.finite(value)
    }, FALSE)
  })
  matrix(as.logical(unlist(present, use.names = FALSE)), nrow = length(rows), ncol = length(fields), byrow = TRUE)
}

.jaspPoolingLegend <- list(
  previousDifference = list(symbol = "&thinsp;<sup>Δ</sup>", label = "Difference between pooled model values"),
  combinedDesign = list(symbol = "&thinsp;<sup>G</sup>", label = "Decomposition of the average normalized design cross-product"),
  D1 = list(symbol = "\u2020", label = "D1 pooled Wald test"),
  D2 = list(symbol = "\u2021", label = "D2 pooled likelihood-ratio statistics"),
  Rubin = list(symbol = "&thinsp;<sup>R</sup>",
               label = "Rubin's rules with Barnard-Rubin degrees of freedom (one-df F tests, when present, use the squared pooled t)"),
  fisherZ = list(symbol = "&thinsp;<sup>z</sup>", label = "Fisher z pooling"),
  meanPoint = list(symbol = "&thinsp;<sup>M</sup>", label = "Arithmetic mean of completed-data values"),
  rmsPoint = list(symbol = "&thinsp;<sup>V</sup>", label = "Root mean square across imputations"),
  commonValue = list(symbol = "&thinsp;<sup>C</sup>", label = "Common value across all imputations"),
  coefficientCovariance = list(symbol = "&thinsp;<sup>Vβ</sup>", label = "Total coefficient covariance under Rubin's rules")
)

.jaspPoolingMethod <- function(job, values, row) {
  # A display can rename or omit the method column. The joint rule still
  # identifies Rubin for one restriction and D1 for multiple restrictions.
  methodColumn <- names(job$columns)[job$columns == "method"]
  method <- if (length(methodColumn)) values[[methodColumn[1L]]][row] else switch(job$rule,
    jointZero = if (length(job$rows[[row]]$termIds) == 1L) "Rubin" else "D1",
    likelihoodD2 = "D2",
    correlationPoint = if (identical(job$rows[[row]]$scale, "magnitude")) "rmsPoint" else "fisherZ",
    sampleMean =, rubinScalar = "Rubin",
    fisherR2 = "fisherZ",
    adjustedFisherR2 = "fisherZ",
    job$rule
  )
  if (!method %in% names(.jaspPoolingLegend))
    stop("Unknown pooling method for display: ", method, ".", call. = FALSE)
  method
}

.escapeJaspPoolingText <- function(text, preserveEntities = FALSE) {
  # Native labels have already been escaped by jaspBase.
  if (preserveEntities)
    text <- gsub("&(?!amp;|lt;|gt;|quot;|apos;|#39;)", "&amp;", text, perl = TRUE)
  else
    text <- gsub("&", "&amp;", text, fixed = TRUE)
  text <- gsub("<", "&lt;", text, fixed = TRUE)
  gsub(">", "&gt;", text, fixed = TRUE)
}

.jaspNativeInfinity <- function(value) {
  # Match jaspBase's JSON representation and keep the numerical output untouched.
  if (is.numeric(value) && is.infinite(value))
    return(if (value < 0) "-\u221e" else "\u221e")
  value
}

.jaspPoolingIntro <- function(id, audit, on_failure, methods) {
  markers <- .jaspPoolingLegend[intersect(names(.jaspPoolingLegend), methods)]
  applied <- vapply(markers, function(method) {
    paste0("<li>", method$symbol, " ", method$label, "</li>")
  }, "")
  count <- sum(audit$retained)
  if (on_failure == "drop") count <- paste(count, "of", nrow(audit))
  excluded <- audit[!audit$retained, , drop = FALSE]
  details <- if (nrow(excluded)) paste0(
    "<p>Excluded imputations</p><ul>",
    paste0("<li>Imputation ", excluded$imputation, ": ", .escapeJaspPoolingText(excluded$reason), "</li>", collapse = ""),
    "</ul>"
  )
  text <- paste0(
    "<p>Pooled results based on ", count, " imputations.</p>", details,
    if (length(applied)) paste0("<p>Pooling rules</p><ul>", paste0(applied, collapse = ""), "</ul>"),
    "<p>This report includes tables with pooling annotations. An em dash marks a numerical result without a pooled value.</p>"
  )
  # The native htmlNode view uses this title to suppress its toolbar.
  list(name = id, title = "hide me", rawtext = text, text = text, class = "", maxWidth = "15cm", elementType = "")
}

.jaspDisplayKeys <- function(rows, fields) {
  vapply(rows, function(row) {
    .jaspPoolingKey(lapply(fields, function(field) .jaspPoolingValue(row[[field]], field)))
  }, "", USE.NAMES = FALSE)
}

.stripJaspPoolingFields <- function(value) {
  if (!is.list(value)) return(value)
  if (!is.null(names(value)))
    value <- value[!grepl("^\\.mi", names(value))]
  lapply(value, .stripJaspPoolingFields)
}
