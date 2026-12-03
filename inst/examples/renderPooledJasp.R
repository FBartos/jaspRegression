# Exercise the native bindings on the reference layout, without fitting models
# or pooling synthetic statistics. NA placeholders keep every numeric cell empty.
.validateJaspDisplay <- function(source, jobs) {
  outputs <- lapply(jobs, list)
  .jaspReportConfidenceLevel(list(list(outputs = outputs)), NULL)
  values <- lapply(jobs, function(job) {
    columns <- lapply(job$columns, function(stat) rep(NA_real_, length(job$keys)))
    as.data.frame(c(job$carry, columns), optional = TRUE)
  })
  .renderJaspPoolingTable(list(source), outputs, values)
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

.renderJaspPoolingTable <- function(sources, outputs, pooled, diagnostics = FALSE) {
  table <- sources[[1L]]
  jobs <- lapply(outputs, `[[`, 1L)
  if (any(vapply(jobs, function(job) identical(job$rule, "combinedDesign"), FALSE)))
    table$title <- gettext("Collinearity diagnostics of the combined design")
  displays <- lapply(jobs, function(job) job$declaration$display)

  # Start from the original labels, groups and column formats.
  source <- table[["data"]]
  fields <- table[["schema"]][["fields"]]
  columns <- vapply(fields, `[[`, "", "name")
  labels <- unique(unlist(lapply(displays[names(jobs)], function(display) {
    .jaspPoolingNames(display$labels, "display labels")
  }), use.names = FALSE))
  if (!all(labels %in% columns))
    stop("A display label is missing from the schema of ", table$name, ".", call. = FALSE)

  rowFormat <- c(".isNewGroup", ".isNewSubGroup", ".rowLevel", ".footnotes")
  if (any(vapply(source, function(row) identical(row$.miPerFitFootnotes, "true"), FALSE))) {
    table$footnotes <- list()
    rowFormat <- setdiff(rowFormat, ".footnotes")
  }
  blank <- stats::setNames(lapply(fields[!columns %in% labels], function(field) {
    # JASP expects a typed value object in a mixed column, including blanks.
    if (identical(field$type, "mixed")) list(type = "string", value = "") else NULL
  }), columns[!columns %in% labels])
  rows <- lapply(source, function(row) c(row[names(row) %in% c(labels, rowFormat)], blank))
  written <- matrix(FALSE, length(rows), length(columns), dimnames = list(NULL, columns))
  failed <- written
  failures <- character()
  cellMethods <- matrix("", length(rows), length(columns), dimnames = list(NULL, columns))
  available <- Reduce(`|`, lapply(sources, function(run)
    .jaspNumericCellPresence(run$data, fields, columns)))
  fractional <- rep(FALSE, length(fields))
  names(fractional) <- columns
  tableNotes <- character()
  diagnosticRows <- list()
  precisionWarnings <- character()
  thresholdFields <- list()

  select <- function(where, data = source) {
    if (is.null(where)) return(seq_along(data))
    if (!is.list(where) || length(where) != 2L || !setequal(names(where), c("field", "value")))
      stop("Invalid display row selector for ", table$name, ".", call. = FALSE)
    field <- .jaspPoolingString(where$field, "display selector field")
    value <- .jaspPoolingValue(where$value, "display selector value")
    which(vapply(data, function(row) identical(.jaspPoolingValue(row[[field]], field), value), FALSE))
  }

  writeCells <- function(target, mapping, values, id) {
    mapping <- .jaspPoolingNames(mapping, "display cells", named = TRUE)
    if (!all(mapping %in% names(jobs[[id]]$columns)) || any(names(mapping) %in% labels))
      stop("Invalid display cells for ", id, ".", call. = FALSE)
    mapping <- mapping[names(mapping) %in% columns]
    if (anyNA(target) || anyDuplicated(target) || any(written[target, names(mapping), drop = FALSE]))
      stop("Could not uniquely bind pooled cells for ", id, ".", call. = FALSE)

    wrote <- FALSE
    reason <- attr(values, "poolingFailure", exact = TRUE)
    for (column in names(mapping)) {
      cellReasons <- if (is.matrix(reason)) reason[, mapping[[column]]] else reason
      valuesToWrite <- values[[mapping[[column]]]]
      field <- fields[[match(column, columns)]]
      fractional[[column]] <<- fractional[[column]] ||
        (is.numeric(valuesToWrite) && any(valuesToWrite != trunc(valuesToWrite), na.rm = TRUE))
      for (i in seq_along(target)) {
        value <- valuesToWrite[[i]]
        if (!is.null(cellReasons) && !is.na(cellReasons[i])) {
          row <- target[i]
          failures <<- union(failures, cellReasons[i])
          # Native cell footnote references are zero-based indices.
          index <- length(table$footnotes) + match(cellReasons[i], failures) - 1L
          notes <- rows[[row]][[".footnotes"]][[column]]
          rows[[row]][[".footnotes"]][[column]] <<- c(as.list(notes), list(index))
          rows[[row]][[column]] <<- if (identical(field$type, "mixed")) list(type = "string", value = "NA") else "NA"
          failed[row, column] <<- TRUE
          next
        }
        if (is.na(value)) next
        cellMethods[target[i], column] <<- .jaspPoolingMethod(jobs[[id]], values, i)
        if (identical(field$type, "mixed")) {
          layout <- source[[target[i]]][[column]]
          if (!is.list(layout)) layout <- list(type = if (is.numeric(value)) "number" else "string")
          value <- c(layout[names(layout) %in% c("type", "format")], list(value = value))
        }
        rows[[target[i]]][column] <<- list(value)
        wrote <- TRUE
      }
    }
    written[target, names(mapping)] <<- TRUE
    wrote
  }

  # Write each statistic to its row and any related rows (such as residual df).
  for (id in names(jobs)) {
    job <- jobs[[id]]
    values <- pooled[[id]]
    display <- displays[[id]]
    mainRows <- select(job$declaration$where)
    keys <- .jaspDisplayKeys(source[mainRows], job$declaration$keys)
    if (nrow(values) != length(keys) || !identical(keys, job$keys))
      stop("Could not bind the pooled rows for ", id, ".", call. = FALSE)
    wrote <- writeCells(mainRows, display$cells, values, id)
    rate <- attr(values, "thresholdColumn", exact = TRUE)
    sourceName <- if (!is.null(rate)) job$declaration$inputs[["estimate"]]
    if (!is.null(rate) && sourceName %in% columns) {
      extra <- fields[[match(sourceName, columns)]]
      extra$name <- tail(make.unique(c(columns, names(thresholdFields), paste0(sourceName, "_threshold"))), 1L)
      bounds <- lapply(outputs[[id]], `[[`, "threshold")
      title <- if (is.null(extra$title) || !nzchar(extra$title)) sourceName else extra$title
      extra$title <- paste0(title, " (", .jaspThresholdLabel(bounds), ")")
      extra$type <- "number"
      extra$format <- "pc"
      extra$combine <- NULL
      extra[[".footnotes"]] <- NULL
      thresholdFields[[extra$name]] <- list(after = sourceName, field = extra)
      for (i in seq_along(mainRows)) {
        value <- values[[rate]][i]
        rows[[mainRows[i]]][[extra$name]] <- if (is.na(value)) "NA" else value
      }
      if (isTRUE(attr(values, "thresholdIncomplete")))
        tableNotes <- union(tableNotes, gettext("Threshold percentages use only imputations with a defined diagnostic. NA indicates that none were defined."))
    }

    related <- display$related
    if (!is.null(related) && (!is.list(related) || !is.null(names(related))))
      stop("Invalid related display rows for ", id, ".", call. = FALSE)
    for (binding in related) {
      if (!is.list(binding) || length(binding) != 3L || !setequal(names(binding), c("where", "by", "cells")))
        stop("Invalid related display rows for ", id, ".", call. = FALSE)
      by <- .jaspPoolingNames(binding$by, "related row keys", named = TRUE)
      if (!length(by) || !all(by %in% names(job$carry)))
        stop("Invalid related display row keys for ", id, ".", call. = FALSE)
      candidates <- select(binding$where)
      keys <- .jaspDisplayKeys(source[candidates], names(by))
      if (anyDuplicated(keys))
        stop("Ambiguous related display rows for ", id, ".", call. = FALSE)
      pooledKeys <- vapply(seq_len(nrow(values)), function(i) {
        .jaspPoolingKey(as.list(values[i, unname(by), drop = FALSE]))
      }, "")
      wrote <- writeCells(candidates[match(pooledKeys, keys)], binding$cells, values, id) || wrote
    }
    if (wrote && !is.null(display$note))
      tableNotes <- union(tableNotes, display$note)

    # Report diagnostics for the quantities actually displayed in this table.
    scalar <- job$rule %in% c("rubinScalar", "sampleMean")
    if (!wrote || (!diagnostics && !scalar)) next
    cells <- .jaspPoolingNames(display$cells, "display cells", named = TRUE)
    visible <- cells[names(cells) %in% columns]
    if (!length(visible)) next
    titles <- vapply(fields[match(names(visible), columns)], function(f)
      if (is.null(f$title) || !nzchar(f$title)) f$name else f$title, "")
    quantity <- switch(job$rule, sampleMean =, rubinScalar = titles[1L],
                       jointZero =, likelihoodD2 = if ("F" %in% job$columns[visible]) titles[match("F", job$columns[visible])] else id,
                       paste(titles, collapse = " / "))
    details <- attr(values, "diagnostics", exact = TRUE)
    for (i in seq_along(mainRows)) {
      if (all(is.na(values[i, unname(visible), drop = FALSE]))) next
      rowLabels <- unlist(source[[mainRows[i]]][unlist(display$labels)], use.names = FALSE)
      label <- paste(rowLabels[nzchar(rowLabels)], collapse = " / ")
      if ("termId" %in% names(values) && "name" %in% names(values) && !nzchar(values$name[i]))
        label <- paste(label, values$termId[i], sep = " / ")
      d <- details[[i]]
      if (scalar && !is.null(d) && d$mcseRatio > 0.10)
        precisionWarnings <- c(precisionWarnings, sprintf("%s (%.1f%%)", label, 100 * d$mcseRatio))
      if (diagnostics) {
        method <- .jaspPoolingMethod(job, values, i)
        method <- switch(method, meanPoint = "Arithmetic mean", rmsPoint = "Root mean square",
                         commonValue = "Common value", fisherZ = "Fisher z", combinedDesign = "Combined design",
                         coefficientCovariance = "Total covariance", method)
        diagnosticRows[[length(diagnosticRows) + 1L]] <- c(
          list(label = label, quantity = quantity, method = method, m = length(sources)), d)
      }
    }
  }

  # Format pooled numbers and distinguish unavailable values from structural blanks.
  for (i in which(fractional)) {
    if (identical(fields[[i]]$type, "integer")) {
      fields[[i]]$type <- "number"
      if (!is.null(fields[[i]]$format))
        fields[[i]]$format <- sub("(^|;)dp:0(;|$)", "\\1dp:3\\2", fields[[i]]$format)
    }
  }

  missing <- available & !nzchar(cellMethods) & !failed
  missing[, columns %in% labels] <- FALSE
  dashCells <- which(missing, arr.ind = TRUE)
  for (i in seq_len(nrow(dashCells))) {
    row <- dashCells[i, "row"]
    col <- dashCells[i, "col"]
    dash <- "\u2014"
    value <- if (identical(fields[[col]]$type, "mixed")) list(type = "string", value = dash) else dash
    rows[[row]][columns[col]] <- list(value)
  }

  # Attach the method markers and table-specific notes.
  methods <- intersect(names(.jaspPoolingLegend), as.vector(cellMethods))
  footnotes <- as.list(table[["footnotes"]])
  for (reason in failures)
    footnotes[[length(footnotes) + 1L]] <- list(symbol = length(footnotes), text = .escapeJaspPoolingText(reason))
  for (method in methods) {
    # JASP accepts a literal cell marker alongside indices into the table's own notes.
    symbol <- .jaspPoolingLegend[[method]]$symbol
    cells <- which(cellMethods == method, arr.ind = TRUE)
    for (i in seq_len(nrow(cells))) {
      row <- cells[i, "row"]
      col <- columns[cells[i, "col"]]
      notes <- rows[[row]][[".footnotes"]]
      notes[[col]] <- c(as.list(notes[[col]]), list(symbol))
      rows[[row]][[".footnotes"]] <- notes
    }
  }
  footnotes <- c(footnotes, lapply(tableNotes, function(note) {
    list(symbol = "<em>Note.</em>", text = .escapeJaspPoolingText(note))
  }))
  if (length(precisionWarnings)) {
    message <- paste0("The estimated Monte Carlo error exceeds 10% of the pooled standard error for ",
                      paste(precisionWarnings, collapse = ", "), " (", length(sources),
                      " retained imputations). More imputations would improve Monte Carlo precision.")
    footnotes[[length(footnotes) + 1L]] <- list(symbol = "<em>Warning:</em>", text = .escapeJaspPoolingText(message))
  }
  for (extra in thresholdFields) {
    position <- match(extra$after, vapply(fields, `[[`, "", "name"))
    fields <- append(fields, list(extra$field), after = position)
  }
  table[["schema"]][["fields"]] <- fields
  table[["data"]] <- rows
  if (length(footnotes))
    table[["footnotes"]] <- footnotes
  list(table = table, methods = methods,
       diagnostics = if (length(diagnosticRows)) .jaspDiagnosticsTable(table$title, diagnosticRows))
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
  D3 = list(symbol = "\u00a7", label = "D3 pooled likelihood-ratio test"),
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
    sampleMean =, rubinScalar = "Rubin",
    fisherR2 = "fisherZ",
    adjustedFisherR2 = "fisherZ",
    job$rule
  )
  if (!method %in% names(.jaspPoolingLegend))
    stop("Unknown pooling method for display: ", method, ".", call. = FALSE)
  method
}

.escapeJaspPoolingText <- function(text) {
  text <- gsub("&", "&amp;", text, fixed = TRUE)
  text <- gsub("<", "&lt;", text, fixed = TRUE)
  gsub(">", "&gt;", text, fixed = TRUE)
}

.jaspPoolingIntro <- function(id, audit, on_failure, methods) {
  legendItems <- function(methods, suffix = "") {
    paste0(vapply(.jaspPoolingLegend[methods], function(method) {
      paste0("<li>", method$symbol, " ", method$label, suffix, "</li>")
    }, ""), collapse = "")
  }
  applied <- legendItems(intersect(names(.jaspPoolingLegend), methods))
  unused <- setdiff(c("D1", "D2", "D3"), methods)
  count <- sum(audit$retained)
  if (on_failure == "drop") count <- paste(count, "of", nrow(audit))
  excluded <- audit[!audit$retained, , drop = FALSE]
  details <- if (nrow(excluded)) paste0(
    "<p>Excluded imputations</p><ul>",
    paste0("<li>", excluded$imputation, ": ", .escapeJaspPoolingText(excluded$reason), "</li>", collapse = ""),
    "</ul>"
  )
  text <- paste0(
    "<p>Pooled results based on ", count, " imputations.</p>", details,
    "<p>The following pooling rules were applied</p><ul>", applied, "</ul>",
    if (length(unused)) paste0("<p>Unused joint-test markers</p><ul>", legendItems(unused, " (unused)"), "</ul>"),
    "<p>An em dash marks a numerical result without a pooled value.</p>"
  )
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
