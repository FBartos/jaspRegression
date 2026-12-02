# Source poolJaspResults.R before calling this function. The returned JASP
# analysis envelope can be passed directly to jaspTools::view().
# A display recipe maps visible fields to pooled output columns. Its optional
# related bindings use carried output columns to locate other rows in the table.
poolJaspAnalysis <- function(results, conf.level = NULL) {
  if (!is.list(results) || length(results) < 2L)
    stop("Supply at least two completed JASP analyses.", call. = FALSE)

  template <- results[[1L]]
  jobs <- tryCatch({
    if (is.character(template) && length(template) == 1L)
      template <- jsonlite::fromJSON(template, simplifyVector = FALSE)
    .readJaspPoolingJobs(template)
  }, error = function(e) stop("Imputation 1: ", conditionMessage(e), call. = FALSE))

  displays <- lapply(names(jobs), function(id) {
    job <- jobs[[id]]
    display <- job$declaration$display
    if (job$declaration$version != 3L || !is.list(display) || anyDuplicated(names(display)) ||
        !all(names(display) %in% c("labels", "cells", "related", "confLevel", "note")))
      stop("Expected a native display recipe for ", id, ".", call. = FALSE)
    if (!is.null(display$note))
      .jaspPoolingString(display$note, "display note")
    display
  }) |> stats::setNames(names(jobs))

  levels <- unique(Filter(Negate(is.null), lapply(displays, `[[`, "confLevel")))
  if (length(levels) > 1L)
    stop("The native tables request different confidence levels.", call. = FALSE)
  if (is.null(conf.level))
    conf.level <- if (length(levels)) levels[[1L]] else 0.95
  if (length(levels) && !isTRUE(all.equal(conf.level, levels[[1L]])))
    stop("Use the native table's confidence level or omit conf.level.", call. = FALSE)

  results[[1L]] <- template
  pooled <- poolJaspResults(results, conf.level = conf.level)
  sourceNames <- vapply(jobs, function(job) job$declaration$table, "")
  otherTables <- lapply(results[-1L], function(run) {
    if (is.character(run))
      run <- jsonlite::fromJSON(run, simplifyVector = FALSE)
    tables <- Filter(function(node) !is.null(node[["schema"]]) && isTRUE(node[["name"]] %in% sourceNames),
                     .jaspPoolingNodes(run[["results"]], "collection"))
    stats::setNames(tables, vapply(tables, `[[`, "", "name"))
  })
  .renderJaspPooling(template, jobs, displays, pooled, otherTables)
}

.renderJaspPooling <- function(template, jobs, displays, pooled, otherTables) {
  byTable <- split(names(jobs), vapply(jobs, function(job) job$declaration$table, ""))
  rendered <- methods <- character()

  retain <- function(nodes, metadata, properties = character()) {
    keep <- logical(length(metadata))
    for (i in seq_along(metadata)) {
      entry <- metadata[[i]]
      name <- entry[["name"]]
      node <- nodes[[name]]
      if (is.null(node)) next
      if (identical(entry[["type"]], "table") && name %in% names(byTable)) {
        otherRows <- lapply(otherTables, function(tables) tables[[name]][["data"]])
        table <- .renderJaspPoolingTable(node, jobs[byTable[[name]]], displays, pooled, otherRows)
        nodes[[name]] <- table$table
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
    retained <- vapply(metadata[keep], `[[`, "", "name")
    list(nodes = nodes[names(nodes) %in% c(properties, retained)], meta = metadata[keep])
  }

  retained <- retain(template[["results"]], template[["results"]][[".meta"]],
                     properties = c("name", "title", "citation", ".meta"))
  if (anyDuplicated(rendered) || !setequal(rendered, names(byTable)))
    stop("Could not bind each pooled table to its native results metadata.", call. = FALSE)

  result <- template[names(template) %in% c("id", "name", "title", "status", "revision", "results")]
  result[["results"]] <- retained$nodes
  introId <- tail(make.unique(c(names(retained$nodes), "poolingIntroduction")), 1L)
  intro <- .jaspPoolingIntro(introId, length(otherTables) + 1L, methods)
  result[["results"]][[introId]] <- intro
  introMeta <- list(name = introId, title = intro$title, info = "", type = "htmlNode")
  result[["results"]][[".meta"]] <- c(list(introMeta), as.list(retained$meta))
  .stripJaspPoolingFields(result)
}

.renderJaspPoolingTable <- function(table, jobs, displays, pooled, otherRows) {
  source <- table[["data"]]
  fields <- table[["schema"]][["fields"]]
  columns <- vapply(fields, `[[`, "", "name")
  labels <- unique(unlist(lapply(displays[names(jobs)], function(display) {
    .jaspPoolingNames(display$labels, "display labels")
  }), use.names = FALSE))
  if (!all(labels %in% columns))
    stop("A display label is missing from the schema of ", table$name, ".", call. = FALSE)

  rowFormat <- c(".isNewGroup", ".isNewSubGroup", ".rowLevel", ".footnotes")
  blank <- stats::setNames(lapply(fields[!columns %in% labels], function(field) {
    # JASP expects a typed value object in a mixed column, including blanks.
    if (identical(field$type, "mixed")) list(type = "string", value = "") else NULL
  }), columns[!columns %in% labels])
  rows <- lapply(source, function(row) c(row[names(row) %in% c(labels, rowFormat)], blank))
  written <- matrix(FALSE, length(rows), length(columns), dimnames = list(NULL, columns))
  cellMethods <- matrix("", length(rows), length(columns), dimnames = list(NULL, columns))
  populated <- lapply(c(list(source), otherRows), .jaspNumericCellPresence, fields = fields, columns = columns)
  available <- populated[[1L]]
  fractional <- rep(FALSE, length(fields))
  names(fractional) <- columns
  tableNotes <- character()

  select <- function(where, data = source) {
    if (is.null(where)) return(seq_along(data))
    if (!is.list(where) || length(where) != 2L || !setequal(names(where), c("field", "value")))
      stop("Invalid display row selector for ", table$name, ".", call. = FALSE)
    field <- .jaspPoolingString(where$field, "display selector field")
    value <- .jaspPoolingValue(where$value, "display selector value")
    which(vapply(data, function(row) identical(.jaspPoolingValue(row[[field]], field), value), FALSE))
  }

  observe <- function(candidates, keys, where, optional = FALSE) {
    if (!length(candidates) || !length(keys)) return(invisible(NULL))
    rowKeys <- function(data) {
      if (!optional) return(.jaspDisplayKeys(data, keys))
      # Labels can identify additional rows that are outside a recipe's selector.
      vapply(data, function(row) tryCatch(.jaspDisplayKeys(list(row), keys),
                                         error = function(e) NA_character_), "")
    }
    sourceKeys <- rowKeys(source[candidates])
    for (i in seq_along(otherRows)) {
      positions <- select(where, otherRows[[i]])
      otherKeys <- rowKeys(otherRows[[i]][positions])
      valid <- !is.na(otherKeys) & !duplicated(otherKeys) & !duplicated(otherKeys, fromLast = TRUE)
      matches <- match(sourceKeys, otherKeys[valid])
      keep <- !is.na(sourceKeys) & !duplicated(sourceKeys) & !duplicated(sourceKeys, fromLast = TRUE) & !is.na(matches)
      from <- candidates[keep]
      to <- positions[valid][matches[keep]]
      available[from, ] <<- available[from, , drop = FALSE] | populated[[i + 1L]][to, , drop = FALSE]
    }
  }

  writeCells <- function(target, mapping, values, id) {
    mapping <- .jaspPoolingNames(mapping, "display cells", named = TRUE)
    if (!all(mapping %in% names(jobs[[id]]$columns)) || any(names(mapping) %in% labels))
      stop("Invalid display cells for ", id, ".", call. = FALSE)
    mapping <- mapping[names(mapping) %in% columns]
    if (anyNA(target) || anyDuplicated(target) || any(written[target, names(mapping), drop = FALSE]))
      stop("Could not uniquely bind pooled cells for ", id, ".", call. = FALSE)

    wrote <- FALSE
    for (column in names(mapping)) {
      valuesToWrite <- values[[mapping[[column]]]]
      field <- fields[[match(column, columns)]]
      fractional[[column]] <<- fractional[[column]] ||
        (is.numeric(valuesToWrite) && any(valuesToWrite != trunc(valuesToWrite), na.rm = TRUE))
      for (i in seq_along(target)) {
        value <- valuesToWrite[[i]]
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

  for (id in names(jobs)) {
    job <- jobs[[id]]
    values <- pooled[[id]]
    display <- displays[[id]]
    candidates <- select(job$declaration$where)
    keys <- .jaspDisplayKeys(source[candidates], job$declaration$keys)
    if (nrow(values) != length(keys) || anyDuplicated(keys))
      stop("Could not bind the pooled rows for ", id, ".", call. = FALSE)
    wrote <- writeCells(candidates[match(job$keys, keys)], display$cells, values, id)
    observe(candidates, job$declaration$keys, job$declaration$where)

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
      observe(candidates, names(by), binding$where)
    }
    if (wrote && !is.null(display$note))
      tableNotes <- union(tableNotes, display$note)
  }

  for (i in which(fractional)) {
    if (identical(fields[[i]]$type, "integer")) {
      fields[[i]]$type <- "number"
      if (!is.null(fields[[i]]$format))
        fields[[i]]$format <- sub("(^|;)dp:0(;|$)", "\\1dp:3\\2", fields[[i]]$format)
    }
  }
  observe(seq_along(source), labels, NULL, optional = TRUE)
  missing <- available & !nzchar(cellMethods)
  missing[, columns %in% labels] <- FALSE
  dashCells <- which(missing, arr.ind = TRUE)
  for (i in seq_len(nrow(dashCells))) {
    row <- dashCells[i, "row"]
    col <- dashCells[i, "col"]
    dash <- "\u2014"
    value <- if (identical(fields[[col]]$type, "mixed")) list(type = "string", value = dash) else dash
    rows[[row]][columns[col]] <- list(value)
  }

  methods <- intersect(names(.jaspPoolingLegend), as.vector(cellMethods))
  footnotes <- as.list(table[["footnotes"]])
  for (method in methods) {
    index <- length(footnotes)
    legend <- .jaspPoolingLegend[[method]]
    footnotes[[index + 1L]] <- list(symbol = legend$symbol, text = legend$label)
    cells <- which(cellMethods == method, arr.ind = TRUE)
    for (i in seq_len(nrow(cells))) {
      row <- cells[i, "row"]
      col <- columns[cells[i, "col"]]
      notes <- rows[[row]][[".footnotes"]]
      notes[[col]] <- c(as.list(notes[[col]]), list(as.integer(index)))
      rows[[row]][[".footnotes"]] <- notes
    }
  }
  footnotes <- c(footnotes, lapply(tableNotes, function(note) {
    list(symbol = "<em>Note.</em>", text = .escapeJaspPoolingText(note))
  }))
  table[["schema"]][["fields"]] <- fields
  table[["data"]] <- rows
  if (length(footnotes))
    table[["footnotes"]] <- footnotes
  list(table = table, methods = methods)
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
  D1 = list(symbol = "\u2020", label = "D1 pooled Wald test"),
  D2 = list(symbol = "\u2021", label = "D2 pooled test statistics"),
  D3 = list(symbol = "\u00a7", label = "D3 pooled likelihood-ratio test"),
  Rubin = list(symbol = "&thinsp;<sup>R</sup>",
               label = "Rubin's rules with Barnard-Rubin degrees of freedom (one-df F tests, when present, use the squared pooled t)"),
  fisherZ = list(symbol = "&thinsp;<sup>z</sup>", label = "Fisher z pooling"),
  meanPoint = list(symbol = "&thinsp;<sup>M</sup>", label = "Arithmetic mean of completed-data values"),
  rmsPoint = list(symbol = "&thinsp;<sup>V</sup>", label = "Root mean square across imputations"),
  commonValue = list(symbol = "&thinsp;<sup>C</sup>", label = "Common value across all imputations")
)

.jaspPoolingMethod <- function(job, values, row) {
  # A display can rename or omit the method column. The joint rule still
  # identifies Rubin for one restriction and D1 for multiple restrictions.
  methodColumn <- names(job$columns)[job$columns == "method"]
  method <- if (length(methodColumn)) values[[methodColumn[1L]]][row] else switch(job$rule,
    jointZero = if (length(job$rows[[row]]$termIds) == 1L) "Rubin" else "D1",
    rubinScalar = "Rubin",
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

.jaspPoolingIntro <- function(id, m, methods) {
  legendItems <- function(methods, suffix = "") {
    paste0(vapply(.jaspPoolingLegend[methods], function(method) {
      paste0("<li>", method$symbol, " ", method$label, suffix, "</li>")
    }, ""), collapse = "")
  }
  applied <- legendItems(intersect(names(.jaspPoolingLegend), methods))
  unused <- setdiff(c("D1", "D2", "D3"), methods)
  text <- paste0(
    "<p>Pooled results based on ", m, " imputations.</p>",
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
