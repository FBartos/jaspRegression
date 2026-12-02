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
        !all(names(display) %in% c("labels", "cells", "related", "confLevel")))
      stop("Expected a native display recipe for ", id, ".", call. = FALSE)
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
  .renderJaspPooling(template, jobs, displays, pooled)
}

.renderJaspPooling <- function(template, jobs, displays, pooled) {
  byTable <- split(names(jobs), vapply(jobs, function(job) job$declaration$table, ""))
  rendered <- character()

  retain <- function(nodes, metadata, properties = character()) {
    keep <- logical(length(metadata))
    for (i in seq_along(metadata)) {
      entry <- metadata[[i]]
      name <- entry[["name"]]
      node <- nodes[[name]]
      if (is.null(node)) next
      if (identical(entry[["type"]], "table") && name %in% names(byTable)) {
        nodes[[name]] <- .renderJaspPoolingTable(node, jobs[byTable[[name]]], displays, pooled)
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
  result[["results"]][[".meta"]] <- as.list(retained$meta)
  .stripJaspPoolingFields(result)
}

.renderJaspPoolingTable <- function(table, jobs, displays, pooled) {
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
  fractional <- rep(FALSE, length(fields))
  names(fractional) <- columns

  select <- function(where) {
    if (is.null(where)) return(seq_along(source))
    if (!is.list(where) || length(where) != 2L || !setequal(names(where), c("field", "value")))
      stop("Invalid display row selector for ", table$name, ".", call. = FALSE)
    field <- .jaspPoolingString(where$field, "display selector field")
    value <- .jaspPoolingValue(where$value, "display selector value")
    which(vapply(source, function(row) identical(.jaspPoolingValue(row[[field]], field), value), FALSE))
  }

  writeCells <- function(target, mapping, values, id) {
    mapping <- .jaspPoolingNames(mapping, "display cells", named = TRUE)
    if (!all(mapping %in% names(jobs[[id]]$columns)) || any(names(mapping) %in% labels))
      stop("Invalid display cells for ", id, ".", call. = FALSE)
    mapping <- mapping[names(mapping) %in% columns]
    if (anyNA(target) || anyDuplicated(target) || any(written[target, names(mapping), drop = FALSE]))
      stop("Could not uniquely bind pooled cells for ", id, ".", call. = FALSE)

    for (column in names(mapping)) {
      valuesToWrite <- values[[mapping[[column]]]]
      field <- fields[[match(column, columns)]]
      fractional[[column]] <<- fractional[[column]] ||
        (is.numeric(valuesToWrite) && any(valuesToWrite != trunc(valuesToWrite), na.rm = TRUE))
      for (i in seq_along(target)) {
        value <- valuesToWrite[[i]]
        if (is.na(value)) next
        if (identical(field$type, "mixed")) {
          layout <- source[[target[i]]][[column]]
          if (!is.list(layout)) layout <- list(type = if (is.numeric(value)) "number" else "string")
          value <- c(layout[names(layout) %in% c("type", "format")], list(value = value))
        }
        rows[[target[i]]][column] <<- list(value)
      }
    }
    written[target, names(mapping)] <<- TRUE
  }

  for (id in names(jobs)) {
    job <- jobs[[id]]
    values <- pooled[[id]]
    display <- displays[[id]]
    candidates <- select(job$declaration$where)
    keys <- .jaspDisplayKeys(source[candidates], job$declaration$keys)
    if (nrow(values) != length(keys) || anyDuplicated(keys))
      stop("Could not bind the pooled rows for ", id, ".", call. = FALSE)
    writeCells(candidates[match(job$keys, keys)], display$cells, values, id)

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
      writeCells(candidates[match(pooledKeys, keys)], binding$cells, values, id)
    }
  }

  for (i in which(fractional)) {
    if (identical(fields[[i]]$type, "integer")) {
      fields[[i]]$type <- "number"
      if (!is.null(fields[[i]]$format))
        fields[[i]]$format <- sub("(^|;)dp:0(;|$)", "\\1dp:3\\2", fields[[i]]$format)
    }
  }
  table[["schema"]][["fields"]] <- fields
  table[["data"]] <- rows
  table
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
