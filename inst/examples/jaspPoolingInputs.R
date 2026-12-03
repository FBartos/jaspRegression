# Table discovery and cross-imputation matching ----
.findJaspPoolingTables <- function(results) {
  if (!is.list(results) || length(results) < 2L)
    stop("Supply at least two completed JASP analyses.", call. = FALSE)
  runs <- lapply(seq_along(results), function(i) {
    tryCatch(.readJaspImputation(results[[i]]),
             error = function(e) stop("Imputation ", i, ": ", conditionMessage(e), call. = FALSE))
  })

  reference <- runs[[1L]]$jobs
  for (i in seq_along(runs)[-1L]) {
    if (!setequal(names(runs[[i]]$jobs), names(reference)))
      stop("Imputation ", i, " declares different pooling outputs.", call. = FALSE)
  }

  tables <- list()
  for (id in names(reference)) {
    job <- reference[[id]]
    name <- job$declaration$table
    if (is.null(name)) name <- id  # Version 1 records numerical outputs only.
    if (is.null(tables[[name]]))
      tables[[name]] <- list(sources = lapply(runs, function(run) run$tables[[name]]))
    outputs <- lapply(runs, function(run) run$jobs[[id]])
    for (i in seq_along(outputs)[-1L])
      .checkJaspMatchingOutput(job, outputs[[i]], id, i)
    tables[[name]]$outputs[[id]] <- outputs
  }
  list(template = runs[[1L]]$analysis, tables = tables)
}

.checkJaspMatchingOutput <- function(expected, observed, id, i) {
  if (!identical(observed$models, expected$models))
    stop("Imputation ", i, " has different model IDs or ordered coefficient names for ", id, ".")
  if (!identical(observed$declaration, expected$declaration))
    stop("Imputation ", i, " declares a different pooling recipe for ", id, ".", call. = FALSE)
  if (!identical(observed$keys, expected$keys))
    stop("Imputation ", i, " has different row keys for ", id, ".", call. = FALSE)
  if (expected$declaration$version >= 2L &&
      !identical(observed$carry[names(expected$carry)], expected$carry))
    stop("Imputation ", i, " has different carried values for ", id, ".", call. = FALSE)
  if (!identical(observed$layout, expected$layout))
    stop("Imputation ", i, " has different table columns or row order for ", id, ".")
  if (!identical(lapply(observed$rows, .jaspPoolingEstimand), lapply(expected$rows, .jaspPoolingEstimand)))
    stop("Imputation ", i, " has different defined estimates, estimands, tested terms, or complete-data degrees of freedom for ", id, ".", call. = FALSE)
}

.jaspPoolingEstimand <- function(row) {
  list(identity = row$identity, completeDf = row$completeDf, termIds = row$termIds,
       estimateDefined = if (!is.null(row$estimate)) is.finite(row$estimate))
}

.readJaspImputation <- function(result) {
  if (is.character(result) && length(result) == 1L)
    result <- jsonlite::fromJSON(result, simplifyVector = FALSE)
  if (!is.list(result) || anyDuplicated(names(result)) || !identical(result[["status"]], "complete"))
    stop("The JASP analysis did not complete successfully.")

  tables <- Filter(function(node) !is.null(node[["schema"]]), .jaspPoolingNodes(result[["results"]], "collection"))
  jobs <- .readJaspTableRecipes(tables)
  tableNames <- vapply(tables, function(table) as.character(table[["name"]])[1L], "")
  list(analysis = result, tables = stats::setNames(tables, tableNames), jobs = jobs)
}

# Discover the table descriptors. Older results may carry a separate manifest.
.readJaspTableRecipes <- function(tables) {
  fields <- function(table) vapply(table[["schema"]][["fields"]], `[[`, "", "name")
  manifests <- Filter(function(table) "jaspPoolingFormat" %in% fields(table), tables)
  descriptors <- list()
  for (table in tables) {
    markedRows <- Filter(function(row) {
      marker <- row[[".miPooling"]]
      !is.null(marker) && !identical(marker, "") && !identical(marker, ".")
    }, table[["data"]])
    if (!length(markedRows)) next
    if (length(markedRows) != 1L || ".miPooling" %in% fields(table))
      stop("Expected one hidden pooling descriptor on ", table$name, ".")
    row <- markedRows[[1L]]
    descriptors[[length(descriptors) + 1L]] <- list(sourceTable = table$name, descriptor = row$.miPooling,
                                                    models = row$.miModels)
  }
  version <- 3L
  if (length(manifests)) {
    if (length(manifests) != 1L || length(descriptors))
      stop("Ambiguous pooling metadata formats.")
    manifest <- manifests[[1L]]
    descriptors <- manifest[["data"]]
    if (anyDuplicated(names(manifest)) || !identical(manifest[["status"]], "complete") || !is.null(manifest[["error"]]) ||
        !is.list(descriptors) || !is.null(names(descriptors)) || !length(descriptors) ||
        anyDuplicated(fields(manifest)) || !all(c("jaspPoolingFormat", "sourceTable", "descriptor") %in% fields(manifest)))
      stop("The pooling manifest is empty, incomplete, or malformed.")
    if (!all(vapply(descriptors, function(row) is.list(row) && !anyDuplicated(names(row)) &&
                    identical(row[["jaspPoolingFormat"]], "jasp.mi.pooling"), FALSE)))
      stop("Unsupported pooling manifest format.")
    version <- 2L
  }
  if (!length(descriptors))
    return(.readJaspPoolingV1(tables))
  # Match each descriptor to its source table and read its declared outputs.
  tableIds <- vapply(descriptors, function(row) .jaspPoolingString(row[["sourceTable"]], "source table ID"), "")
  if (anyDuplicated(tableIds))
    stop("Duplicate pooling metadata for table ", tableIds[anyDuplicated(tableIds)], ".")
  jobs <- list()
  for (i in order(tableIds, method = "radix")) {
    tableId <- tableIds[i]
    matches <- Filter(function(table) identical(table[["name"]], tableId), tables)
    if (length(matches) != 1L || anyDuplicated(names(matches[[1L]])) ||
        !identical(matches[[1L]][["status"]], "complete") || !is.null(matches[[1L]][["error"]]))
      stop("Expected one completed input table named ", tableId, ".")
    descriptor <- jsonlite::parse_json(.jaspPoolingString(descriptors[[i]][["descriptor"]], "pooling descriptor"))
    if (!is.list(descriptor) || anyDuplicated(names(descriptor)) ||
        !setequal(names(descriptor), c("version", "outputs")) ||
        !is.numeric(descriptor[["version"]]) || !isTRUE(descriptor[["version"]] == version))
      stop("Unsupported pooling metadata version on table ", tableId, ".")
    if (!is.list(descriptor$outputs) || !length(descriptor$outputs) || !is.null(names(descriptor$outputs)))
      stop("Pooling metadata on table ", tableId, " must declare an array of outputs.")
    # Compare the physical layout as well as the rows selected by each rule.
    rowFields <- unique(unlist(lapply(descriptor$outputs, function(recipe)
      c(recipe$keys, recipe$where$field, recipe$display$labels)), use.names = FALSE))
    source <- matches[[1L]]
    layout <- list(columns = lapply(source$schema$fields, function(f) f[c("name", "type")]),
                   rows = lapply(source$data, function(row) lapply(rowFields, function(field) row[[field]])))
    models <- descriptors[[i]]$models
    if (!is.null(models))
      models <- lapply(jsonlite::parse_json(models), .jaspPoolingNames, label = "model coefficient names")
    for (recipe in descriptor$outputs) {
      if (!is.list(recipe) || anyDuplicated(names(recipe)) ||
          !all(names(recipe) %in% c("id", "rule", "keys", "identity", "carry", "inputs", "columns", "where", "expectedKeys",
                                    if (version == 3L) "display")))
        stop("Invalid pooling output recipe on table ", tableId, ".")
      id <- .jaspPoolingString(recipe$id, "output ID")
      if (id %in% names(jobs))
        stop("Duplicate pooling output ID ", id, ".")
      jobs[[id]] <- .readJaspPoolingRecipe(source, recipe, id, version)
      jobs[[id]]$layout <- layout
      jobs[[id]]$models <- models
    }
  }
  jobs
}

.jaspPoolingNodes <- function(nodes, children) {
  nodes <- Filter(is.list, nodes)
  c(nodes, unlist(lapply(nodes, function(node) .jaspPoolingNodes(node[[children]], children)), recursive = FALSE))
}

.jaspPoolingString <- function(value, label) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(trimws(value)))
    stop("Expected a nonempty string for ", label, ".")
  value
}

.jaspPoolingNames <- function(values, label, named = FALSE) {
  if (is.null(values) || !length(values)) return(character())
  if (!is.list(values) || (named && is.null(names(values))) || (!named && !is.null(names(values))))
    stop("Invalid pooling ", label, ".")
  result <- vapply(values, .jaspPoolingString, "", label)
  ids <- if (named) names(result) else result
  if (any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("Duplicate or empty names in pooling ", label, ".")
  result
}

.jaspPoolingValue <- function(value, label) {
  if (length(value) != 1L || is.na(value) ||
      !(is.character(value) || is.logical(value) || (is.numeric(value) && is.finite(value))))
    stop("Expected a finite scalar value for ", label, ".")
  if (is.numeric(value)) as.double(value) else value
}

.jaspPoolingOptionalNumber <- function(value, label) {
  if (is.null(value) || (length(value) == 1L &&
      ((is.atomic(value) && is.na(value)) ||
       (is.numeric(value) && !is.finite(value)) ||
       (is.character(value) && value %in% c("", ".", "NaN", "null", "Inf", "-Inf", "\u221e", "-\u221e")))))
    return(NA_real_)
  value <- .jaspPoolingValue(value, label)
  if (!is.numeric(value))
    stop("Expected a numeric value or an unavailable cell for ", label, ".")
  value
}

.jaspPoolingKey <- function(values) {
  tokens <- vapply(values, function(x) {
    if (is.numeric(x)) paste0("n:", sprintf("%a", x + 0))
    else if (is.logical(x)) paste0("l:", x)
    else paste0("s:", enc2utf8(x))
  }, "")
  as.character(jsonlite::toJSON(unname(tokens)))
}

.readJaspPoolingRecipe <- function(table, recipe, id, version) {
  rule <- .jaspPoolingString(recipe$rule, "pooling rule")
  kind <- .jaspPoolingRules[[rule]]
  if (is.null(kind))
    stop("Unsupported pooling rule ", rule, " for ", id, ".")
  keys <- .jaspPoolingNames(recipe$keys, "keys")
  identity <- .jaspPoolingNames(recipe$identity, "identity columns")
  inputs <- .jaspPoolingNames(recipe$inputs, "input bindings", named = TRUE)
  carry <- .jaspPoolingNames(recipe$carry, "carry columns", named = TRUE)
  columns <- .jaspPoolingNames(recipe$columns, "output columns", named = TRUE)
  if (!setequal(names(inputs), kind$requiredInputs))
    stop("Rule ", rule, " for ", id, " requires inputs [", paste(kind$requiredInputs, collapse = ", "),
         "]; received [", paste(names(inputs), collapse = ", "), "].")
  if (!length(keys) || !length(columns) ||
      !all(columns %in% names(kind$statistics)) || length(intersect(names(carry), names(columns))))
    stop("Invalid keys, input bindings, or output columns for ", id, ".")

  # Select eligible rows and verify their source columns.
  where <- recipe$where
  if (!is.null(where)) {
    if (!is.list(where) || length(where) != 2L || !setequal(names(where), c("field", "value")))
      stop("Invalid pooling row selector for ", id, ".")
    where <- list(field = .jaspPoolingString(where$field, "selector field"),
                  value = .jaspPoolingValue(where$value, "selector value"))
  }
  fields <- vapply(table[["schema"]][["fields"]], `[[`, "", "name")
  rows <- table[["data"]]
  if (is.null(rows) || !is.list(rows) || !is.null(names(rows)) || anyDuplicated(fields) ||
      !all(vapply(rows, function(row) is.list(row) && !anyDuplicated(names(row)), FALSE)))
    stop("Missing or ambiguous source data in ", table$name, " for ", id, ".")
  hidden <- if (version == 3L) grep("^\\.mi", unique(unlist(lapply(rows, names))), value = TRUE)
  missing <- setdiff(c(keys, identity, inputs, carry, where$field), c(fields, hidden))
  if (length(missing))
    stop("Input table ", table$name, " for ", id, " is missing declared columns: ", paste(missing, collapse = ", "), ".")
  if (!is.null(where))
    rows <- Filter(function(row) identical(.jaspRowValues(row, where$field)[[1L]], where$value), rows)
  rowKeys <- .checkJaspPoolingRows(rows, keys, recipe$expectedKeys, id)

  # Read the inputs on their native scale and apply the selected rule's checks.
  operands <- lapply(rows, function(row) {
    values <- Map(function(field, optional) {
      if (optional) .jaspPoolingOptionalNumber(row[[field]], field) else .jaspPoolingValue(row[[field]], field)
    }, inputs, names(inputs) %in% kind$nullableInputs)
    if ("completeDf" %in% kind$requiredInputs && (!is.numeric(values$completeDf) || values$completeDf <= 0))
      stop("Complete-data degrees of freedom must be positive for ", id, ".")
    values <- kind$readInputs(values, id)
    values$identity <- .jaspRowValues(row, identity)
    values
  })

  bindingOrder <- function(x) if (length(x)) x[order(names(x), method = "radix")] else x
  declaration <- list(version = version, table = table$name, rule = rule, keys = keys, display = recipe[["display"]],
                      identity = identity, inputs = bindingOrder(inputs), carry = bindingOrder(carry),
                      columns = bindingOrder(columns), where = where,
                      expectedKeys = if (!is.null(recipe$expectedKeys)) rowKeys)
  list(declaration = declaration, keys = rowKeys, rows = operands, rule = rule, columns = columns,
       carry = lapply(carry, function(field) {
         if (length(rows)) return(unlist(lapply(rows, function(row) .jaspRowValues(row, field)), use.names = FALSE))
         type <- if (field %in% fields) table$schema$fields[[match(field, fields)]]$type
         if (identical(type, "integer")) integer() else if (isTRUE(type %in% c("number", "pvalue"))) numeric() else character()
       }))
}

.jaspRowValues <- function(row, fields) {
  lapply(fields, function(field) .jaspPoolingValue(row[[field]], field))
}

.checkJaspPoolingRows <- function(rows, keys, expected, id) {
  keyIds <- vapply(rows, function(row) .jaspPoolingKey(.jaspRowValues(row, keys)), "", USE.NAMES = FALSE)
  if (anyDuplicated(keyIds))
    stop("Duplicate row key for ", id, ".")
  if (!is.null(expected)) {
    if (!is.list(expected) || !is.null(names(expected)))
      stop("Invalid expected row keys for ", id, ".")
    expected <- vapply(expected, function(key) {
      if (!is.list(key) || !is.null(names(key)) || length(key) != length(keys))
        stop("Invalid expected row key for ", id, ".")
      .jaspPoolingKey(lapply(key, .jaspPoolingValue, label = "expected row key"))
    }, "")
    if (anyDuplicated(expected) || !setequal(keyIds, expected))
      stop("Missing or unexpected row keys for ", id, ".")
    if (!identical(keyIds, unname(expected)))
      stop("Unexpected row order for ", id, ".")
  }
  keyIds
}
