# Check eligibility first, then group the retained inputs by their native table.
.findJaspPoolingTables <- function(results, on_failure = "error", reference = NULL) {
  selection <- .selectJaspImputations(results, on_failure, reference)
  runs <- selection$runs
  first <- runs[[1L]]
  tables <- list()
  for (id in names(first$jobs)) {
    name <- first$jobs[[id]]$declaration$table
    if (is.null(name)) name <- id  # Version 1 records numerical outputs only.
    if (is.null(tables[[name]]))
      tables[[name]] <- list(sources = lapply(runs, function(run) run$tables[[name]]))
    tables[[name]]$outputs[[id]] <- lapply(runs, function(run) run$jobs[[id]])
  }
  list(template = first$analysis, tables = tables, audit = selection$audit)
}

# Select whole imputations once, before applying any pooling rule.
.selectJaspImputations <- function(results, on_failure, reference) {
  if (!is.list(results) || length(results) < 2L)
    stop("Supply at least two completed JASP analyses.", call. = FALSE)
  target <- if (!is.null(reference))
    tryCatch(.readJaspImputation(reference, structureOnly = TRUE),
             error = function(e) stop("Invalid pooling reference: ", conditionMessage(e), call. = FALSE))
  audit <- data.frame(imputation = seq_along(results), retained = FALSE,
                      code = NA_character_, reason = NA_character_)
  if (!is.null(names(results))) {
    ids <- names(results)
    if (anyDuplicated(ids[!is.na(ids) & nzchar(ids)]))
      stop("Duplicate imputation IDs in the input list.", call. = FALSE)
    audit$id <- ids
  }
  attr(audit, "reference_used") <- !is.null(target)
  runs <- vector("list", length(results))
  for (i in seq_along(results)) {
    run <- tryCatch({
      candidate <- .readJaspImputation(results[[i]])
      if (!is.null(target)) .checkJaspMatchingRun(target, candidate, structureOnly = TRUE)
      candidate
    }, error = identity)
    if (inherits(run, "error")) {
      if (on_failure == "error" || !inherits(run, "jaspImputationFailure") ||
          (identical(run$code, "missing_outputs") && is.null(target)))
        stop("Imputation ", i, ": ", conditionMessage(run), call. = FALSE)
      audit$code[i] <- run$code
      audit$reason[i] <- conditionMessage(run)
      next
    }
    runs[[i]] <- run
    audit$retained[i] <- TRUE
  }

  kept <- which(audit$retained)
  if (length(kept) < 2L) {
    excluded <- audit[!audit$retained, , drop = FALSE]
    stop("Retained ", length(kept), " of ", nrow(audit), " imputations; at least two are required. ",
         paste0("Imputation ", excluded$imputation, ": ", excluded$reason, collapse = " / "), call. = FALSE)
  }
  runs <- runs[kept]
  first <- runs[[1L]]
  for (k in seq_along(runs)[-1L]) {
    tryCatch(.checkJaspMatchingRun(first, runs[[k]]), error = function(e)
      stop("Imputation ", kept[k], " compared with imputation ", kept[1L], ": ", conditionMessage(e),
           if (on_failure == "drop" && is.null(target) && inherits(e, "jaspImputationFailure"))
             " Supply a full-structure reference to identify incompatible runs.", call. = FALSE))
  }
  list(runs = runs, audit = audit)
}

# Only declared run failures, unusable operands and identified structural
# mismatches may be excluded. Invalid recipes and pooled inference errors propagate.
.jaspImputationFailure <- function(code, ...) {
  stop(errorCondition(paste0(...), code = code, class = "jaspImputationFailure", call = NULL))
}

.checkJaspMatchingRun <- function(expected, observed, structureOnly = FALSE) {
  ids <- names(expected$jobs)
  actual <- names(observed$jobs)
  if (!identical(expected$analysis[["name"]], observed$analysis[["name"]]))
    stop("The results identify different analyses.")
  if (!identical(expected$jobs[[1L]]$declaration$version, observed$jobs[[1L]]$declaration$version))
    stop("Incompatible pooling format versions.")
  if (structureOnly && length(setdiff(actual, ids)))
    stop("The reference does not cover the observed pooling output ", setdiff(actual, ids)[1L], ".")
  if (!setequal(ids, actual))
    .jaspImputationFailure("structure", "Different pooling outputs: ", paste(actual, collapse = ", "), ".")
  for (id in ids)
    .checkJaspMatchingOutput(expected$jobs[[id]], observed$jobs[[id]], id, structureOnly)
}

.checkJaspMatchingOutput <- function(expected, observed, id, structureOnly) {
  fixed <- setdiff(union(names(expected$declaration), names(observed$declaration)), "expectedKeys")
  if (!identical(observed$declaration[fixed], expected$declaration[fixed]))
    stop("A different pooling recipe was declared for ", id, ".")
  if (!identical(observed$models, expected$models)) {
    if (structureOnly) {
      if (length(setdiff(names(observed$models), names(expected$models))))
        stop("The reference is missing an observed model for ", id, ".")
      for (model in intersect(names(expected$models), names(observed$models))) {
        intended <- expected$models[[model]]
        actual <- observed$models[[model]]
        if (length(actual) > length(intended) && all(intended %in% actual))
          stop("The reference is missing coefficients in model ", model, ".")
      }
    }
    if (!identical(names(expected$models), names(observed$models)))
      .jaspImputationFailure("model", "Different model IDs for ", id, ".")
    for (model in names(expected$models)) {
      intended <- expected$models[[model]]
      actual <- observed$models[[model]]
      if (!identical(intended, actual))
        .jaspImputationFailure("model", "Different ordered coefficient names for ", model,
                               ": expected [", paste(intended, collapse = ", "), "], found [",
                               paste(actual, collapse = ", "), "].")
    }
    .jaspImputationFailure("model", "Different model metadata for ", id, ".")
  }
  if (structureOnly && length(observed$keys) > length(expected$keys) &&
      all(expected$keys %in% observed$keys))
    stop("The reference is missing observed row keys for ", id, ".")
  if (!identical(observed$keys, expected$keys))
    .jaspImputationFailure("rows", "Different row keys for ", id, ".")
  if (!identical(observed$declaration$expectedKeys, expected$declaration$expectedKeys))
    .jaspImputationFailure("rows", "Different expected row keys for ", id, ".")
  if (expected$declaration$version >= 2L &&
      !identical(observed$carry[names(expected$carry)], expected$carry))
    .jaspImputationFailure("labels", "Different carried values for ", id, ".")
  if (!identical(observed$layout, expected$layout))
    .jaspImputationFailure("layout", "Different table columns or row order for ", id, ".")
  if (!identical(lapply(observed$rows, .jaspReferenceEstimand), lapply(expected$rows, .jaspReferenceEstimand)))
    .jaspImputationFailure("estimand", "Different defined estimates or tested terms for ", id, ".")
  if (!structureOnly && !identical(lapply(observed$rows, .jaspPoolingIdentity),
                                   lapply(expected$rows, .jaspPoolingIdentity)))
    stop("Different estimands or complete-data degrees of freedom for ", id, ".")
}

.jaspReferenceEstimand <- function(row) {
  estimate <- row[["estimate"]]
  list(termIds = row$termIds, estimateDefined = if (!is.null(estimate)) is.finite(estimate))
}

.jaspPoolingIdentity <- function(row) {
  list(identity = row$identity, completeDf = row$completeDf)
}

.readJaspImputation <- function(result, structureOnly = FALSE) {
  if (inherits(result, "error"))
    .jaspImputationFailure("analysis", conditionMessage(result))
  if (inherits(result, "try-error"))
    .jaspImputationFailure("analysis", as.character(result))
  if (is.character(result) && length(result) == 1L)
    result <- jsonlite::fromJSON(result, simplifyVector = FALSE)
  if (!is.list(result) || anyDuplicated(names(result)) || is.null(result[["status"]]))
    stop("Invalid JASP result envelope.")
  if (!identical(result[["status"]], "complete")) {
    if (!isTRUE(result[["status"]] %in% c("error", "validationError", "fatalError")))
      stop("Expected a completed analysis or a declared JASP error.")
    message <- if (is.list(result[["results"]])) result[["results"]][["errorMessage"]]
    .jaspImputationFailure("analysis", "The JASP analysis did not complete successfully.",
                           if (is.character(message) && length(message) == 1L) paste("Reason:", message))
  }

  nodes <- .jaspPoolingNodes(result[["results"]], "collection")
  for (node in nodes) {
    error <- node[["error"]]
    if (is.list(error) && is.character(error[["errorMessage"]]))
      .jaspImputationFailure("analysis", node[["name"]], ": ", error[["errorMessage"]][1L])
  }
  tables <- Filter(function(node) !is.null(node[["schema"]]), nodes)
  jobs <- .readJaspTableRecipes(tables, structureOnly)
  tableNames <- vapply(tables, function(table) as.character(table[["name"]])[1L], "")
  list(analysis = result, tables = stats::setNames(tables, tableNames), jobs = jobs)
}

# Discover the table descriptors. Older results may carry a separate manifest.
.readJaspTableRecipes <- function(tables, structureOnly) {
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
  if (!length(descriptors)) {
    legacy <- any(vapply(tables, function(table) isTRUE(grepl("(^|_)miModels$", table$name)), FALSE))
    if (!legacy)
      .jaspImputationFailure("missing_outputs", "No annotated tables or legacy pooling metadata were found.")
    return(.readJaspPoolingV1(tables))
  }
  # Match each descriptor to its source table and read its declared outputs.
  tableIds <- vapply(descriptors, function(row) .jaspPoolingString(row[["sourceTable"]], "source table ID"), "")
  if (anyDuplicated(tableIds))
    stop("Duplicate pooling metadata for table ", tableIds[anyDuplicated(tableIds)], ".")
  jobs <- list()
  for (i in order(tableIds, method = "radix")) {
    tableId <- tableIds[i]
    matches <- Filter(function(table) identical(table[["name"]], tableId), tables)
    if (!length(matches))
      .jaspImputationFailure("missing_outputs", "Missing declared table ", tableId, ".")
    if (length(matches) != 1L || anyDuplicated(names(matches[[1L]])))
      stop("Expected one completed input table named ", tableId, ".")
    if (!identical(matches[[1L]][["status"]], "complete") || !is.null(matches[[1L]][["error"]]))
      .jaspImputationFailure("analysis", "The input table ", tableId, " failed to complete.")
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
      jobs[[id]] <- .readJaspPoolingRecipe(source, recipe, id, version, structureOnly)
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
    .jaspImputationFailure("operand", "Expected a finite scalar value for ", label, ".")
  if (is.numeric(value)) as.double(value) else value
}

.jaspPoolingOptionalNumber <- function(value, label) {
  if (is.null(value) || (length(value) == 1L &&
      ((is.atomic(value) && is.na(value)) ||
       (is.numeric(value) && !is.finite(value)) ||
       (is.character(value) && value %in% c("", ".", "NA", "NaN", "null", "Inf", "-Inf", "\u221e", "-\u221e")))))
    return(NA_real_)
  value <- .jaspPoolingValue(value, label)
  if (!is.numeric(value))
    .jaspImputationFailure("operand", "Expected a numeric value or an unavailable cell for ", label, ".")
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

.readJaspPoolingRecipe <- function(table, recipe, id, version, structureOnly) {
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
    .jaspImputationFailure("rows", "Missing or ambiguous source data in ", table$name, " for ", id, ".")
  hidden <- if (version == 3L) grep("^\\.mi", unique(unlist(lapply(rows, names))), value = TRUE)
  missing <- setdiff(c(keys, identity, inputs, carry, where$field), c(fields, hidden))
  if (length(missing))
    .jaspImputationFailure("columns", "Input table ", table$name, " for ", id, " is missing declared columns: ", paste(missing, collapse = ", "), ".")
  if (!is.null(where))
    rows <- Filter(function(row) identical(.jaspRowValues(row, where$field)[[1L]], where$value), rows)
  rowKeys <- .checkJaspPoolingRows(rows, keys, recipe$expectedKeys, id)

  # Read the inputs on their native scale and apply the selected rule's checks.
  operands <- lapply(rows, function(row) {
    if (structureOnly) {
      shape <- list()
      if ("termIds" %in% names(inputs))
        shape$termIds <- .jaspPoolingNames(jsonlite::parse_json(row[[inputs[["termIds"]]]]), "tested term IDs")
      if ("estimate" %in% names(inputs))
        shape$estimate <- if ("estimate" %in% kind$nullableInputs)
          .jaspPoolingOptionalNumber(row[[inputs[["estimate"]]]], "estimate") else 0
      return(shape)
    }
    values <- Map(function(field, optional) {
      if (optional) .jaspPoolingOptionalNumber(row[[field]], field) else .jaspPoolingValue(row[[field]], field)
    }, inputs, names(inputs) %in% kind$nullableInputs)
    if ("completeDf" %in% kind$requiredInputs && (!is.numeric(values$completeDf) || values$completeDf <= 0))
      .jaspImputationFailure("df", "Complete-data degrees of freedom must be positive for ", id, ".")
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
    .jaspImputationFailure("rows", "Duplicate row key for ", id, ".")
  if (!is.null(expected)) {
    if (!is.list(expected) || !is.null(names(expected)))
      stop("Invalid expected row keys for ", id, ".")
    expected <- vapply(expected, function(key) {
      if (!is.list(key) || !is.null(names(key)) || length(key) != length(keys))
        stop("Invalid expected row key for ", id, ".")
      .jaspPoolingKey(lapply(key, .jaspPoolingValue, label = "expected row key"))
    }, "")
    if (anyDuplicated(expected) || !setequal(keyIds, expected))
      .jaspImputationFailure("rows", "Missing or unexpected row keys for ", id, ".")
    if (!identical(keyIds, unname(expected)))
      .jaspImputationFailure("rows", "Unexpected row order for ", id, ".")
  }
  keyIds
}
