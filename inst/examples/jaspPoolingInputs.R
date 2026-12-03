# Capture the intended analysis once. The reference carries no fitted results.
jaspPoolingReference <- function(result) {
  if (missing(result) || is.null(result)) stop("Supply the intended full-structure reference.", call. = FALSE)
  if (inherits(result, "jaspPoolingReference")) return(result)
  run <- tryCatch(.readJaspImputation(result, structureOnly = TRUE),
                  error = function(e) stop("Invalid pooling reference: ", conditionMessage(e), call. = FALSE))
  structure(list(name = run$name, version = run$version, groups = run$groups), class = "jaspPoolingReference")
}

# CI/development entry point. The runtime uses exactly the same declaration checks.
validateJaspPoolingDeclarations <- function(reference) {
  reference <- jaspPoolingReference(reference)
  issues <- .jaspDeclarationIssues(reference$groups)
  if (length(issues)) stop(paste(names(issues), issues, sep = ": ", collapse = "\n"), call. = FALSE)
  invisible(TRUE)
}

.jaspDeclarationIssues <- function(groups) {
  vapply(Filter(function(group) !is.null(group$error), groups), `[[`, "", "error")
}

.findJaspPoolingTables <- function(results, on_failure, reference, model_comparison) {
  target <- jaspPoolingReference(reference)
  selection <- .selectJaspImputations(results, on_failure, target)
  runs <- selection$runs
  tables <- list()
  for (name in names(target$groups)) {
    groups <- lapply(runs, function(run) run$groups[[name]])
    issues <- unique(unlist(lapply(groups, `[[`, "error"), use.names = FALSE))
    outputs <- list()
    if (!length(issues)) {
      for (id in names(target$groups[[name]]$jobs)) {
        outputs[[id]] <- lapply(groups, function(group) group$jobs[[id]])
        saved <- outputs[[id]][[1L]]$rule
        if (!saved %in% c("modelComparison", "jointZero", "likelihoodD2")) next
        chosen <- switch(model_comparison, coefficient = "jointZero", likelihood = "likelihoodD2",
                         default = if (saved == "modelComparison") "jointZero" else saved)
        if (saved != "modelComparison" && saved != chosen) {
          issues <- paste("Saved results lack the inputs for the requested", model_comparison, "comparison.")
          break
        }
        outputs[[id]] <- lapply(outputs[[id]], function(job) { job$rule <- chosen; job })
      }
    }
    tables[[name]] <- list(sources = lapply(runs, function(run) run$tables[[name]]), outputs = outputs,
                           error = if (length(issues)) paste(issues, collapse = " / "))
  }
  list(template = runs[[1L]]$analysis, tables = tables, audit = selection$audit)
}

# Select whole imputations once, before applying any pooling rule.
.selectJaspImputations <- function(results, on_failure, target) {
  if (!is.list(results) || length(results) < 2L)
    stop("Supply at least two completed JASP analyses.", call. = FALSE)
  audit <- data.frame(imputation = seq_along(results), retained = FALSE,
                      code = NA_character_, reason = NA_character_)
  if (!is.null(names(results))) {
    ids <- names(results)
    if (anyDuplicated(ids[!is.na(ids) & nzchar(ids)]))
      stop("Duplicate imputation IDs in the input list.", call. = FALSE)
    audit$id <- ids
  }
  runs <- vector("list", length(results))
  for (i in seq_along(results)) {
    run <- tryCatch({
      candidate <- .readJaspImputation(results[[i]], target = target)
      candidate$groups <- .checkJaspMatchingRun(target, candidate, structureOnly = TRUE)
      candidate
    }, error = identity)
    if (inherits(run, "error")) {
      if (on_failure == "error" || !inherits(run, "jaspImputationFailure"))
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
      stop("Imputation ", kept[k], " compared with imputation ", kept[1L], ": ", conditionMessage(e), call. = FALSE))
  }
  list(runs = runs, audit = audit)
}

# Only declared run failures, unusable operands and identified structural
# mismatches may be excluded. Declaration errors belong to the source table.
.jaspImputationFailure <- function(code, ...) {
  stop(errorCondition(paste0(...), code = code, class = "jaspImputationFailure", call = NULL))
}

.checkJaspMatchingRun <- function(expected, observed, structureOnly = FALSE) {
  if (!identical(expected$name, observed$name)) stop("The results identify different analyses.")
  if (!identical(expected$version, observed$version)) stop("Incompatible pooling format versions.")
  ids <- names(expected$groups)
  actual <- names(observed$groups)
  if (structureOnly && length(setdiff(actual, ids)))
    stop("The reference does not cover the observed table ", setdiff(actual, ids)[1L], ".")
  if (!setequal(ids, actual))
    .jaspImputationFailure("structure", "Different annotated tables: ", paste(actual, collapse = ", "), ".")
  groups <- observed$groups
  for (id in ids) {
    want <- expected$groups[[id]]
    have <- groups[[id]]
    .checkJaspModelNames(want$models, have$models, id, structureOnly)
    if (!is.null(want$error) || !is.null(have$error)) {
      groups[[id]]$error <- if (!is.null(want$error)) want$error else have$error
      next
    }
    if (!setequal(names(want$jobs), names(have$jobs))) {
      groups[[id]]$error <- "The table declares different pooling output IDs across runs."
      next
    }
    for (output in names(want$jobs)) {
      problem <- .checkJaspMatchingOutput(want$jobs[[output]], have$jobs[[output]], output, structureOnly)
      if (!is.null(problem)) groups[[id]]$error <- problem
    }
    if (is.null(groups[[id]]$error) && !identical(want$layout, have$layout))
      .jaspImputationFailure("layout", "Different table columns or row order for ", id, ".")
  }
  groups
}

.checkJaspModelNames <- function(expected, observed, id, structureOnly) {
  if (!identical(observed, expected)) {
    if (structureOnly) {
      if (length(setdiff(names(observed), names(expected))))
        stop("The reference is missing an observed model for ", id, ".")
      for (model in intersect(names(expected), names(observed))) {
        intended <- expected[[model]]
        actual <- observed[[model]]
        if (length(actual) > length(intended) && all(intended %in% actual))
          stop("The reference is missing coefficients in model ", model, ".")
      }
    }
    if (!identical(names(expected), names(observed)))
      .jaspImputationFailure("model", "Different model IDs for ", id, ".")
    for (model in names(expected)) {
      intended <- expected[[model]]
      actual <- observed[[model]]
      if (!identical(intended, actual))
        .jaspImputationFailure("model", "Different ordered coefficient names for ", model,
                               ": expected [", paste(intended, collapse = ", "), "], found [",
                               paste(actual, collapse = ", "), "].")
    }
    .jaspImputationFailure("model", "Different model metadata for ", id, ".")
  }
}

.checkJaspMatchingOutput <- function(expected, observed, id, structureOnly) {
  fixed <- setdiff(union(names(expected$declaration), names(observed$declaration)), "expectedKeys")
  if (!identical(observed$declaration[fixed], expected$declaration[fixed]))
    return(paste("Different pooling declarations for", id))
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
  if (!identical(lapply(observed$rows, .jaspReferenceEstimand), lapply(expected$rows, .jaspReferenceEstimand)))
    .jaspImputationFailure("estimand", "Different defined estimates or tested terms for ", id, ".")
  if (!structureOnly && !identical(lapply(observed$rows, .jaspPoolingIdentity),
                                   lapply(expected$rows, .jaspPoolingIdentity)))
    stop("Different estimands or complete-data degrees of freedom for ", id, ".")
  NULL
}

.jaspReferenceEstimand <- function(row) {
  estimate <- row[["estimate"]]
  list(termIds = row$termIds, estimateDefined = if (!is.null(estimate)) is.finite(estimate))
}

.jaspPoolingIdentity <- function(row) {
  list(identity = row$identity, completeDf = row$completeDf)
}

.readJaspImputation <- function(result, structureOnly = FALSE, target = NULL) {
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
  parsed <- .readJaspTableRecipes(tables, structureOnly, target)
  tableNames <- vapply(tables, function(table) as.character(table[["name"]])[1L], "")
  c(list(name = result[["name"]], analysis = result, tables = stats::setNames(tables, tableNames)), parsed)
}

# Discover the table descriptors. Older results may carry a separate manifest.
.readJaspTableRecipes <- function(tables, structureOnly, target) {
  fields <- function(table) vapply(table[["schema"]][["fields"]], `[[`, "", "name")
  manifests <- Filter(function(table) "jaspPoolingFormat" %in% fields(table), tables)
  descriptors <- list()
  for (table in tables) {
    markedRows <- Filter(function(row) {
      marker <- row[[".miPooling"]]
      !is.null(marker) && !identical(marker, "") && !identical(marker, ".")
    }, table[["data"]])
    if (!length(markedRows)) next
    invalidMarker <- length(markedRows) != 1L || ".miPooling" %in% fields(table)
    row <- markedRows[[1L]]
    descriptors[[length(descriptors) + 1L]] <- list(sourceTable = table$name, descriptor = row$.miPooling,
                                                    models = row$.miModels, invalidMarker = invalidMarker)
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
    jobs <- .readJaspPoolingV1(tables)
    groups <- lapply(names(jobs), function(id) {
      job <- jobs[[id]]
      layout <- job$layout
      job$layout <- NULL
      if (structureOnly) {
        job$rows <- lapply(job$rows, function(row) {
          shape <- row[intersect(names(row), "termIds")]
          if (!is.null(row[["estimate"]])) shape$estimate <- 0
          shape
        })
      }
      list(jobs = stats::setNames(list(job), id), layout = layout)
    }) |> stats::setNames(names(jobs))
    return(list(version = 1L, groups = groups))
  }
  # Match each descriptor to its source table and read its declared outputs.
  tableIds <- vapply(descriptors, function(row) .jaspPoolingString(row[["sourceTable"]], "source table ID"), "")
  if (anyDuplicated(tableIds))
    stop("Duplicate pooling metadata for table ", tableIds[anyDuplicated(tableIds)], ".")
  groups <- list()
  for (i in order(tableIds, method = "radix")) {
    tableId <- tableIds[i]
    matches <- Filter(function(table) identical(table[["name"]], tableId), tables)
    if (!length(matches))
      .jaspImputationFailure("missing_outputs", "Missing declared table ", tableId, ".")
    if (length(matches) != 1L || anyDuplicated(names(matches[[1L]])))
      stop("Expected one completed input table named ", tableId, ".")
    if (!identical(matches[[1L]][["status"]], "complete") || !is.null(matches[[1L]][["error"]]))
      .jaspImputationFailure("analysis", "The input table ", tableId, " failed to complete.")
    source <- matches[[1L]]
    models <- descriptors[[i]]$models
    if (!is.null(models))
      models <- lapply(jsonlite::parse_json(models), .jaspPoolingNames, label = "model coefficient names")
    group <- list(models = models)
    referenceError <- target$groups[[tableId]]$error
    if (!is.null(referenceError)) {
      group$error <- referenceError
    } else {
      parsed <- tryCatch({
        if (isTRUE(descriptors[[i]]$invalidMarker)) stop("Expected exactly one hidden pooling descriptor.")
        .readJaspTableDeclaration(source, descriptors[[i]]$descriptor, version, structureOnly,
                                  target$groups[[tableId]]$jobs)
      }, error = identity)
      if (inherits(parsed, "error")) {
        if (inherits(parsed, "jaspImputationFailure") && !(structureOnly && identical(parsed$code, "columns")))
          stop(parsed)
        group$error <- conditionMessage(parsed)
      } else group <- c(group, parsed)
    }
    groups[[tableId]] <- group
  }
  outputIds <- unlist(lapply(groups, function(group) names(group$jobs)), use.names = FALSE)
  clashes <- outputIds[duplicated(outputIds)]
  for (name in names(groups)) {
    overlap <- intersect(names(groups[[name]]$jobs), clashes)
    if (length(overlap)) groups[[name]]$error <- paste("Duplicate pooling output ID", overlap[1L])
  }
  list(version = version, groups = groups)
}

.readJaspTableDeclaration <- function(source, raw, version, structureOnly, referenceJobs) {
  tableId <- source$name
  jobs <- list()
  descriptor <- jsonlite::parse_json(.jaspPoolingString(raw, "pooling descriptor"))
  if (is.list(descriptor) && setequal(names(descriptor), c("version", "error")) &&
      identical(descriptor$version, 3L))
    stop(.jaspPoolingString(descriptor$error, "pooling declaration error"), call. = FALSE)
  if (!is.list(descriptor) || anyDuplicated(names(descriptor)) ||
      !setequal(names(descriptor), c("version", "outputs")) ||
      !is.numeric(descriptor[["version"]]) || !isTRUE(descriptor[["version"]] == version))
    stop("Unsupported pooling metadata version on table ", tableId, ".")
  if (!is.list(descriptor$outputs) || !length(descriptor$outputs) || !is.null(names(descriptor$outputs)))
    stop("Pooling metadata on table ", tableId, " must declare an array of outputs.")
  # Compare the physical layout as well as the rows selected by each rule.
  rowFields <- unique(unlist(lapply(descriptor$outputs, function(recipe)
    c(recipe$keys, recipe$where$field, recipe$display$labels)), use.names = FALSE))
  layout <- list(columns = lapply(source$schema$fields, function(f) f[c("name", "type")]),
                 rows = lapply(source$data, function(row) lapply(rowFields, function(field) row[[field]])))
  for (recipe in descriptor$outputs) {
    if (!is.list(recipe) || anyDuplicated(names(recipe)) ||
        !all(names(recipe) %in% c("id", "rule", "keys", "identity", "carry", "inputs", "columns", "where", "expectedKeys",
                                  if (identical(recipe$rule, "coefficientCovariance")) "columnTerm",
                                  if (identical(recipe$rule, "rubinScalar")) "contrast",
                                  if (version == 3L) "display")))
      stop("Invalid pooling output recipe on table ", tableId, ".")
    id <- .jaspPoolingString(recipe$id, "output ID")
    if (id %in% names(jobs))
      stop("Duplicate pooling output ID ", id, ".")
    jobs[[id]] <- .readJaspPoolingRecipe(source, recipe, id, version, structureOnly, referenceJobs[[id]])
  }
  if (structureOnly && version == 3L) .validateJaspDisplay(source, jobs)
  list(jobs = jobs, layout = layout)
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

.readJaspPoolingRecipe <- function(table, recipe, id, version, structureOnly, referenceJob) {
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
  bindingOrder <- function(x) if (length(x)) x[order(names(x), method = "radix")] else x
  declaration <- list(version = version, table = table$name, rule = rule, keys = keys, display = recipe[["display"]],
                      identity = identity, inputs = bindingOrder(inputs), carry = bindingOrder(carry),
                      columns = bindingOrder(columns), where = where)
  if (rule == "coefficientCovariance")
    declaration$columnTerm <- .jaspPoolingString(recipe$columnTerm, "covariance column term")
  if (!is.null(recipe$contrast)) {
    a <- recipe$contrast
    if (!is.list(a) || !setequal(names(a), c("family", "adjust", "null")) ||
        !identical(a$family, id) || length(a$adjust) != 1L ||
        !a$adjust %in% c("none", "holm", "hommel", "bonferroni") ||
        !is.numeric(a$null) || length(a$null) != 1L || !is.finite(a$null))
      stop("Invalid scalar contrast declaration for ", id, ".")
    declaration$contrast <- a
  }
  if (!is.null(referenceJob) && !identical(referenceJob$declaration[names(declaration)], declaration))
    stop("Different pooling declarations for ", id, ".")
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
  if (rule == "coefficientCovariance" && !structureOnly) {
    modelIds <- vapply(rows, `[[`, "", ".miModelId")
    termIds <- vapply(rows, `[[`, "", ".miTermId")
    columnRows <- which(termIds == declaration$columnTerm)
    columnBeta <- vapply(rows[columnRows], function(row)
      .jaspPoolingValue(row[[inputs[["rowBeta"]]]], "covariance coefficient estimate"), 0)
    columnBeta <- columnBeta[match(modelIds, modelIds[columnRows])]
  }

  # Read the inputs on their native scale and apply the selected rule's checks.
  operands <- lapply(seq_along(rows), function(i) {
    row <- rows[[i]]
    if (structureOnly) {
      shape <- list()
      if ("termIds" %in% names(inputs))
        shape$termIds <- .jaspPoolingNames(jsonlite::parse_json(row[[inputs[["termIds"]]]]), "tested term IDs")
      if ("estimate" %in% names(inputs))
        shape$estimate <- if ("estimate" %in% kind$nullableInputs &&
                              is.na(.jaspPoolingOptionalNumber(row[[inputs[["estimate"]]]], "estimate"))) NA_real_ else 0
      return(shape)
    }
    values <- Map(function(field, optional) {
      if (optional) .jaspPoolingOptionalNumber(row[[field]], field) else .jaspPoolingValue(row[[field]], field)
    }, inputs, names(inputs) %in% kind$nullableInputs)
    if ("completeDf" %in% kind$requiredInputs && (!is.numeric(values$completeDf) || values$completeDf <= 0))
      .jaspImputationFailure("df", "Complete-data degrees of freedom must be positive for ", id, ".")
    values <- kind$readInputs(values, id)
    if (!is.null(declaration$contrast)) values$null <- declaration$contrast$null
    if (rule == "coefficientCovariance") {
      values$columnBeta <- columnBeta[i]
      if (is.finite(values$estimate) && !is.finite(values$columnBeta))
        .jaspImputationFailure("model", "Missing coefficient for covariance column ", declaration$columnTerm, ".")
    }
    values$identity <- .jaspRowValues(row, identity)
    values
  })

  declaration["expectedKeys"] <- list(if (!is.null(recipe$expectedKeys)) rowKeys)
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
