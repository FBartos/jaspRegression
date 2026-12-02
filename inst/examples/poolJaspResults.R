# Pool JASP syntax output from the same analysis on completed datasets.
# Supply the result envelopes (status and results tables) returned by
# jaspTools::runAnalysisSyntax(), or the original JASP JSON strings or file paths.
# Parse JSON lists with simplifyVector = FALSE. Analysis state is unused.
# A hidden .miPooling field binds each annotated table to its pooling rules.
# Finite-df D1 can be undefined with few imputations.
poolJaspResults <- function(results, conf.level = 0.95) {
  if (!is.list(results) || length(results) < 2L)
    stop("Supply at least two completed JASP analyses.", call. = FALSE)
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1)
    stop("conf.level must be between zero and one.", call. = FALSE)

  runs <- lapply(seq_along(results), function(i) {
    tryCatch(.readJaspPoolingJobs(results[[i]]),
      error = function(e) stop("Imputation ", i, ": ", conditionMessage(e), call. = FALSE))
  })
  reference <- runs[[1L]]
  for (i in seq_along(runs)[-1L]) {
    run <- runs[[i]]
    if (!setequal(names(run), names(reference)))
      stop("Imputation ", i, " declares different pooling outputs.", call. = FALSE)
    for (id in names(reference)) {
      expected <- reference[[id]]
      observed <- run[[id]]
      if (!identical(observed$declaration, expected$declaration))
        stop("Imputation ", i, " declares a different pooling recipe for ", id, ".", call. = FALSE)
      if (!identical(observed$keys, expected$keys))
        stop("Imputation ", i, " has different row keys for ", id, ".", call. = FALSE)
      if (expected$declaration$version >= 2L &&
          !identical(observed$carry[names(expected$carry)], expected$carry))
        stop("Imputation ", i, " has different carried values for ", id, ".", call. = FALSE)
      if (!identical(lapply(observed$rows, .jaspPoolingEstimand), lapply(expected$rows, .jaspPoolingEstimand)))
        stop("Imputation ", i, " has different estimands, tested terms, or complete-data degrees of freedom for ", id, ".", call. = FALSE)
    }
  }

  out <- lapply(names(reference), function(id) {
    job <- reference[[id]]
    handler <- .jaspPoolingRules[[job$rule]]
    pooled <- lapply(seq_along(job$rows), function(i) {
      rows <- lapply(runs, function(run) run[[id]]$rows[[i]])
      handler$pool(rows, rows[[1L]]$completeDf, conf.level, paste(id, job$keys[i]))
    })
    kinds <- handler$statistics
    computed <- lapply(job$columns, function(statistic) {
      values <- vapply(pooled, `[[`, kinds[[statistic]], statistic)
      if (is.numeric(values)) {
        unavailable <- isTRUE(handler$allowMissing) & is.na(values) & !is.nan(values)
        if (any(!is.finite(values) & !unavailable))
          stop("The requested statistic ", statistic, " is outside the numerical range for ", id, ".", call. = FALSE)
      }
      values
    })
    as.data.frame(c(job$carry, computed), optional = TRUE)
  })
  stats::setNames(out, names(reference))
}

.jaspPoolingEstimand <- function(row) {
  list(identity = row$identity, completeDf = row$completeDf, termIds = row$termIds)
}

.poolJaspScalar <- function(q, withinSE, completeDf, conf.level, label) {
  # Center and change units before squaring SEs. Both variance components then
  # retain their precision even for a parameter reported in very small units.
  estimate <- mean(q)
  deviations <- q - estimate
  scale <- max(abs(deviations), withinSE)
  pooled <- mice::pool.scalar(deviations / scale, (withinSE / scale)^2, n = completeDf, k = 0L)
  if (!is.finite(pooled$t) || pooled$t <= 0 || !is.finite(pooled$df) || pooled$df <= 0)
    stop("Scalar pooling is undefined for ", label, ".", call. = FALSE)
  se <- sqrt(pooled$t) * scale
  t <- estimate / se
  result <- list(estimate = estimate, se = se, t = t, df = pooled$df,
                 p = 2 * stats::pt(abs(t), pooled$df, lower.tail = FALSE))
  if (!is.null(conf.level)) {
    margin <- stats::qt((1 - conf.level) / 2, pooled$df, lower.tail = FALSE) * se
    result$lower <- estimate - margin
    result$upper <- estimate + margin
  }
  result
}

.poolJaspJoint <- function(rows, completeDf, conf.level, label) {
  k <- length(rows[[1L]]$termIds)
  if (k == 1L) {
    scalar <- .poolJaspScalar(vapply(rows, function(row) row$estimates[1L], 0),
                              vapply(rows, function(row) sqrt(row$covariance[1L, 1L]), 0),
                              completeDf, NULL, label)
    f <- scalar$t^2
    if (!is.finite(f))
      stop("The joint test is outside the numerical range for ", label, ".", call. = FALSE)
    return(list(F = f, df1 = k, df2 = scalar$df, p = scalar$p, method = "Rubin"))
  }
  q <- do.call(cbind, lapply(rows, `[[`, "estimates"))
  u <- array(unlist(lapply(rows, `[[`, "covariance"), use.names = FALSE), dim = c(k, k, length(rows)))
  d1 <- .poolJaspD1(q, u, completeDf, label)
  list(F = d1$F, df1 = k, df2 = d1$v,
       p = stats::pf(d1$F, k, d1$v, lower.tail = FALSE), method = "D1")
}

.poolJaspD1 <- function(q, u, completeDf, hypothesisId) {
  # Apply the same change of units to every imputation and the zero null.
  # D1 is invariant to this rescaling. It keeps the solves well scaled.
  scale <- sqrt(diag(apply(u, c(1L, 2L), mean)))
  q <- q / scale
  u <- .scaleJaspCovariance(u, scale)
  # The numerical kernel used by mice::D1; testConstraints() differentiates even identity constraints.
  d1 <- utils::getFromNamespace(".D1", "mitml")(Qhat = q, Uhat = u, df.com = completeDf)
  if (!is.finite(d1$F) || d1$F < 0 || !is.finite(d1$v) || d1$v <= 0)
    stop("Finite-df D1 is undefined for hypothesis ", hypothesisId, " with ",
         nrow(q), " coefficients and ", ncol(q), " imputations.", call. = FALSE)
  list(F = drop(d1$F), v = d1$v)
}

.scaleJaspCovariance <- function(covariance, scale) {
  sweep(sweep(covariance, 1L, scale, "/"), 2L, scale, "/")
}

.readJaspPoolingJobs <- function(result) {
  if (is.character(result) && length(result) == 1L)
    result <- jsonlite::fromJSON(result, simplifyVector = FALSE)
  if (!is.list(result) || anyDuplicated(names(result)) || !identical(result[["status"]], "complete"))
    stop("The JASP analysis did not complete successfully.")

  tables <- Filter(function(node) !is.null(node[["schema"]]), .jaspPoolingNodes(result[["results"]], "collection"))
  fields <- function(table) vapply(table[["schema"]][["fields"]], `[[`, "", "name")
  manifests <- Filter(function(table) "jaspPoolingFormat" %in% fields(table), tables)
  descriptors <- list()
  for (table in tables) {
    markers <- lapply(table[["data"]], `[[`, ".miPooling")
    markers <- Filter(function(x) !is.null(x) && !identical(x, "") && !identical(x, "."), markers)
    if (!length(markers)) next
    if (length(markers) != 1L || ".miPooling" %in% fields(table))
      stop("Expected one hidden pooling descriptor on ", table$name, ".")
    descriptors[[length(descriptors) + 1L]] <- list(sourceTable = table$name, descriptor = markers[[1L]])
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
    for (recipe in descriptor$outputs) {
      if (!is.list(recipe) || anyDuplicated(names(recipe)) ||
          !all(names(recipe) %in% c("id", "rule", "keys", "identity", "carry", "inputs", "columns", "where", "expectedKeys",
                                    if (version == 3L) "display")))
        stop("Invalid pooling output recipe on table ", tableId, ".")
      id <- .jaspPoolingString(recipe$id, "output ID")
      if (id %in% names(jobs))
        stop("Duplicate pooling output ID ", id, ".")
      jobs[[id]] <- .readJaspPoolingRecipe(matches[[1L]], recipe, id, version)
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
  if (!length(keys) || !setequal(names(inputs), kind$inputs) || !length(columns) ||
      !all(columns %in% names(kind$statistics)) || length(intersect(names(carry), names(columns))))
    stop("Invalid keys, input bindings, or output columns for ", id, ".")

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
  getValues <- function(row, fields) lapply(fields, function(field) .jaspPoolingValue(row[[field]], field))
  if (!is.null(where))
    rows <- Filter(function(row) identical(getValues(row, where$field)[[1L]], where$value), rows)
  keyIds <- vapply(rows, function(row) .jaspPoolingKey(getValues(row, keys)), "", USE.NAMES = FALSE)
  if (anyDuplicated(keyIds))
    stop("Duplicate row key for ", id, ".")
  expected <- recipe$expectedKeys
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
  } else {
    # Sort on the source values so numeric IDs appear in numeric order. The
    # encoded ID breaks ties in mixed-type columns (for instance 1 and "1").
    sortKeys <- lapply(keys, function(field) {
      unlist(lapply(rows, `[[`, field), use.names = FALSE)
    })
    expected <- if (length(rows)) keyIds[do.call(order, c(unname(sortKeys), list(keyIds, method = "radix")))] else character()
  }
  rows <- rows[match(expected, keyIds)]

  operands <- lapply(rows, function(row) {
    values <- Map(function(field, optional) {
      if (optional) .jaspPoolingOptionalNumber(row[[field]], field) else .jaspPoolingValue(row[[field]], field)
    }, inputs, names(inputs) %in% kind$optionalInputs)
    if ("completeDf" %in% kind$inputs && (!is.numeric(values$completeDf) || values$completeDf <= 0))
      stop("Complete-data degrees of freedom must be positive for ", id, ".")
    values <- kind$read(values, id)
    values$identity <- getValues(row, identity)
    values
  })

  bindingOrder <- function(x) if (length(x)) x[order(names(x), method = "radix")] else x
  declaration <- list(version = version, table = table$name, rule = rule, keys = keys, display = recipe[["display"]],
                      identity = identity, inputs = bindingOrder(inputs), carry = bindingOrder(carry),
                      columns = bindingOrder(columns), where = where,
                      expectedKeys = if (!is.null(recipe$expectedKeys)) expected)
  list(declaration = declaration, keys = expected, rows = operands, rule = rule, columns = columns,
       carry = lapply(carry, function(field) {
         if (length(rows)) return(unlist(lapply(rows, function(row) getValues(row, field)), use.names = FALSE))
         type <- if (field %in% fields) table$schema$fields[[match(field, fields)]]$type
         if (identical(type, "integer")) integer() else if (isTRUE(type %in% c("number", "pvalue"))) numeric() else character()
       }))
}

.readJaspJointOperands <- function(values, id) {
  array <- function(value, label) {
    result <- jsonlite::parse_json(.jaspPoolingString(value, label))
    if (!is.list(result) || !is.null(names(result)))
      stop("Expected a JSON array for ", label, " in ", id, ".")
    result
  }
  number <- function(value) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value))
      stop("Invalid numerical joint-test operand for ", id, ".")
    value
  }
  terms <- .jaspPoolingNames(array(values$termIds, "tested term IDs"), "tested term IDs")
  k <- length(terms)
  q <- vapply(array(values$estimates, "joint estimates"), number, 0)
  u <- array(values$covariance, "joint covariance")
  if (!k || length(q) != k || length(u) != k)
    stop("Joint estimates and covariance must match the tested terms for ", id, ".")
  u <- t(vapply(u, function(row) {
    if (!is.list(row) || !is.null(names(row)) || length(row) != k)
      stop("Incomplete joint covariance matrix for ", id, ".")
    vapply(row, number, 0)
  }, numeric(k)))
  if (any(diag(u) <= 0))
    stop("Joint covariance must have positive variances for ", id, ".")
  correlation <- .scaleJaspCovariance(u, sqrt(diag(u)))
  if (!isSymmetric(correlation) || inherits(try(chol(correlation), silent = TRUE), "try-error"))
    stop("Joint covariance must be symmetric and positive definite for ", id, ".")
  order <- order(terms, method = "radix")
  list(termIds = terms[order], estimates = q[order], covariance = u[order, order, drop = FALSE],
       completeDf = values$completeDf)
}

# Fisher z of the signed square root, without subtracting a rounded root from 1.
.jaspFisherRoot <- function(r2) {
  sign(r2) * (log1p(sqrt(abs(r2))) - log1p(-abs(r2)) / 2)
}

# Each rule owns its operand reader, statistics, and numerical routine.
.jaspPoolingRules <- list(
  rubinScalar = list(
    inputs = c("estimate", "stdError", "completeDf"),
    statistics = list(estimate = 0, se = 0, t = 0, df = 0, p = 0, lower = 0, upper = 0),
    read = function(values, id) {
      if (!is.numeric(values$estimate) || !is.numeric(values$stdError) || values$stdError <= 0)
        stop("Expected a numeric estimate and positive standard error for ", id, ".")
      values
    },
    pool = function(rows, df, level, label) {
      .poolJaspScalar(vapply(rows, `[[`, 0, "estimate"), vapply(rows, `[[`, 0, "stdError"), df, level, label)
    }
  ),
  jointZero = list(
    inputs = c("termIds", "estimates", "covariance", "completeDf"),
    statistics = list(F = 0, df1 = 0L, df2 = 0, p = 0, method = ""),
    read = .readJaspJointOperands, pool = .poolJaspJoint
  ),
  meanPoint = list(
    inputs = "estimate", optionalInputs = "estimate", allowMissing = TRUE,
    statistics = list(estimate = 0),
    read = function(values, id) values,
    pool = function(rows, df, level, label) {
      list(estimate = mean(vapply(rows, `[[`, 0, "estimate")))
    }
  ),
  commonValue = list(
    inputs = "estimate", statistics = list(estimate = 0),
    read = function(values, id) {
      if (!is.numeric(values$estimate)) stop("Expected a numeric value for ", id, ".")
      values
    },
    pool = function(rows, df, level, label) {
      x <- vapply(rows, `[[`, 0, "estimate")
      if (any(x != x[1L])) stop("Imputations differ on the common value for ", label, ".")
      list(estimate = x[1L])
    }
  ),
  rmsPoint = list(
    inputs = "estimate", statistics = list(estimate = 0),
    read = function(values, id) {
      if (!is.numeric(values$estimate) || values$estimate < 0)
        stop("Expected a nonnegative scale for ", id, ".")
      values
    },
    pool = function(rows, df, level, label) {
      x <- vapply(rows, `[[`, 0, "estimate")
      scale <- max(x)
      list(estimate = if (scale == 0) 0 else scale * sqrt(mean((x / scale)^2)))
    }
  ),
  adjustedFisherR2 = list(
    inputs = "estimate", statistics = list(estimate = 0), allowMissing = TRUE,
    read = function(values, id) {
      if (!is.numeric(values$estimate) || values$estimate > 1)
        stop("Expected adjusted R-squared at or below one for ", id, ".")
      values
    },
    pool = function(rows, df, level, label) {
      x <- vapply(rows, `[[`, 0, "estimate")
      estimate <- NA_real_
      if (all(x == 1)) {
        estimate <- 1
      } else if (all(abs(x) < 1)) {
        r <- tanh(mean(.jaspFisherRoot(x)))
        # mice squares this signed root. Only report it when squaring preserves its sign.
        if (r >= 0) estimate <- r^2
      }
      list(estimate = estimate)
    }
  ),
  fisherR2 = list(
    inputs = "R2", allowMissing = TRUE,
    statistics = list(R = 0, R2 = 0),
    read = function(values, id) {
      if (!is.numeric(values$R2) || values$R2 < 0 || values$R2 > 1)
        stop("Expected R-squared between zero and one for ", id, ".")
      values
    },
    pool = function(rows, df, level, label) {
      r2 <- vapply(rows, `[[`, 0, "R2")
      if (any(r2 == 1)) {
        r <- if (all(r2 == 1)) 1 else NA_real_
      } else {
        r <- tanh(mean(.jaspFisherRoot(r2)))
      }
      list(R = r, R2 = r^2)
    }
  )
)

# Compatibility for unmarked version 1 linear regression envelopes.
.readJaspPoolingV1 <- function(tables) {
  readRows <- function(id, strings, numbers = character()) {
    matches <- Filter(function(table) isTRUE(grepl(paste0("(^|_)", id, "$"), table$name)), tables)
    if (length(matches) != 1L || identical(matches[[1L]]$status, "error"))
      stop("No pooling metadata descriptor or complete version 1 pooling tables were found.")
    table <- matches[[1L]]
    types <- stats::setNames(c(rep(list(""), length(strings)), rep(list(0), length(numbers))),
                            c(strings, numbers))
    as.data.frame(lapply(names(types), function(field) {
      vapply(table$data, `[[`, types[[field]], field, USE.NAMES = FALSE)
    }) |> stats::setNames(names(types)))
  }
  models <- readRows("miModels", c("analysis", "modelId", "model", "scale", "specification", "hypothesisIds"),
                     c("schemaVersion", "modelOrder", "completeDf", "coefficientCount"))
  if (!nrow(models) || !all(models$schemaVersion == 1))
    stop("No pooling metadata descriptor was found. Only version 1 envelopes can be read without a descriptor.")
  terms <- readRows("miCoefficients", c("modelId", "termId", "name"), c("termOrder", "estimate", "stdError"))
  covariance <- readRows("miCovariance", c("modelId", "rowTermId", "columnTermId"), "covariance")
  tests <- readRows("miHypotheses", c("hypothesisId", "role", "modelId", "referenceModelId", "termIds"),
                    c("df1", "df2"))

  if (!nrow(models) || anyDuplicated(models$modelId) || anyDuplicated(models$modelOrder) ||
      length(unique(models$analysis)) != 1L ||
      !all(models$scale == "unstandardized") ||
      !all(is.finite(models$completeDf) & models$completeDf > 0 & models$completeDf %% 1 == 0) ||
      !all(c(terms$modelId, covariance$modelId, tests$modelId) %in% models$modelId))
    stop("Invalid model metadata or complete-data degrees of freedom.")
  models <- models[order(models$modelOrder), ]
  rownames(models) <- models$modelId

  byModel <- lapply(models$modelId, function(id) {
    coefs <- terms[terms$modelId == id, ]
    coefs <- coefs[order(coefs$termOrder), ]
    ids <- coefs$termId
    if (!length(ids) || length(ids) != models[id, "coefficientCount"] ||
        anyDuplicated(ids) || anyDuplicated(coefs$termOrder) ||
        !all(is.finite(coefs$estimate) & is.finite(coefs$stdError) & coefs$stdError > 0))
      stop("Missing, duplicated, or unestimable coefficients for model ", id, ".")
    cov <- covariance[covariance$modelId == id, ]
    index <- cbind(match(cov$rowTermId, ids), match(cov$columnTermId, ids))
    if (nrow(cov) != length(ids)^2 || anyNA(index) || anyDuplicated(index, MARGIN = 1L) ||
        !all(is.finite(cov$covariance)))
      stop("Incomplete or invalid covariance for model ", id, ".")
    within <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
    within[index] <- cov$covariance
    if (any(diag(within) <= 0) || any(abs(sqrt(diag(within)) / coefs$stdError - 1) > sqrt(.Machine$double.eps)))
      stop("Coefficient variances do not match standard errors for model ", id, ".")
    correlation <- .scaleJaspCovariance(within, coefs$stdError)
    if (!isSymmetric(correlation) || inherits(try(chol(correlation), silent = TRUE), "try-error"))
      stop("Invalid coefficient covariance matrix for model ", id, ".")
    expected <- jsonlite::parse_json(models[id, "hypothesisIds"], simplifyVector = TRUE)
    if (!identical(sort(as.character(expected)), sort(tests$hypothesisId[tests$modelId == id])))
      stop("Missing or unexpected hypothesis identifiers for model ", id, ".")
    list(label = models[id, "model"], completeDf = models[id, "completeDf"],
         coefficients = coefs, covariance = within)
  }) |> stats::setNames(models$modelId)

  blockTests <- tests$role == "blockChange"
  previousIds <- c("", head(models$modelId, -1L))[match(tests$modelId[blockTests], models$modelId)]
  if (anyDuplicated(tests$hypothesisId) || !all(tests$role %in% c("overall", "blockChange")) ||
      !all(tests$referenceModelId[!blockTests] == "") ||
      !all(nzchar(previousIds) & tests$referenceModelId[blockTests] == previousIds))
    stop("Invalid model hypothesis identifiers.")
  tests <- tests[order(match(tests$modelId, models$modelId), tests$role, tests$hypothesisId), ]
  rownames(tests) <- tests$hypothesisId
  tests$termIds <- lapply(seq_len(nrow(tests)), function(i) {
    model <- byModel[[tests$modelId[i]]]
    ids <- jsonlite::parse_json(tests$termIds[i], simplifyVector = TRUE)
    if (!is.character(ids) || !length(ids) || anyDuplicated(ids) ||
        !all(ids %in% model$coefficients$termId) ||
        !isTRUE(tests$df1[i] == length(ids)) || !isTRUE(tests$df2[i] == model$completeDf))
      stop("Invalid coefficient membership or degrees of freedom for hypothesis ", tests$hypothesisId[i], ".")
    sort(ids)
  })
  job <- function(rule, rows, keys, columns, carry) {
    list(declaration = list(version = 1L), rule = rule, rows = rows, keys = keys,
         columns = columns, carry = carry)
  }
  identity <- function(id) as.list(models[id, setdiff(names(models), "model")])
  scalars <- do.call(rbind, lapply(byModel, function(model) {
    data.frame(model = model$label, model$coefficients)
  }))
  scalarRows <- lapply(seq_len(nrow(scalars)), function(i) {
    row <- scalars[i, ]
    list(estimate = row$estimate, stdError = row$stdError, completeDf = byModel[[row$modelId]]$completeDf,
         identity = identity(row$modelId))
  })
  scalarKeys <- vapply(seq_len(nrow(scalars)), function(i) .jaspPoolingKey(as.list(scalars[i, c("modelId", "termId")])), "")
  coefficients <- job("rubinScalar", scalarRows, scalarKeys,
                      c(unstandCoeff = "estimate", SE = "se", t = "t", df = "df", p = "p", lower = "lower", upper = "upper"),
                      as.list(scalars[c("model", "modelId", "name", "termId")]))
  joint <- function(role) {
    selected <- tests[tests$role == role, ]
    rows <- lapply(seq_len(nrow(selected)), function(i) {
      test <- selected[i, ]
      model <- byModel[[test$modelId]]
      terms <- test$termIds[[1L]]
      idx <- match(terms, model$coefficients$termId)
      covariance <- model$covariance[terms, terms, drop = FALSE]
      if (length(terms) == 1L)
        covariance[1L, 1L] <- model$coefficients$stdError[idx]^2
      list(termIds = terms, estimates = model$coefficients$estimate[idx], covariance = covariance,
           completeDf = model$completeDf, identity = c(identity(test$modelId), reference = test$referenceModelId))
    })
    carry <- as.list(selected[c("modelId", "hypothesisId", "referenceModelId")])
    carry <- c(list(model = vapply(selected$modelId, function(id) byModel[[id]]$label, "", USE.NAMES = FALSE)), carry)
    statistics <- c("F", "df1", "df2", "p", "method")
    job("jointZero", rows, selected$hypothesisId, stats::setNames(statistics, statistics), carry)
  }
  list(coefficients = coefficients, overall = joint("overall"), blockChange = joint("blockChange"))
}
