# Prototype of jaspBase's table API. See examples/mi-pooling.md for the port.
mi <- function(stat, term = NULL, pool = NULL, test = NULL, ref = NULL, level = NULL, adjusted = NULL, threshold = NULL,
               from = NULL, operation = NULL, first = NULL) {
  list(stat = stat, term = term, pool = pool, test = test, ref = ref, level = level, adjusted = adjusted, threshold = threshold,
       from = from, operation = operation, first = first)
}

miModel <- function(id) structure(id, class = "miModelReference")

# Both toggle directions must invalidate the tables' hidden metadata, including
# tables created while capture is off. Leave the underlying model cache alone.
miCapture <- function(parent, option = NULL, enabled) {
  attr(parent, "miModels") <- NULL
  attr(parent, "miCaptureOption") <- option
  attr(parent, "miCaptureEnabled") <- isTRUE(enabled)
  parent
}

registerMiModel <- function(parent, id, fit, label = id, weighted = !is.null(fit$weights), referenceOnly = FALSE) {
  models <- attr(parent, "miModels", exact = TRUE)
  if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(trimws(id)) ||
      !is.character(label) || length(label) != 1L || is.na(label) || !nzchar(trimws(label)))
    stop("Supply a nonempty model ID and label.")
  if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted) ||
      !is.logical(referenceOnly) || length(referenceOnly) != 1L || is.na(referenceOnly))
    stop("weighted and referenceOnly must each be TRUE or FALSE.")
  if (id %in% names(models) || label %in% vapply(models, `[[`, "", "label"))
    stop("Pooling requires distinct model IDs and labels.")
  if (!inherits(fit, "lm") || inherits(fit, "glm"))
    stop("The mock supports ordinary linear models.")

  beta <- stats::coef(fit)
  terms <- jaspBase::decodeColNames(names(beta))
  df <- stats::df.residual(fit)
  if (!length(beta) || length(terms) != length(beta) || anyNA(terms) || any(!nzchar(terms)) || anyDuplicated(terms))
    jaspBase::.quitAnalysis(gettextf("Model %s cannot be pooled. Its coefficients must have distinct, nonempty names.", label))
  if (length(df) != 1L || !is.finite(df) || df <= 0)
    jaspBase::.quitAnalysis(gettextf("Model %s cannot be pooled. Its residual degrees of freedom must be positive.", label))
  summaryCoefs <- stats::coef(summary(fit))
  se <- summaryCoefs[, "Std. Error"]
  if (!identical(names(beta), rownames(summaryCoefs)) || any(!is.finite(beta)) ||
      any(!is.finite(se)) || any(se <= 0))
    jaspBase::.quitAnalysis(gettextf("Model %s cannot be pooled. Each coefficient needs a finite estimate and a finite, positive SE.", label))

  models[[id]] <- list(id = id, label = label, beta = beta, terms = terms, df = df, se = se,
                       fit = fit, referenceOnly = referenceOnly,
                       fisherR2 = !weighted && "(Intercept)" %in% terms)
  attr(parent, "miModels") <- models
  parent
}

# The extra parent argument opts a table into this API. Other module tables
# still use the unmodified jaspBase constructor and its original defaults.
createJaspTable <- function(..., parent = NULL, perFitFootnotes = FALSE) {
  if (is.null(parent)) return(jaspBase::createJaspTable(...))
  models <- attr(parent, "miModels", exact = TRUE)
  option <- attr(parent, "miCaptureOption", exact = TRUE)
  table <- .miTable$new(..., models = models, perFitFootnotes = perFitFootnotes,
                        capture = isTRUE(attr(parent, "miCaptureEnabled", exact = TRUE)))
  if (!is.null(option)) table$dependOn(option)
  table
}

# Store the descriptor once in a native hidden column. A replacement starts a
# new capture, and a later row binding failure can update the existing marker.
.miTable <- R6::R6Class("miTable", inherit = jaspBase:::jaspTableR, cloneable = FALSE,
  private = list(models = NULL, annotations = list(), invisibleFields = character(), plan = NULL, contrasts = NULL,
    capture = FALSE, perFitFootnotes = FALSE, scaledCrossproduct = NULL, hidden = character(),
    gramModels = character(), hasData = FALSE,
    declareHidden = function(fields) {
      for (field in setdiff(fields, private$hidden))
        super$addColumnInfo(name = field, type = .miHiddenType(field))
      private$hidden <- union(private$hidden, fields)
    },
    markTable = function() {
      metadata <- list(.miPooling = private$plan$descriptor)
      # Keep model identities for run matching even on an invalid model table.
      modelTable <- any(vapply(private$annotations, function(a) is.list(a) && identical(a$stat, "model"), FALSE))
      if (modelTable && length(private$models))
        metadata$.miModels <- as.character(jsonlite::toJSON(lapply(private$models, `[[`, "terms")))
      if (private$perFitFootnotes) metadata$.miPerFitFootnotes <- "true"
      private$declareHidden(names(metadata))
      for (field in names(metadata)) private$setField(field, metadata[[field]])
    },
    failedPlan = function(message) {
      list(descriptor = as.character(jsonlite::toJSON(
        list(version = 3L, error = jaspBase::decodeColNames(message)), auto_unbox = TRUE)))
    },
    checkDeclarationOrder = function() {
      if (private$capture && private$hasData) {
        private$plan <- private$failedPlan("Declare pooling roles and table options before filling the table, or refill it with setData().")
        private$markTable()
      }
    },
    compile = function() {
      roles <- .miColumnRoles(private$annotations)
      if ("model" %in% roles) {
        if (!is.null(private$contrasts))
          .miDeclarationError("A contrast family uses row estimates, SEs and df. Leave its model role and scaledCrossproduct undeclared.")
        if (!length(private$models)) .miDeclarationError("Register the model before creating its pooling table.")
        return(.miTablePlan(private$annotations, private$models, private$scaledCrossproduct, roles, private$invisibleFields))
      }
      if (!is.null(private$scaledCrossproduct)) .miDeclarationError("Collinearity requires a model column.")
      descriptor <- if (is.null(private$contrasts)) .miPlainDescriptor(private$annotations, private$invisibleFields)
                    else .miContrastDescriptor(private$annotations, private$contrasts, private$invisibleFields)
      list(descriptor = descriptor)
    },
    write = function(data, replace, rowNames, miKey, miScale) {
      if (replace) {
        private$plan <- NULL
        private$gramModels <- character()
      }
      mark <- FALSE
      if (private$capture && length(private$annotations) && .miHasRows(data)) {
        failure <- tryCatch({
          if (is.null(private$plan)) {
            private$plan <- private$compile()
            private$declareHidden(private$plan$hidden)
            mark <- TRUE
          }
          if (!is.null(private$plan$modelColumn)) {
            bound <- .miBindModelRows(data, replace, private$plan, miKey, miScale, private$gramModels)
            data <- bound$data
            private$gramModels <- bound$gramModels
          }
          NULL
        }, error = identity)
        if (!is.null(failure)) {
          # Capture is optional. Preserve the native data, even if a module
          # declaration or an individual row cannot be bound to the model.
          private$plan <- private$failedPlan(conditionMessage(failure))
          mark <- TRUE
        }
      }

      if (replace) super$setData(data) else super$addRows(data, rowNames)
      if (replace) private$hasData <- FALSE
      if (private$capture && .miHasRows(data)) private$hasData <- TRUE
      if (mark) private$markTable()
      invisible(NULL)
    }),
  public = list(
    initialize = function(title = "", data = NULL, ..., models = NULL, capture = FALSE, perFitFootnotes = FALSE) {
      super$initialize(title = title, data = data, ...)
      private$hasData <- capture && .miHasRows(data)
      private$capture <- capture
      private$perFitFootnotes <- perFitFootnotes
      private$models <- models
    },
    addColumnInfo = function(name = NULL, ..., mi = NULL, visible = TRUE) {
      if (visible) super$addColumnInfo(name = name, ...)
      if (private$capture && !is.null(mi)) {
        # Native unnamed columns are valid, but pooling needs a stable name.
        field <- if (is.character(name) && length(name) == 1L && !is.na(name) && nzchar(name)) name else ""
        private$annotations <- c(private$annotations, setNames(list(mi), field))
        if (!visible) private$invisibleFields <- c(private$invisibleFields, field)
        private$checkDeclarationOrder()
      }
      invisible(NULL)
    },
    mi = function(family = NULL, adjust = "none", null = 0, scaledCrossproduct = NULL) {
      if (!is.null(scaledCrossproduct)) private$scaledCrossproduct <- scaledCrossproduct
      if (is.null(scaledCrossproduct) || !missing(family) || !missing(adjust) || !missing(null))
        private$contrasts <- list(family = family, adjust = adjust, null = null)
      private$checkDeclarationOrder()
    },
    setData = function(data, miKey = NULL, miScale = NULL)
      private$write(data, TRUE, NULL, miKey, miScale),
    addRows = function(rows, rowNames = NULL, miKey = NULL, miScale = NULL)
      private$write(rows, FALSE, rowNames, miKey, miScale)
  )
)

.miHasRows <- function(data) {
  if (!is.null(dim(data))) return(nrow(data) > 0L)
  if (is.list(data)) return(any(lengths(data) > 0L))
  length(data) > 0L
}

.miTableFieldTypes <- c(
  .miPooling = "string", .miModels = "string", .miPerFitFootnotes = "string",
  .miModelId = "string", .miTermId = "string", .miCompleteDf = "integer",
  .miRole = "string", .miRow = "string", .miScale = "string", .miBeta = "number", .miGram = "string",
  .miHypothesisId = "string", .miReferenceModelId = "string", .miTermIds = "string",
  .miEstimates = "string", .miCovariance = "string", .miLogLik = "number", .miReferenceLogLik = "number",
  .miTestDf = "number"
)

.miHiddenType <- function(field) {
  type <- unname(.miTableFieldTypes[field])
  if (is.na(type)) "string" else type
}

.miDynamicFieldNames <- function(candidates, reserved) {
  reserved <- c(reserved, ".isNewGroup", ".isNewSubGroup", ".rowLevel", ".footnotes", names(.miTableFieldTypes))
  decoded <- jaspBase::decodeColNames(unname(candidates))
  aliases <- which(candidates %in% reserved | decoded %in% reserved | duplicated(candidates) | duplicated(decoded))
  if (length(aliases)) {
    used <- unique(c(reserved, candidates[-aliases], decoded[-aliases]))
    candidates[aliases] <- tail(make.unique(c(used, paste0("column.", aliases))), length(aliases))
  }
  candidates
}

# setData consumes columns. addRows accepts a data frame, a single named row,
# or a list of rows whose outer names identify the native rows.
.miBindModelRows <- function(data, replace, plan, miKey, miScale, gramModels) {
  columns <- is.data.frame(data) || (replace && (is.list(data) || is.matrix(data)))
  if (is.matrix(data)) {
    if (!replace) .miDeclarationError("Supply model rows in a data frame or a named list of rows.")
    data <- as.data.frame(data, stringsAsFactors = FALSE, optional = TRUE)
  }
  batch <- !columns && is.list(data) && any(lengths(data) > 1L)
  n <- if (is.data.frame(data)) nrow(data) else if (columns) max(lengths(data)) else if (batch) length(data) else 1L
  if (!is.null(miKey) && length(miKey) != n) .miDeclarationError("Supply one pooling row key per row.")
  if (!is.null(miScale) && length(miScale) != n) .miDeclarationError("Supply one correlation scale per row.")

  metadata <- vector("list", n)
  for (i in seq_len(n)) {
    row <- if (batch) data[[i]] else data
    cell <- function(field) if (columns) row[[field]][i] else row[[field]]
    label <- as.character(cell(plan$modelColumn))
    if (length(label) != 1L || is.na(label) || !label %in% names(plan$blocks))
      .miDeclarationError("Expected a registered model label in column ", plan$modelColumn, ".")
    block <- plan$blocks[[label]]
    if (isTRUE(plan$design)) {
      gram <- if (label %in% gramModels) "" else block$gram
      gramModels <- union(gramModels, label)
      metadata[[i]] <- list(.miModelId = block$id, .miGram = gram)
    } else {
      key <- if (!is.null(miKey)) miKey[i] else if (!is.null(plan$idColumn)) cell(plan$idColumn)
      metadata[[i]] <- .miModelRow(plan, block, label, key, miScale[i])
    }
  }
  if (columns) {
    for (field in unique(unlist(lapply(metadata, names), use.names = FALSE))) {
      missing <- if (.miHiddenType(field) == "string") "" else NA_real_
      data[[field]] <- vapply(metadata, function(row) if (is.null(row[[field]])) missing else row[[field]], missing)
    }
  } else if (batch) {
    data <- Map(function(row, extra) c(as.list(row), extra), data, metadata)
  } else data <- c(as.list(data), metadata[[1L]])
  list(data = data, gramModels = gramModels)
}

.miModelRow <- function(plan, block, label, key, scale) {
  if (is.null(plan$idColumn) && is.null(key)) return(block[[1L]])
  key <- as.character(key)
  if (length(key) != 1L || is.na(key) || !nzchar(key))
    .miDeclarationError("Supply a stable row ID or miKey for model ", label, ".")
  if (isTRUE(plan$correlation)) {
    if (!is.character(scale) || length(scale) != 1L || is.na(scale) ||
        !scale %in% c("signed", "magnitude", "ambiguous", "redundant", "unsupportedFit"))
      .miDeclarationError("Supply a valid correlation miScale for model ", label, ", row ", key, ".")
    return(list(.miModelId = block$id, .miTermId = jaspBase::decodeColNames(key),
                .miScale = if (block$fisherR2) scale else "unsupportedFit"))
  }
  bound <- block[[key]]
  if (is.null(bound) && !is.null(plan$idColumn)) {
    # A table may already display the decoded term ID or the machine ANOVA row ID.
    stable <- vapply(block, function(row) if (is.null(row$.miTermId)) row$.miRow else row$.miTermId, "")
    if (key %in% stable) bound <- block[[match(key, stable)]]
  }
  if (is.null(bound))
    .miDeclarationError("Unknown pooling row in model ", label, ": ", key, ". Supply its stable miKey.")
  bound
}

# model.frame.lm can reevaluate the original call when its frame was omitted.
# Use inputs retained at fitting time, including the recorded factor contrasts.
.miFitResponse <- function(model) {
  fit <- model$fit
  if (!is.null(fit[["y"]])) return(as.numeric(fit[["y"]]))
  if (!is.null(fit[["model"]])) return(as.numeric(stats::model.response(fit[["model"]])))
  .miDeclarationError("Model ", model$id, " must retain its response for this comparison. Fit with model = TRUE or y = TRUE.")
}

.miFitDesign <- function(model) {
  fit <- model$fit
  if (!is.null(fit[["x"]])) return(fit[["x"]])
  if (!is.null(fit[["model"]])) return(stats::model.matrix(fit$terms, fit[["model"]], contrasts.arg = fit$contrasts))
  .miDeclarationError("Model ", model$id, " must retain its design for this comparison. Fit with model = TRUE or x = TRUE.")
}

.miJointRow <- function(model, reference, role) {
  fit <- model$fit
  id <- if (is.null(reference)) "" else reference$id
  skip <- list(.miRole = "skip", .miHypothesisId = "", .miReferenceModelId = id,
    .miTermIds = "[]", .miEstimates = "[]", .miCovariance = "[]",
    .miLogLik = NA_real_, .miReferenceLogLik = NA_real_, .miTestDf = 0L)
  if (identical(id, model$id) || (is.null(reference) && identical(unname(model$terms), "(Intercept)")))
    return(skip)
  response <- .miFitResponse(model)
  if (is.null(reference)) {
    # The native omnibus and first-block tests use an intercept-only (or zero)
    # baseline fitted to the same observations, weights and offsets.
    baseline <- data.frame(y = response, w = 1, off = 0)
    if (!is.null(fit$weights)) baseline$w <- fit$weights
    if (!is.null(fit$offset)) baseline$off <- fit$offset
    intercept <- "(Intercept)" %in% model$terms
    referenceFit <- stats::lm(if (intercept) y ~ 1 else y ~ 0, data = baseline,
                              weights = baseline$w, offset = baseline$off)
    tested <- setdiff(model$terms, "(Intercept)")
  } else {
    referenceFit <- reference$fit
    tested <- setdiff(model$terms, reference$terms)
    reduced <- .miFitDesign(reference)
    full <- .miFitDesign(model)
    if (!identical(rownames(reduced), rownames(full)))
      .miDeclarationError("The comparison fits must use the same observations.")
    if (!identical(.miFitResponse(reference), response))
      .miDeclarationError("The comparison fits must use the same response values.")
    # lm() represents omitted weights and offsets as NULL.
    sameValues <- function(x, y, default) {
      if (is.null(x)) return(all(y == default))
      if (is.null(y)) return(all(x == default))
      identical(as.numeric(x), as.numeric(y))
    }
    if (!sameValues(referenceFit$weights, fit$weights, 1))
      .miDeclarationError("The comparison fits must use the same weights.")
    if (!sameValues(referenceFit$offset, fit$offset, 0))
      .miDeclarationError("The comparison fits must use the same offsets.")
    index <- match(reference$terms, model$terms)
    sameColumns <- !anyNA(index) && identical(as.vector(reduced), as.vector(full[, index, drop = FALSE]))
    if (!sameColumns) {
      # Factor interactions can be recoded when a new block adds main effects.
      # Nested spaces still yield a likelihood ratio, but a subset of the full
      # coefficients need not represent its restrictions.
      if (!is.null(fit$weights)) {
        full <- full * sqrt(fit$weights)
        reduced <- reduced * sqrt(fit$weights)
      }
      if (qr(cbind(full, reduced), tol = fit$qr$tol)$rank != fit$rank)
        .miDeclarationError("The comparison model is not nested in ", model$id, ".")
      tested <- character()
    }
  }
  fullLL <- stats::logLik(fit)
  reducedLL <- stats::logLik(referenceFit)
  testDf <- attr(fullLL, "df") - attr(reducedLL, "df")
  if (testDf == 0L) return(skip)
  index <- match(tested, model$terms)
  covariance <- if (!length(index)) numeric() else if (length(index) == 1L) matrix(model$se[index]^2, 1L, 1L)
                else stats::vcov(fit)[index, index, drop = FALSE]
  list(.miRole = role, .miHypothesisId = paste(model$id, role, sep = ":"),
       .miLogLik = as.numeric(fullLL), .miReferenceLogLik = as.numeric(reducedLL),
       .miTestDf = testDf,
       .miReferenceModelId = id, .miTermIds = as.character(jsonlite::toJSON(tested)),
       .miEstimates = as.character(jsonlite::toJSON(unname(model$beta[index]), digits = I(17))),
       .miCovariance = as.character(jsonlite::toJSON(unname(covariance), digits = I(17))))
}

.miReference <- function(ref, i, displayed, models) {
  if (inherits(ref, "miModelReference")) {
    reference <- models[[as.character(ref)]]
    if (is.null(reference)) .miDeclarationError("Unregistered comparison model: ", ref)
    return(reference)
  }
  if (identical(ref, "first")) return(displayed[[1L]])
  if (identical(ref, "previous")) return(if (i > 1L) displayed[[i - 1L]])
  .miDeclarationError("Specify 'first', 'previous', or miModel(id) as the comparison reference.")
}

.miDeclarationError <- function(...) {
  stop(errorCondition(paste0(...), class = "jaspMiDeclarationError", call = NULL))
}

.miGenericRecipes <- function(annotations, keys, carry, labels, identity = NULL, expectedKeys = NULL, missing = NULL) {
  generic <- Filter(function(a) identical(a$stat, "gen"), annotations)
  lapply(names(generic), function(field) {
    a <- generic[[field]]
    method <- if (is.null(a$pool)) "mean" else a$pool
    if (!is.character(method) || length(method) != 1L || !method %in% c("mean", "rms", "common") ||
        any(!vapply(a[setdiff(names(a), c("stat", "pool", "threshold"))], is.null, FALSE)))
      .miDeclarationError("gen accepts mean, rms or common on column ", field, ".")
    rule <- switch(method, mean = "meanPoint", rms = "rmsPoint", common = "commonValue")
    display <- list(labels = labels, cells = setNames(list(field), field))
    recipe <- list(id = field, rule = rule, keys = keys, carry = carry,
                   inputs = list(estimate = field), columns = setNames(list("estimate"), field), display = display)
    if (!is.null(a$threshold)) {
      bounds <- a$threshold
      if (method != "mean" || !is.numeric(bounds) || !is.null(dim(bounds)) ||
          !length(bounds) %in% 1:2 || any(!is.finite(bounds)) || (length(bounds) == 2L && bounds[1] > bounds[2]))
        .miDeclarationError("A mean threshold requires one finite cutoff or two ordered bounds on ", field, ".")
      recipe$threshold <- as.list(unname(bounds))
    }
    recipe$identity <- identity
    recipe$expectedKeys <- expectedKeys
    if (method == "mean") recipe$missing <- missing
    recipe
  })
}

# Plain tables use their own ID columns. A sample mean with SE and N adds
# Rubin inference alongside any independently declared descriptive columns.
.miPlainDescriptor <- function(annotations, invisibleFields = character()) {
  roles <- vapply(annotations, `[[`, "", "stat")
  keys <- names(roles)[roles == "id"]
  special <- roles[!roles %in% c("id", "gen")]
  if (!length(keys) || (length(special) && (anyDuplicated(special) || !setequal(special, c("mean", "n", "se")))))
    .miDeclarationError("Supply row IDs and generic summaries, or a sample mean with its SE and N.")
  for (a in annotations[roles != "gen"])
    if (any(!vapply(a[setdiff(names(a), "stat")], is.null, FALSE)))
      .miDeclarationError("Unexpected option on a descriptive or ID column.")
  carry <- as.list(setNames(keys, keys))
  labels <- as.list(keys)
  # The explicit IDs define these rows. A missing numeric value can make its
  # own average unavailable even when every case and model is present.
  outputs <- .miGenericRecipes(annotations, keys, carry, labels, missing = "cell")
  if (length(special)) {
    col <- setNames(names(special), special)
    means <- col[c("mean", "se")]
    output <- function(id, rule, inputs, columns) {
      fields <- names(columns)
      list(id = id, rule = rule, inputs = inputs, columns = as.list(columns), keys = keys, carry = carry,
           display = list(labels = labels, cells = as.list(setNames(fields, fields))))
    }
    outputs <- c(list(
      output("descriptiveMeans", "sampleMean", list(estimate = col[["mean"]], stdError = col[["se"]], n = col[["n"]]),
             setNames(c("estimate", "se"), means)),
      output("descriptiveN", "commonValue", list(estimate = col[["n"]]), setNames("estimate", col[["n"]]))
    ), outputs)
  }
  if (!length(outputs)) .miDeclarationError("The table has no declared pooling outputs.")
  .miSerializeRecipes(outputs, invisibleFields)
}

# The analysis has already computed a scalar estimate, SE and df per contrast.
# A single table is one declared family. Its keys come from unrounded row IDs.
.miContrastDescriptor <- function(annotations, family, invisibleFields = character()) {
  generic <- vapply(annotations, function(a) identical(a$stat, "gen"), FALSE)
  points <- annotations[generic]
  annotations <- annotations[!generic]
  valid <- vapply(annotations, function(a) is.list(a) && is.character(a$stat) &&
                    length(a$stat) == 1L && !is.na(a$stat) &&
                    all(vapply(a[setdiff(names(a), c("stat", "level"))], is.null, FALSE)), FALSE)
  if (!all(valid)) .miDeclarationError("Invalid scalar contrast column declaration.")
  roles <- vapply(annotations, `[[`, "", "stat")
  required <- c("id", "coef", "se", "df")
  if (anyDuplicated(roles[roles != "id"]) || !all(required %in% roles) ||
      !all(roles %in% c(required, "t", "p", "lower", "upper")))
    .miDeclarationError("Scalar contrasts require contrast, coefficient, SE and df column roles.")
  if (!is.character(family$family) || length(family$family) != 1L || is.na(family$family) || !nzchar(family$family) ||
      !is.numeric(family$null) || length(family$null) != 1L || !is.finite(family$null) ||
      length(family$adjust) != 1L || !family$adjust %in% c("none", "holm", "hommel", "bonferroni"))
    .miDeclarationError("Invalid scalar contrast family, null value, or p-value adjustment.")
  col <- function(role) names(roles)[roles == role]
  keys <- names(roles)[roles == "id"]
  statistics <- c(coef = "estimate", se = "se", df = "df", t = "t", p = "p", lower = "lower", upper = "upper")
  cols <- roles[roles != "id"]
  display <- list(labels = as.list(keys), cells = as.list(setNames(names(cols), names(cols))))
  display$confLevel <- .miConfidenceLevel(annotations)
  notes <- character()
  if (family$null != 0) notes <- sprintf("The contrast is tested against %g.", family$null)
  if (family$adjust != "none") {
    if (!"p" %in% roles) .miDeclarationError("An adjusted contrast family needs a p-value column.")
    notes <- c(notes, sprintf("Pooled p-values use %s adjustment within %s.", family$adjust, family$family))
  }
  if (length(notes)) display$note <- paste(notes, collapse = " ")
  carry <- as.list(setNames(keys, keys))
  contrast <- list(id = family$family, rule = "rubinScalar", keys = keys, contrast = family,
    inputs = list(estimate = col("coef"), stdError = col("se"), completeDf = col("df")),
    carry = carry, columns = as.list(setNames(unname(statistics[cols]), names(cols))), display = display)
  .miSerializeRecipes(c(list(contrast), .miGenericRecipes(points, keys, carry, as.list(keys), missing = "cell")),
                      invisibleFields)
}

.miColumnRoles <- function(annotations) {
  if (any(!nzchar(names(annotations))) || anyDuplicated(names(annotations)))
    .miDeclarationError("Pooling columns require distinct nonempty names.")
  for (field in names(annotations)) {
    a <- annotations[[field]]
    if (!is.list(a) || anyDuplicated(names(a)) ||
        !all(names(a) %in% c("stat", "term", "pool", "test", "ref", "level", "adjusted", "threshold", "from", "operation", "first")) ||
        !is.character(a$stat) || length(a$stat) != 1L || is.na(a$stat))
      .miDeclarationError("Invalid pooling role on column ", field, ".")
    if (!is.null(a$term) && (!a$stat %in% c("cov", "varianceProportion") ||
        !is.character(a$term) || length(a$term) != 1L || is.na(a$term) || !nzchar(a$term)))
      .miDeclarationError("Invalid coefficient coordinate on column ", field, ".")
    if (!is.null(a$adjusted) && (a$stat != "R2" || !is.logical(a$adjusted) || length(a$adjusted) != 1L || is.na(a$adjusted)))
      .miDeclarationError("Only R2 accepts a logical adjusted option: ", field, ".")
    if (!is.null(a$level) && (!a$stat %in% c("lower", "upper") || !is.numeric(a$level) ||
        length(a$level) != 1L || !is.finite(a$level) || a$level <= 0 || a$level >= 1))
      .miDeclarationError("Invalid confidence level on column ", field, ".")
    if ((!is.null(a$pool) || !is.null(a$threshold)) && a$stat != "gen")
      .miDeclarationError("Unsupported pooling rule on column ", field, ".")
    if (a$stat == "derived") {
      if (!identical(a$operation, "difference") || !identical(a$ref, "previous") ||
          !is.character(a$from) || length(a$from) != 1L || !a$from %in% names(annotations) ||
          !identical(annotations[[a$from]]$stat, "R2") || isTRUE(annotations[[a$from]]$adjusted) ||
          !is.numeric(a$first) || length(a$first) != 1L || !is.finite(a$first))
        .miDeclarationError("A derived difference requires a raw R2 source, previous reference and finite first baseline.")
    } else if (any(!vapply(a[c("from", "operation", "first")], is.null, FALSE)))
      .miDeclarationError("Only a derived column accepts from, operation and first.")
    if ((!is.null(a$ref) && !a$stat %in% c("F", "derived")) || (!is.null(a$test) && a$stat != "F"))
      .miDeclarationError("Only an F column accepts a comparison in this mock: ", field, ".")
    if (!is.null(a$test) && (!identical(a$test, "overall") || !is.null(a$ref)))
      .miDeclarationError("Invalid test or conflicting comparison on column ", field, ".")
  }
  vapply(annotations, `[[`, "", "stat")
}

.miConfidenceLevel <- function(annotations) {
  levels <- unique(unlist(lapply(annotations, `[[`, "level"), use.names = FALSE))
  roles <- vapply(annotations, `[[`, "", "stat")
  if (!length(levels) && any(roles %in% c("lower", "upper")))
    .miDeclarationError("Supply the confidence level on a declared interval limit.")
  if (length(levels) > 1L) .miDeclarationError("Use the same confidence level for both interval limits.")
  levels
}

.miModelBlocks <- function(displayed, models, coefficient, anova, Fspec, role) {
  blocks <- lapply(seq_along(displayed), function(i) {
    m <- displayed[[i]]
    common <- list(.miModelId = m$id, .miCompleteDf = m$df)
    if (coefficient) {
      rows <- lapply(m$terms, function(term) c(common, list(.miTermId = term)))
      return(setNames(rows, names(m$beta)))
    }
    if (is.null(Fspec)) return(list(common))
    reference <- if (!anova) .miReference(Fspec$ref, i, displayed, models)
    joint <- .miJointRow(m, reference, role)
    if (!anova) return(list(c(common, joint)))
    lapply(setNames(c("regression", "residual", "total"), c("Regression", "Residual", "Total")), function(key) {
      c(common, list(.miRow = key), if (key == "regression") joint else list(.miRole = "skip"))
    })
  })
  names(blocks) <- vapply(displayed, `[[`, "", "label")
  blocks
}

.miCoefficientRecipe <- function(recipe, columns, col, annotations, carry) {
  # Keep all inferential statistics in the numerical output. Declared
  # column names take priority over defaults for unshown statistics.
  statistics <- c(coef = "estimate", se = "se", t = "t", df = "df", p = "p", lower = "lower", upper = "upper")
  shown <- intersect(names(statistics), names(columns))
  fields <- c(columns[shown], setdiff(names(statistics), shown))
  names(fields) <- c(shown, setdiff(names(statistics), shown))
  fields[] <- tail(make.unique(c(names(carry), unname(fields))), length(fields))
  outputs <- setNames(unname(statistics), unname(fields[names(statistics)]))
  cells <- setNames(unname(fields[shown]), unname(columns[shown]))
  scalar <- recipe("coefficients", "rubinScalar",
                   list(estimate = col("coef"), stdError = col("se"), completeDf = ".miCompleteDf"),
                   outputs, cells, carry = carry)
  scalar$display$confLevel <- .miConfidenceLevel(annotations)
  scalar
}

# Compile the column bindings and registered models into the v3 table recipe.
.miTablePlan <- function(annotations, models, scaledCrossproduct = NULL, stat = .miColumnRoles(annotations),
                         invisibleFields = character()) {
  if (!is.null(scaledCrossproduct)) return(.miDesignPlan(annotations, models, scaledCrossproduct, invisibleFields))
  if ("cov" %in% stat) return(.miCovariancePlan(annotations, models, invisibleFields))
  if ("cor" %in% stat) return(.miCorrelationPlan(stat, models, invisibleFields))
  fitFields <- names(stat)[stat == "R2"]
  independent <- stat %in% c("gen", "R2")
  columns <- setNames(names(stat)[!independent], stat[!independent])
  if (anyDuplicated(names(columns))) .miDeclarationError("Ambiguous primary pooling column.")
  col <- function(role) {
    if (!role %in% names(columns)) .miDeclarationError("Missing pooling column role: ", role)
    unname(columns[[role]])
  }
  modelCol <- col("model")
  displayed <- Filter(function(m) !m$referenceOnly, models)
  coefficient <- "coef" %in% stat
  anova <- "F" %in% stat && identical(annotations[[col("F")]]$test, "overall")
  labels <- as.list(unname(columns[names(columns) %in% c("model", "id")]))
  Fspec <- if ("F" %in% stat) annotations[[col("F")]]
  supported <- if (coefficient) c("model", "id", "gen", "coef", "se", "t", "df", "p", "lower", "upper") else
    if (anova) c("model", "id", "gen", "df", "F", "p") else
      c("model", "R", "R2", "gen", "F", "df1", "df2", "p", "derived")
  unknown <- setdiff(stat, supported)
  if (length(unknown)) .miDeclarationError("Unsupported pooling column role: ", unknown[1L])
  role <- if (anova) "overall" else "blockChange"
  if (anova) displayed <- Filter(function(m) length(setdiff(m$terms, "(Intercept)")) > 0L, displayed)

  blocks <- .miModelBlocks(displayed, models, coefficient, anova, Fspec, role)
  rows <- unname(do.call(c, unname(blocks)))
  keys <- if (coefficient) c(".miModelId", ".miTermId") else if (anova) c(".miModelId", ".miRow") else ".miModelId"
  recipe <- function(id, rule, inputs, outputs, cells, selected = rows, by = keys,
                     carry = list(modelId = ".miModelId"), identity = ".miCompleteDf") {
    list(id = id, rule = rule, inputs = inputs, columns = as.list(outputs), keys = by,
         identity = identity, expectedKeys = lapply(selected, function(row) unname(row[by])),
         carry = carry, display = list(labels = labels, cells = as.list(cells)))
  }
  # Select the displayed columns for each computed statistic.
  bindings <- function(roles) {
    x <- columns[intersect(roles, names(columns))]
    setNames(names(x), unname(x))
  }
  recipes <- list()
  carry <- list(model = modelCol, modelId = ".miModelId")
  if (coefficient) {
    carry <- c(carry, list(name = col("id"), termId = ".miTermId"))
    recipes <- list(.miCoefficientRecipe(recipe, columns, col, annotations, carry))
  } else {
    if (!is.null(Fspec)) {
      eligible <- Filter(function(row) identical(row$.miRole, role), rows)
      inputs <- list(termIds = ".miTermIds", estimates = ".miEstimates", covariance = ".miCovariance",
                     completeDf = ".miCompleteDf", full = ".miLogLik", reduced = ".miReferenceLogLik", testDf = ".miTestDf")
      joint <- recipe(role, "modelComparison", inputs,
                      c(F = "F", df1 = "df1", df2 = "df2", p = "p", method = "method"),
                      bindings(c("F", "df1", "df2", "p")), selected = eligible, by = ".miHypothesisId",
                      carry = list(model = modelCol, modelId = ".miModelId", hypothesisId = ".miHypothesisId",
                                   referenceModelId = ".miReferenceModelId"),
                      identity = c(".miModelId", ".miReferenceModelId"))
      joint$where <- list(field = ".miRole", value = role)
      joint$identity <- c(joint$identity, ".miTestDf")
      if (anova) {
        df <- col("df")
        joint$display$cells[[df]] <- "df1"
        joint$display$related <- list(list(where = list(field = ".miRow", value = "residual"),
                                           by = list(.miModelId = "modelId"), cells = setNames(list("df2"), df)))
        joint$display$note <- "The df on the Residual row is the denominator df for the pooled F test."
      }
      recipes <- list(joint)
    }
    if (anova) {
      carry <- list(modelId = ".miModelId", row = ".miRow")
      total <- recipe("totalDf", "commonValue", list(estimate = df), setNames("estimate", df),
                      setNames(df, df), by = ".miModelId",
                      selected = Filter(function(r) r$.miRow == "total", rows))
      total$where <- list(field = ".miRow", value = "total")
      recipes$totalDf <- total
    } else {
      adjustedFlags <- vapply(annotations[fitFields], function(a) isTRUE(a$adjusted), FALSE)
      if (anyDuplicated(adjustedFlags) || ("R" %in% stat && !any(!adjustedFlags)))
        .miDeclarationError("Use at most one raw and one adjusted R2 column. Model R requires raw R2.")
      if (all(vapply(displayed, `[[`, FALSE, "fisherR2"))) {
        for (field in fitFields) {
          adjusted <- isTRUE(annotations[[field]]$adjusted)
          outputs <- setNames("R2", field)
          if (!adjusted && "R" %in% stat) outputs[col("R")] <- "R"
          id <- if (adjusted) "adjustedFit" else "modelFit"
          rule <- if (adjusted) "adjustedFisherR2" else "fisherR2"
          recipes[[id]] <- recipe(id, rule, list(estimate = field), outputs,
                                  setNames(names(outputs), names(outputs)), carry = carry)
          if (!adjusted && "derived" %in% stat) {
            target <- col("derived")
            spec <- annotations[[target]]
            delta <- recipe(target, "previousDifference", list(), setNames("difference", target),
                            setNames(target, target), carry = carry)
            delta$source <- list(output = id, column = spec$from, first = spec$first)
            recipes <- c(recipes, list(delta))
          }
        }
      }
    }
  }
  genIdentity <- c(".miCompleteDf", if (anova) col("df"))
  recipes <- c(recipes, .miGenericRecipes(annotations, keys, carry, labels, genIdentity,
                                           lapply(rows, function(row) unname(row[keys]))))
  hidden <- unique(c(".miPooling", ".miModels", unlist(lapply(rows, names), use.names = FALSE)))
  list(blocks = blocks, modelColumn = modelCol, idColumn = if (coefficient || anova) col("id"), hidden = hidden,
       descriptor = .miSerializeRecipes(unname(recipes), invisibleFields))
}

.miCorrelationPlan <- function(roles, models, invisibleFields) {
  modelCol <- names(roles)[roles == "model"]
  rowCol <- names(roles)[roles == "id"]
  fields <- names(roles)[roles == "cor"]
  if (length(modelCol) != 1L || length(rowCol) != 1L || length(fields) + 2L != length(roles))
    .miDeclarationError("Correlation rows require a model, a term ID and correlation columns.")
  keys <- c(".miModelId", ".miTermId")
  recipes <- lapply(fields, function(field) {
    methodCol <- tail(make.unique(c(field, "method")), 1L)
    list(id = field, rule = "correlationPoint", keys = keys, missing = "cell",
         carry = list(modelId = keys[1], termId = keys[2]),
         inputs = list(estimate = field, scale = ".miScale"),
         columns = as.list(setNames(c("estimate", "method"), c(field, methodCol))),
         display = list(labels = as.list(c(modelCol, rowCol)), cells = setNames(list(field), field)))
  })
  blocks <- Filter(function(m) !m$referenceOnly, models)
  names(blocks) <- vapply(blocks, `[[`, "", "label")
  list(correlation = TRUE, blocks = blocks, modelColumn = modelCol, idColumn = rowCol,
       hidden = c(".miPooling", ".miModels", keys, ".miScale"),
       descriptor = .miSerializeRecipes(recipes, invisibleFields))
}

.miDesignPlan <- function(annotations, models, scaledCrossproduct, invisibleFields) {
  if (!is.function(scaledCrossproduct)) .miDeclarationError("Supply a function of the fit for scaledCrossproduct.")
  roles <- vapply(annotations, `[[`, "", "stat")
  props <- roles == "varianceProportion"
  required <- c("model", "id", "eigenvalue", "conditionIndex")
  if (anyDuplicated(roles[!props]) || !setequal(roles[!props], required))
    .miDeclarationError("Collinearity requires model, dimension ID, eigenvalue and condition-index columns.")
  fields <- setNames(names(roles)[!props], roles[!props])
  terms <- vapply(annotations[props], function(a) if (is.null(a$term)) "" else a$term, "")
  if (any(!nzchar(terms)) || anyDuplicated(terms))
    .miDeclarationError("Variance-proportion columns require distinct coefficient IDs.")
  displayed <- Filter(function(m) !m$referenceOnly && any(m$terms != "(Intercept)"), models)
  .miCheckCoordinates(terms, displayed)
  carry <- list(modelId = ".miModelId", dimension = fields[["id"]])
  valueFields <- c(unname(fields[c("eigenvalue", "conditionIndex")]), names(terms))
  decoded <- jaspBase::decodeColNames(valueFields)
  # Allocate numerical aliases against all columns, even when this block uses only some of them.
  aliases <- tail(make.unique(c(names(carry), decoded)), length(valueFields))
  outputNames <- stats::setNames(ifelse(aliases == decoded, valueFields, aliases), valueFields)
  recipes <- lapply(displayed, function(m) {
    # Bind the variance proportions to the coordinates of this model only.
    coord <- match(terms, m$terms)
    present <- names(terms)[!is.na(coord)]
    columns <- c(unname(fields[c("eigenvalue", "conditionIndex")]), present)
    coordinateNames <- unname(outputNames[present])
    list(id = paste0("collinearity:", m$id), rule = "combinedDesign", keys = fields[["id"]],
         where = list(field = ".miModelId", value = m$id),
         expectedKeys = lapply(seq_along(m$terms), list),
         coordinates = as.list(stats::setNames(coord[!is.na(coord)], coordinateNames)),
         inputs = list(scaledCrossproduct = ".miGram"),
         carry = carry, columns = as.list(stats::setNames(roles[columns], unname(outputNames[columns]))),
         display = list(labels = as.list(unname(fields[c("model", "id")])),
                        cells = as.list(outputNames[columns])))
  })
  names(displayed) <- vapply(displayed, `[[`, "", "label")
  blocks <- lapply(displayed, function(m) {
    # A failed attachment affects only the combined-design result for this block.
    gram <- tryCatch({
      g <- scaledCrossproduct(m$fit)
      if (!is.matrix(g) || !identical(rownames(g), names(m$beta)) ||
          !identical(colnames(g), names(m$beta)) || !isSymmetric(unname(g))) ""
      else as.character(jsonlite::toJSON(g[lower.tri(g, diag = TRUE)], digits = I(17)))
    }, error = function(e) "")
    list(id = m$id, gram = gram)
  })
  list(design = TRUE, blocks = blocks, modelColumn = fields[["model"]],
       hidden = c(".miPooling", ".miModels", ".miModelId", ".miGram"),
       descriptor = .miSerializeRecipes(unname(recipes), invisibleFields))
}

# Each matrix row stores its own named estimate once. Each visible covariance
# column binds that row estimate and the estimate for the column's term.
.miCovariancePlan <- function(annotations, models, invisibleFields) {
  roles <- vapply(annotations, `[[`, "", "stat")
  modelCol <- names(roles)[roles == "model"]
  termCol <- names(roles)[roles == "id"]
  fields <- annotations[roles == "cov"]
  if (length(modelCol) != 1L || length(termCol) != 1L || length(fields) + 2L != length(roles))
    .miDeclarationError("A covariance table requires model and term IDs and named covariance columns.")
  columnTerms <- vapply(fields, function(a) if (is.null(a$term)) "" else a$term, "")
  if (any(!nzchar(columnTerms)) || anyDuplicated(columnTerms))
    .miDeclarationError("Covariance columns require distinct coefficient IDs.")
  displayed <- Filter(function(m) !m$referenceOnly, models)
  .miCheckCoordinates(columnTerms, displayed, omitIntercept = TRUE)
  blocks <- lapply(displayed, function(m) {
    index <- which(m$terms != "(Intercept)")
    rows <- lapply(index, function(j) list(.miModelId = m$id, .miTermId = m$terms[j], .miBeta = unname(m$beta[j])))
    setNames(rows, names(m$beta)[index])
  })
  names(blocks) <- vapply(displayed, `[[`, "", "label")
  keys <- c(".miModelId", ".miTermId")
  rows <- unname(do.call(c, unname(blocks)))
  recipes <- lapply(names(fields), function(field) {
    term <- unname(columnTerms[[field]])
    list(id = paste0("covariance:", term), rule = "coefficientCovariance", columnTerm = term,
         keys = keys, expectedKeys = lapply(rows, function(row) unname(row[keys])),
         inputs = list(estimate = field, rowBeta = ".miBeta"),
         columns = list(covariance = "covariance"),
         carry = list(model = modelCol, modelId = ".miModelId", name = termCol, termId = ".miTermId"),
         display = list(labels = as.list(c(modelCol, termCol)), cells = setNames(list("covariance"), field)))
  })
  list(blocks = blocks, modelColumn = modelCol, idColumn = termCol, hidden = c(".miPooling", ".miModels", keys, ".miBeta"),
       descriptor = .miSerializeRecipes(recipes, invisibleFields))
}

.miCheckCoordinates <- function(terms, models, omitIntercept = FALSE) {
  available <- unique(unlist(lapply(models, `[[`, "terms"), use.names = FALSE))
  if (omitIntercept) available <- setdiff(available, "(Intercept)")
  missing <- setdiff(terms, available)
  if (length(missing))
    .miDeclarationError("Unknown coefficient coordinate in the displayed models: ", paste(missing, collapse = ", "), ".")
}

# Store once in an existing result row, in the schema-hidden .miPooling column.
.jaspPoolingDescriptor <- function(...) .miSerializeRecipes(list(...))

.miSerializeRecipes <- function(recipes, invisibleFields = character()) {
  # A physical statistic can have the same name as a carried key, e.g. a
  # diagnostic called "modelId". Reserve the key and bind its displayed cell
  # and any downstream calculation to the disambiguated numerical output.
  aliases <- list()
  for (recipe in recipes) {
    fields <- names(recipe$columns)
    if (anyDuplicated(fields)) .miDeclarationError("Duplicate output column in ", recipe$id, ".")
    if (length(intersect(fields, names(recipe$carry))))
      aliases[[recipe$id]] <- setNames(tail(make.unique(c(names(recipe$carry), fields)), length(fields)), fields)
  }
  outputs <- lapply(recipes, function(recipe) {
    rename <- aliases[[recipe$id]]
    if (!is.null(rename)) {
      names(recipe$columns) <- unname(rename)
      cells <- function(x) lapply(x, function(field) unname(rename[[field]]))
      recipe$display$cells <- cells(recipe$display$cells)
      for (i in seq_along(recipe$display$related))
        recipe$display$related[[i]]$cells <- cells(recipe$display$related[[i]]$cells)
      if (length(recipe$coordinates)) names(recipe$coordinates) <- unname(rename[names(recipe$coordinates)])
    }
    if (!is.null(recipe$source)) {
      sourceNames <- aliases[[recipe$source$output]]
      if (!is.null(sourceNames)) recipe$source$column <- sourceNames[[recipe$source$column]]
    }
    if (length(invisibleFields)) {
      display <- recipe$display
      display$cells <- display$cells[!names(display$cells) %in% invisibleFields]
      display$labels <- display$labels[!unlist(display$labels) %in% invisibleFields]
      for (i in seq_along(display$related)) {
        cells <- display$related[[i]]$cells
        display$related[[i]]$cells <- cells[!names(cells) %in% invisibleFields]
      }
      recipe$display <- display
    }
    # Keep one-column keys as JSON arrays, including a one-column expected key.
    recipe$keys <- as.list(recipe$keys)
    if (!is.null(recipe$identity))
      recipe$identity <- as.list(recipe$identity)
    if (!is.null(recipe$expectedKeys))
      recipe$expectedKeys <- lapply(recipe$expectedKeys, as.list)
    recipe
  })
  # Native JASP decodes variable names in table fields and string cells. Do
  # this before JSON escaping so quotes and backslashes in dynamic field names
  # remain valid in the inner document. Bindings occur in both keys and values.
  decodeBindings <- function(x) {
    result <- if (is.list(x)) lapply(x, decodeBindings) else if (is.character(x)) jaspBase::decodeColNames(x) else x
    if (!is.null(names(x))) names(result) <- jaspBase::decodeColNames(names(x))
    result
  }
  descriptor <- list(version = 3L, outputs = decodeBindings(outputs))
  as.character(jsonlite::toJSON(descriptor, auto_unbox = TRUE, digits = I(17)))
}
