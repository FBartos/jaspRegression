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
  attr(parent, "miCaptureOption") <- option
  attr(parent, "miCaptureEnabled") <- isTRUE(enabled)
  parent
}

registerMiModel <- function(parent, id, fit, label = id, weights = NULL, referenceOnly = FALSE) {
  models <- attr(parent, "miModels", exact = TRUE)
  if (id %in% names(models) || label %in% vapply(models, `[[`, "", "label"))
    stop("Pooling requires distinct model IDs and labels.")
  if (!inherits(fit, "lm") || inherits(fit, "glm"))
    stop("The mock supports ordinary linear models.")

  beta <- stats::coef(fit)
  terms <- decodeColNames(names(beta))
  df <- stats::df.residual(fit)
  if (!length(beta) || anyNA(terms) || any(!nzchar(terms)) || anyDuplicated(terms))
    stop("Missing or duplicate coefficient names for model ", id, ".")
  summaryCoefs <- stats::coef(summary(fit))
  se <- summaryCoefs[, "Std. Error"]
  if (!identical(names(beta), rownames(summaryCoefs)) || any(!is.finite(beta)) ||
      any(!is.finite(se)) || any(se <= 0))
    stop("Model ", id, " requires a finite estimate and positive SE for every named coefficient.")
  if (!is.finite(df) || df <= 0) stop("Invalid complete-data df for model ", id, ".")

  # JASP supplies unit weights to lm() even for an unweighted analysis.
  weighted <- if (is.null(weights)) !is.null(fit$weights) else nzchar(weights)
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

.miTable <- R6::R6Class("miTable", inherit = jaspBase:::jaspTableR, cloneable = FALSE,
  private = list(models = NULL, annotations = list(), plan = NULL, contrasts = NULL,
    capture = FALSE, started = FALSE, markerDeclared = FALSE, perFitFootnotes = FALSE, scaledCrossproduct = NULL,
    markTable = function(data, descriptor) {
      metadata <- list(.miPooling = descriptor)
      if (private$perFitFootnotes) metadata$.miPerFitFootnotes <- "true"
      for (field in names(metadata)) {
        if (!private$markerDeclared) self$addColumnInfo(name = field, type = "string")
        if (is.data.frame(data)) data[[field]] <- c(metadata[[field]], rep("", nrow(data) - 1L))
        else if (is.null(names(data))) data[[1L]][[field]] <- metadata[[field]]
        else data[[field]] <- metadata[[field]]
      }
      private$markerDeclared <- TRUE
      data
    },
    plain = function() {
      roles <- vapply(private$annotations, `[[`, "", "stat")
      private$capture && length(roles) && !"model" %in% roles
    },
    markPlainRows = function(data) {
      batch <- !is.data.frame(data) && is.null(names(data))
      n <- if (is.data.frame(data)) nrow(data) else if (batch) length(data) else 1L
      if (private$started || !n) return(data)
      descriptor <- tryCatch(
        if (is.null(private$contrasts)) .miPlainDescriptor(private$annotations)
        else .miContrastDescriptor(private$annotations, private$contrasts),
        jaspMiDeclarationError = function(e) as.character(jsonlite::toJSON(
          list(version = 3L, error = conditionMessage(e)), auto_unbox = TRUE)))
      private$started <- TRUE
      private$markTable(data, descriptor)
    }),
  public = list(
    initialize = function(..., models = NULL, capture = FALSE, perFitFootnotes = FALSE) {
      super$initialize(...)
      private$capture <- capture
      private$perFitFootnotes <- perFitFootnotes
      private$models <- models
    },
    addColumnInfo = function(name = NULL, ..., mi = NULL, visible = TRUE) {
      if (visible) super$addColumnInfo(name = name, ...)
      if (private$capture && !is.null(mi)) private$annotations[[name]] <- mi
      invisible(NULL)
    },
    mi = function(family = NULL, adjust = "none", null = 0, scaledCrossproduct = NULL) {
      if (!is.null(scaledCrossproduct)) private$scaledCrossproduct <- scaledCrossproduct
      else private$contrasts <- list(family = family, adjust = adjust, null = null)
    },
    setData = function(data) {
      if (private$plain()) {
        private$started <- FALSE
        data <- private$markPlainRows(data)
      }
      super$setData(data)
    },
    addRows = function(rows, rowNames = NULL, miKey = NULL, miScale = NULL) {
      if (private$plain()) return(super$addRows(private$markPlainRows(rows), rowNames))
      if (private$capture && !is.null(private$models)) {
        design <- !is.null(private$scaledCrossproduct)
        if (is.data.frame(rows) && !design) {
          if (length(miKey) != nrow(rows)) stop("Supply one pooling row key per data frame row.")
          if (!is.null(miScale) && length(miScale) != nrow(rows)) stop("Supply one correlation scale per row.")
          for (i in seq_len(nrow(rows)))
            self$addRows(as.list(rows[i, , drop = FALSE]), rowNames = rowNames[i], miKey = miKey[i], miScale = miScale[i])
          return(invisible(NULL))
        }
        first <- is.null(private$plan)
        if (first) {
          private$plan <- tryCatch(.miTablePlan(private$annotations, private$models, private$scaledCrossproduct),
            jaspMiDeclarationError = function(e) {
              # Ordinary tables still fill when their pooling declaration fails.
              marker <- jsonlite::toJSON(list(version = 3L, error = conditionMessage(e)), auto_unbox = TRUE)
              list(descriptor = as.character(marker), hidden = c(".miPooling", ".miModels"))
            })
          for (field in setdiff(private$plan$hidden, ".miPooling"))
            super$addColumnInfo(name = field, type = if (field == ".miCompleteDf") "integer" else
              if (field %in% c(".miBeta", ".miLogLik", ".miReferenceLogLik", ".miTestDf")) "number" else "string")
        }
        plan <- private$plan
        if (!is.null(plan$modelColumn)) {
          label <- rows[[plan$modelColumn]]
          block <- plan$blocks[[label[1L]]]
          if (design && is.data.frame(rows)) {
            if (!nrow(rows)) return(invisible(NULL))
            if (length(unique(label)) != 1L || is.null(block))
              stop("A collinearity block must identify one registered model.")
            rows$.miModelId <- block$id
            rows$.miGram <- c(block$gram, rep("", nrow(rows) - 1L))
          } else if (isTRUE(plan$correlation)) {
            if (is.null(block) || !is.character(miKey) || length(miKey) != 1L || is.na(miKey) || !nzchar(miKey) ||
                !is.character(miScale) || length(miScale) != 1L || is.na(miScale))
              stop("A correlation row requires its registered model, term key and scale.")
            rows$.miModelId <- block$id
            rows$.miTermId <- decodeColNames(miKey)
            rows$.miScale <- if (block$fisherR2) miScale else "unsupportedFit"
          } else {
            if (is.null(block)) stop("Unregistered model in pooling table: ", label)
            key <- if (is.null(miKey)) "" else as.character(miKey)
            if (is.null(miKey) && length(block) != 1L)
              stop("Supply the row key for a repeated model label: ", label)
            metadata <- if (is.null(miKey)) block[[1L]] else block[[key]]
            if (is.null(metadata)) stop("Unknown pooling row in model ", label, ": ", key)
            rows <- c(rows, metadata)
          }
        }
        if (first) {
          padding <- if (is.data.frame(rows)) rep("", nrow(rows) - 1L)
          rows <- private$markTable(rows, plan$descriptor)
          rows$.miModels <- c(as.character(jsonlite::toJSON(lapply(private$models, `[[`, "terms"))), padding)
        }
      }
      super$addRows(rows, rowNames)
    }
  )
)

.miJointRow <- function(model, reference, role) {
  id <- ""
  tested <- setdiff(model$terms, "(Intercept)")
  if (!is.null(reference)) {
    id <- reference$id
    if (!all(reference$terms %in% model$terms))
      stop("The reference model contains coefficients absent from ", model$id, ".")
    tested <- setdiff(model$terms, reference$terms)
  }
  if (!length(tested)) return(list(.miRole = "skip", .miHypothesisId = "", .miReferenceModelId = id,
    .miTermIds = "[]", .miEstimates = "[]", .miCovariance = "[]",
    .miLogLik = NA_real_, .miReferenceLogLik = NA_real_, .miTestDf = 0L))
  fit <- model$fit
  if (is.null(reference)) {
    # The native first-block and omnibus tests use an intercept-only (or zero)
    # baseline. Evaluate its actual likelihood on the full fit's observations.
    frame <- stats::model.frame(fit)
    baseline <- data.frame(y = stats::model.response(frame), w = rep(1, nrow(frame)), off = 0)
    if (!is.null(fit$weights)) baseline$w <- fit$weights
    if (!is.null(fit$offset)) baseline$off <- fit$offset
    referenceFit <- stats::lm(if ("(Intercept)" %in% model$terms) y ~ 1 else y ~ 0,
                              data = baseline, weights = baseline$w, offset = baseline$off)
  } else referenceFit <- reference$fit
  fullLL <- stats::logLik(fit)
  reducedLL <- stats::logLik(referenceFit)
  index <- match(tested, model$terms)
  covariance <- if (length(index) == 1L) matrix(model$se[index]^2, 1L, 1L) else
    stats::vcov(model$fit)[index, index, drop = FALSE]
  list(.miRole = role, .miHypothesisId = paste(model$id, role, sep = ":"),
       .miLogLik = as.numeric(fullLL), .miReferenceLogLik = as.numeric(reducedLL),
       .miTestDf = attr(fullLL, "df") - attr(reducedLL, "df"),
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
.miPlainDescriptor <- function(annotations) {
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
  do.call(.jaspPoolingDescriptor, outputs)
}

# The analysis has already computed a scalar estimate, SE and df per contrast.
# A single table is one declared family. Its keys come from unrounded row IDs.
.miContrastDescriptor <- function(annotations, family) {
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
  if ("lower" %in% roles) display$confLevel <- annotations[[col("lower")]]$level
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
  do.call(.jaspPoolingDescriptor, c(list(contrast), .miGenericRecipes(points, keys, carry, as.list(keys))))
}

# Compile annotations into the branch's existing v3 wire format. All column
# bindings below come from the declarations, including the display targets.
.miTablePlan <- function(annotations, models, scaledCrossproduct = NULL) {
  for (field in names(annotations)) {
    a <- annotations[[field]]
    if (!is.list(a) || anyDuplicated(names(a)) ||
        !all(names(a) %in% c("stat", "term", "pool", "test", "ref", "level", "adjusted", "threshold", "from", "operation", "first")) ||
        !is.character(a$stat) || length(a$stat) != 1L || is.na(a$stat))
      .miDeclarationError("Invalid pooling role on column ", field, ".")
    if (!is.null(a$term) && (!a$stat %in% c("covariance", "varianceProportion") ||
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
  stat <- vapply(annotations, `[[`, "", "stat")
  if (!is.null(scaledCrossproduct)) return(.miDesignPlan(annotations, models, scaledCrossproduct))
  if ("covariance" %in% stat) return(.miCovariancePlan(annotations, models))
  if ("correlation" %in% stat) return(.miCorrelationPlan(stat, models))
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
    cells <- bindings(c("coef", "se", "t", "p", "lower", "upper"))
    outputs <- c(setNames("estimate", col("coef")), setNames("se", col("se")),
                 t = "t", df = "df", p = "p", lower = "lower", upper = "upper")
    cells[cells == "coef"] <- col("coef")
    cells[cells == "se"] <- col("se")
    scalar <- recipe("coefficients", "rubinScalar",
                     list(estimate = col("coef"), stdError = col("se"), completeDf = ".miCompleteDf"),
                     outputs, cells, carry = carry)
    if ("lower" %in% stat) scalar$display$confLevel <- annotations[[col("lower")]]$level
    recipes <- list(scalar)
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
  list(blocks = blocks, modelColumn = modelCol, hidden = hidden,
       descriptor = do.call(.jaspPoolingDescriptor, unname(recipes)))
}

.miCorrelationPlan <- function(roles, models) {
  modelCol <- names(roles)[roles == "model"]
  rowCol <- names(roles)[roles == "id"]
  fields <- names(roles)[roles == "correlation"]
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
  list(correlation = TRUE, blocks = blocks, modelColumn = modelCol,
       hidden = c(".miPooling", ".miModels", keys, ".miScale"), descriptor = do.call(.jaspPoolingDescriptor, recipes))
}

.miDesignPlan <- function(annotations, models, scaledCrossproduct) {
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
  recipes <- lapply(displayed, function(m) {
    # Bind the variance proportions to the coordinates of this model only.
    coord <- match(terms, m$terms)
    coord <- stats::setNames(coord[!is.na(coord)], names(terms)[!is.na(coord)])
    columns <- roles[c(unname(fields[c("eigenvalue", "conditionIndex")]), names(coord))]
    list(id = paste0("collinearity:", m$id), rule = "combinedDesign", keys = fields[["id"]],
         where = list(field = ".miModelId", value = m$id),
         expectedKeys = lapply(seq_along(m$terms), list),
         coordinates = as.list(coord), inputs = list(scaledCrossproduct = ".miGram"),
         carry = list(modelId = ".miModelId", dimension = fields[["id"]]), columns = as.list(columns),
         display = list(labels = as.list(unname(fields[c("model", "id")])),
                        cells = as.list(setNames(names(columns), names(columns)))))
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
  list(blocks = blocks, modelColumn = fields[["model"]], hidden = c(".miPooling", ".miModels", ".miModelId", ".miGram"),
       descriptor = do.call(.jaspPoolingDescriptor, unname(recipes)))
}

# Each matrix row stores its own named estimate once. Each visible covariance
# column binds that row estimate and the estimate for the column's term.
.miCovariancePlan <- function(annotations, models) {
  roles <- vapply(annotations, `[[`, "", "stat")
  modelCol <- names(roles)[roles == "model"]
  termCol <- names(roles)[roles == "id"]
  fields <- annotations[roles == "covariance"]
  if (length(modelCol) != 1L || length(termCol) != 1L || length(fields) + 2L != length(roles))
    .miDeclarationError("A covariance table requires model and term IDs and named covariance columns.")
  columnTerms <- vapply(fields, function(a) if (is.null(a$term)) "" else a$term, "")
  if (any(!nzchar(columnTerms)) || anyDuplicated(columnTerms))
    .miDeclarationError("Covariance columns require distinct coefficient IDs.")
  displayed <- Filter(function(m) !m$referenceOnly, models)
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
  list(blocks = blocks, modelColumn = modelCol, hidden = c(".miPooling", ".miModels", keys, ".miBeta"),
       descriptor = do.call(.jaspPoolingDescriptor, recipes))
}

# Store once in an existing result row, in the schema-hidden .miPooling column.
.jaspPoolingDescriptor <- function(...) {
  outputs <- lapply(list(...), function(recipe) {
    # Keep one-column keys as JSON arrays, including a one-column expected key.
    recipe$keys <- as.list(recipe$keys)
    if (!is.null(recipe$identity))
      recipe$identity <- as.list(recipe$identity)
    if (!is.null(recipe$expectedKeys))
      recipe$expectedKeys <- lapply(recipe$expectedKeys, as.list)
    recipe
  })
  descriptor <- list(version = 3L, outputs = outputs)
  as.character(jsonlite::toJSON(descriptor, auto_unbox = TRUE, digits = I(17)))
}
