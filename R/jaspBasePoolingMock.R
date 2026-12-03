# Prototype of jaspBase's table API. See examples/mi-pooling.md for the port.
mi <- function(stat, id = NULL, pool = NULL, test = NULL, ref = NULL, level = NULL) {
  list(stat = stat, id = id, pool = pool, test = test, ref = ref, level = level)
}

miModel <- function(id) structure(id, class = "miModelReference")

# Both toggle directions must invalidate the tables' hidden metadata, including
# tables created while capture is off. Leave the underlying model cache alone.
miCapture <- function(parent, option) {
  attr(parent, "miCaptureOption") <- option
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
createJaspTable <- function(..., parent = NULL) {
  if (is.null(parent)) return(jaspBase::createJaspTable(...))
  table <- .miTable$new(..., models = attr(parent, "miModels", exact = TRUE))
  option <- attr(parent, "miCaptureOption", exact = TRUE)
  if (!is.null(option)) table$dependOn(option)
  table
}

.miTable <- R6::R6Class("miTable", inherit = jaspBase:::jaspTableR, cloneable = FALSE,
  private = list(models = NULL, annotations = list(), plan = NULL, contrasts = NULL,
    contrastStarted = FALSE, designMatrices = list(),
    markContrasts = function(data) {
      n <- if (is.data.frame(data)) nrow(data) else 1L
      if (private$contrastStarted || !n) return(data)
      descriptor <- tryCatch(.miContrastDescriptor(private$annotations, private$contrasts),
        jaspMiDeclarationError = function(e) as.character(jsonlite::toJSON(
          list(version = 3L, error = conditionMessage(e)), auto_unbox = TRUE)))
      self$addColumnInfo(name = ".miPooling", type = "string")
      data$.miPooling <- c(descriptor, rep("", n - 1L))
      private$contrastStarted <- TRUE
      data
    }),
  public = list(
    initialize = function(..., models = NULL) {
      super$initialize(...)
      private$models <- models
    },
    addColumnInfo = function(name = NULL, ..., mi = NULL, visible = TRUE) {
      if (visible) super$addColumnInfo(name = name, ...)
      if (!is.null(mi)) private$annotations[[name]] <- mi
      invisible(NULL)
    },
    mi = function(family = NULL, adjust = "none", null = 0, model = NULL, scaledCrossproduct = NULL) {
      if (is.null(model)) {
        private$contrasts <- list(family = family, adjust = adjust, null = null)
      } else if (!is.null(private$models)) {
        # Evaluate the attachment only when capture is enabled. The registry
        # already records coefficient order, so only one triangle is saved.
        labels <- vapply(private$models, `[[`, "", "label")
        fit <- private$models[[match(model, labels)]]
        g <- scaledCrossproduct
        if (is.matrix(g) && identical(rownames(g), names(fit$beta)) &&
            identical(colnames(g), names(fit$beta)) && isSymmetric(unname(g)))
          private$designMatrices[[model]] <- as.character(jsonlite::toJSON(g[lower.tri(g, diag = TRUE)], digits = I(17)))
      }
    },
    setData = function(data) {
      if (!is.null(private$contrasts)) {
        private$contrastStarted <- FALSE
        data <- private$markContrasts(data)
      }
      super$setData(data)
    },
    addRows = function(rows, rowNames = NULL, miKey = NULL) {
      if (!is.null(private$contrasts))
        return(super$addRows(private$markContrasts(rows), rowNames))
      if (!is.null(private$models)) {
        if (any(vapply(private$annotations, function(a) identical(a$stat, "mean"), FALSE))) {
          if (NROW(rows) && is.null(private$plan)) {
            private$plan <- tryCatch(.miDescriptivesDescriptor(private$annotations),
              jaspMiDeclarationError = function(e) as.character(jsonlite::toJSON(
                list(version = 3L, error = conditionMessage(e)), auto_unbox = TRUE)))
            super$addColumnInfo(name = ".miPooling", type = "string")
            if (is.data.frame(rows)) rows$.miPooling <- c(private$plan, rep("", nrow(rows) - 1L))
            else if (!is.null(names(rows))) rows$.miPooling <- private$plan
            else rows[[1L]]$.miPooling <- private$plan
          }
          return(super$addRows(rows, rowNames))
        }
        design <- any(vapply(private$annotations, function(a) identical(a$stat, "eigenvalue"), FALSE))
        if (is.data.frame(rows) && !design) {
          if (length(miKey) != nrow(rows)) stop("Supply one pooling row key per data frame row.")
          for (i in seq_len(nrow(rows)))
            self$addRows(as.list(rows[i, , drop = FALSE]), rowNames = rowNames[i], miKey = miKey[i])
          return(invisible(NULL))
        }
        first <- is.null(private$plan)
        if (first) {
          private$plan <- tryCatch(.miTablePlan(private$annotations, private$models),
            jaspMiDeclarationError = function(e) {
              # Ordinary tables still fill when their pooling declaration fails.
              marker <- jsonlite::toJSON(list(version = 3L, error = conditionMessage(e)), auto_unbox = TRUE)
              list(descriptor = as.character(marker), hidden = c(".miPooling", ".miModels"))
            })
          for (field in private$plan$hidden)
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
            gram <- private$designMatrices[[label[1L]]]
            rows$.miGram <- c(if (is.null(gram)) "" else gram, rep("", nrow(rows) - 1L))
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
          rows$.miPooling <- c(plan$descriptor, padding)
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

.miDescriptivesDescriptor <- function(annotations) {
  for (a in annotations) {
    if (any(!vapply(a[setdiff(names(a), "stat")], is.null, FALSE)))
      .miDeclarationError("Descriptive columns take a single pooling role.")
  }
  roles <- vapply(annotations, `[[`, "", "stat")
  if (anyDuplicated(roles) || !setequal(roles, c("id", "n", "mean", "sd", "se")))
    .miDeclarationError("Descriptives requires variable, N, mean, SD and SE columns.")
  col <- setNames(names(roles), roles)
  output <- function(id, rule, inputs, columns, note = NULL) {
    display <- list(labels = list(col[["id"]]), cells = as.list(setNames(names(columns), names(columns))))
    if (!is.null(note)) display$note <- note
    list(id = id, rule = rule, keys = col[["id"]], carry = list(variable = col[["id"]]),
         inputs = inputs, columns = as.list(columns), display = display)
  }
  .jaspPoolingDescriptor(
    output("descriptiveMeans", "sampleMean", list(estimate = col[["mean"]], stdError = col[["se"]], n = col[["n"]]),
           setNames(c("estimate", "se"), col[c("mean", "se")])),
    output("descriptiveSD", "rmsPoint", list(estimate = col[["sd"]]), setNames("estimate", col[["sd"]]),
           "SD is the square root of the average completed-data sample variance."),
    output("descriptiveN", "commonValue", list(estimate = col[["n"]]), setNames("estimate", col[["n"]])))
}

# The analysis has already computed a scalar estimate, SE and df per contrast.
# A single table is one declared family. Its keys come from unrounded row IDs.
.miContrastDescriptor <- function(annotations, family) {
  valid <- vapply(annotations, function(a) is.list(a) && is.character(a$stat) &&
                    length(a$stat) == 1L && !is.na(a$stat) &&
                    all(vapply(a[intersect(names(a), c("pool", "ref", "test", "id"))], is.null, FALSE)), FALSE)
  if (!all(valid)) .miDeclarationError("Invalid scalar contrast column declaration.")
  roles <- vapply(annotations, `[[`, "", "stat")
  required <- c("contrast", "coef", "se", "df")
  if (anyDuplicated(roles[roles != "id"]) || !all(required %in% roles) ||
      !all(roles %in% c(required, "id", "t", "p", "lower", "upper")))
    .miDeclarationError("Scalar contrasts require contrast, coefficient, SE and df column roles.")
  if (!is.character(family$family) || length(family$family) != 1L || is.na(family$family) || !nzchar(family$family) ||
      !is.numeric(family$null) || length(family$null) != 1L || !is.finite(family$null) ||
      length(family$adjust) != 1L || !family$adjust %in% c("none", "holm", "hommel", "bonferroni"))
    .miDeclarationError("Invalid scalar contrast family, null value, or p-value adjustment.")
  col <- function(role) names(roles)[roles == role]
  keys <- names(roles)[roles %in% c("id", "contrast")]
  statistics <- c(coef = "estimate", se = "se", df = "df", t = "t", p = "p", lower = "lower", upper = "upper")
  cols <- roles[!roles %in% c("id", "contrast")]
  display <- list(labels = as.list(keys), cells = as.list(setNames(names(cols), names(cols))))
  if ("lower" %in% roles) display$confLevel <- annotations[[col("lower")]]$level
  notes <- character()
  if (family$null != 0) notes <- sprintf("The contrast is tested against %g.", family$null)
  if (family$adjust != "none") {
    if (!"p" %in% roles) .miDeclarationError("An adjusted contrast family needs a p-value column.")
    notes <- c(notes, sprintf("Pooled p-values use %s adjustment within %s.", family$adjust, family$family))
  }
  if (length(notes)) display$note <- paste(notes, collapse = " ")
  .jaspPoolingDescriptor(list(id = family$family, rule = "rubinScalar", keys = keys, contrast = family,
    inputs = list(estimate = col("coef"), stdError = col("se"), completeDf = col("df")),
    carry = as.list(setNames(keys, keys)), columns = as.list(setNames(unname(statistics[cols]), names(cols))),
    display = display))
}

# Compile annotations into the branch's existing v3 wire format. All column
# bindings below come from the declarations, including the display targets.
.miTablePlan <- function(annotations, models) {
  for (field in names(annotations)) {
    a <- annotations[[field]]
    if (!is.list(a) || anyDuplicated(names(a)) ||
        !all(names(a) %in% c("stat", "id", "pool", "test", "ref", "level")) ||
        !is.character(a$stat) || length(a$stat) != 1L || is.na(a$stat))
      .miDeclarationError("Invalid pooling role on column ", field, ".")
    if (!is.null(a$id) && (!is.character(a$id) || length(a$id) != 1L || is.na(a$id) || !nzchar(a$id)))
      .miDeclarationError("Invalid estimate family on column ", field, ".")
    if (!is.null(a$level) && (!a$stat %in% c("lower", "upper") || !is.numeric(a$level) ||
        length(a$level) != 1L || !is.finite(a$level) || a$level <= 0 || a$level >= 1))
      .miDeclarationError("Invalid confidence level on column ", field, ".")
    if (!is.null(a$pool) && !(identical(a$stat, "coef") && !is.null(a$id) && identical(a$pool, "mean")))
      .miDeclarationError("Unsupported pooling rule on column ", field, ".")
    if ((!is.null(a$ref) || !is.null(a$test)) && a$stat != "F")
      .miDeclarationError("Only an F column accepts a comparison in this mock: ", field, ".")
    if (!is.null(a$test) && (!identical(a$test, "overall") || !is.null(a$ref)))
      .miDeclarationError("Invalid test or conflicting comparison on column ", field, ".")
  }
  stat <- vapply(annotations, `[[`, "", "stat")
  if ("eigenvalue" %in% stat) return(.miDesignPlan(annotations, models))
  if ("covariance" %in% stat) return(.miCovariancePlan(annotations, models))
  primary <- vapply(annotations, function(a) is.null(a$id), FALSE)
  columns <- setNames(names(stat)[primary], stat[primary])
  if (anyDuplicated(names(columns))) .miDeclarationError("Ambiguous primary pooling column.")
  col <- function(role) {
    if (!role %in% names(columns)) .miDeclarationError("Missing pooling column role: ", role)
    unname(columns[[role]])
  }
  modelCol <- col("model")
  displayed <- Filter(function(m) !m$referenceOnly, models)
  coefficient <- "term" %in% stat
  anova <- "anovaRow" %in% stat
  labels <- as.list(unname(columns[names(columns) %in% c("model", "term", "anovaRow")]))
  Fspec <- if ("F" %in% stat) annotations[[col("F")]]
  supported <- if (coefficient) c("model", "term", "coef", "se", "t", "df", "p", "lower", "upper") else
    if (anova) c("model", "anovaRow", "sumSquares", "df", "meanSquares", "F", "p") else
      c("model", "R", "R2", "adjustedR2", "rmse", "F", "df1", "df2", "p")
  unknown <- setdiff(stat, supported)
  if (length(unknown)) .miDeclarationError("Unsupported pooling column role: ", unknown[1L])
  if (anova && !identical(Fspec$test, "overall")) .miDeclarationError("Expected an overall ANOVA test.")
  role <- if (anova) "overall" else "blockChange"
  if (anova) displayed <- Filter(function(m) length(setdiff(m$terms, "(Intercept)")) > 0L, displayed)

  blocks <- lapply(seq_along(displayed), function(i) {
    m <- displayed[[i]]
    common <- list(.miModelId = m$id, .miCompleteDf = m$df)
    if (coefficient) {
      rows <- lapply(m$terms, function(term) c(common, list(.miTermId = term)))
      return(setNames(rows, names(m$beta)))
    }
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
  if (coefficient) {
    carry <- list(model = modelCol, modelId = ".miModelId", name = col("term"), termId = ".miTermId")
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
    for (field in names(annotations)[!primary]) {
      a <- annotations[[field]]
      if (!identical(a$stat, "coef") || !identical(a$pool, "mean"))
        .miDeclarationError("The secondary estimate requires an explicit point-mean rule.")
      recipes[[a$id]] <- recipe(a$id, "meanPoint", list(estimate = field), setNames("estimate", field),
                                 setNames(field, field), carry = carry)
    }
  } else {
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
    }
    recipes <- list(joint)
    if (anova) {
      for (statistic in c("sumSquares", "meanSquares")) {
        field <- col(statistic)
        point <- recipe(statistic, "meanPoint", list(estimate = field), setNames("estimate", field),
                        setNames(field, field), carry = list(modelId = ".miModelId", row = ".miRow"),
                        identity = c(".miCompleteDf", df))
        point$display$note <- "SS and MS are averages across imputations. The df on the Residual row is the denominator df for the pooled F test."
        recipes[[statistic]] <- point
      }
      total <- recipe("totalDf", "commonValue", list(estimate = df), setNames("estimate", df),
                      setNames(df, df), by = ".miModelId",
                      selected = Filter(function(r) r$.miRow == "total", rows))
      total$where <- list(field = ".miRow", value = "total")
      recipes$totalDf <- total
    } else {
      carry <- list(model = modelCol, modelId = ".miModelId")
      point <- function(id, rule, statistic) {
        field <- col(statistic)
        recipe(id, rule, list(estimate = field), setNames("estimate", field), setNames(field, field), carry = carry)
      }
      if ("rmse" %in% stat) recipes$rmse <- point("residualScale", "rmsPoint", "rmse")
      if (all(vapply(displayed, `[[`, FALSE, "fisherR2"))) {
        if ("R2" %in% stat) {
          fit <- bindings(c("R", "R2"))
          recipes$fit <- recipe("modelFit", "fisherR2", list(R2 = col("R2")), fit,
                                setNames(names(fit), names(fit)), carry = carry)
        }
        if ("adjustedR2" %in% stat)
          recipes$adjusted <- point("adjustedFit", "adjustedFisherR2", "adjustedR2")
      }
    }
  }
  hidden <- unique(c(".miPooling", ".miModels", unlist(lapply(rows, names), use.names = FALSE)))
  list(blocks = blocks, modelColumn = modelCol, hidden = hidden,
       descriptor = do.call(.jaspPoolingDescriptor, unname(recipes)))
}

.miDesignPlan <- function(annotations, models) {
  roles <- vapply(annotations, `[[`, "", "stat")
  props <- roles == "varianceProportion"
  required <- c("model", "id", "eigenvalue", "conditionIndex")
  if (anyDuplicated(roles[!props]) || !setequal(roles[!props], required))
    .miDeclarationError("Collinearity requires model, dimension ID, eigenvalue and condition-index columns.")
  fields <- setNames(names(roles)[!props], roles[!props])
  terms <- vapply(annotations[props], function(a) if (is.null(a$id)) "" else a$id, "")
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
  list(blocks = displayed, modelColumn = fields[["model"]], hidden = c(".miPooling", ".miModels", ".miModelId", ".miGram"),
       descriptor = do.call(.jaspPoolingDescriptor, unname(recipes)))
}

# Each matrix row stores its own named estimate once. Each visible covariance
# column binds that row estimate and the estimate for the column's term.
.miCovariancePlan <- function(annotations, models) {
  roles <- vapply(annotations, `[[`, "", "stat")
  modelCol <- names(roles)[roles == "model"]
  termCol <- names(roles)[roles == "term"]
  fields <- annotations[roles == "covariance"]
  if (length(modelCol) != 1L || length(termCol) != 1L || length(fields) + 2L != length(roles))
    .miDeclarationError("A covariance table requires model and term IDs and named covariance columns.")
  columnTerms <- vapply(fields, function(a) if (is.null(a$id)) "" else a$id, "")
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
