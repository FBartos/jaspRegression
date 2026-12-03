# Prototype of jaspBase's table API. See examples/mi-pooling.md for the port.
mi <- function(stat, id = NULL, pool = NULL, test = NULL, ref = NULL, level = NULL) {
  list(stat = stat, id = id, pool = pool, test = test, ref = ref, level = level)
}

miModel <- function(id) structure(id, class = "miModelReference")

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
  .miTable$new(..., models = attr(parent, "miModels", exact = TRUE))
}

.miTable <- R6::R6Class("miTable", inherit = jaspBase:::jaspTableR, cloneable = FALSE,
  private = list(models = NULL, annotations = list(), plan = NULL),
  public = list(
    initialize = function(..., models = NULL) {
      super$initialize(...)
      private$models <- models
    },
    addColumnInfo = function(name = NULL, ..., mi = NULL, visible = TRUE) {
      if (visible) super$addColumnInfo(name = name, ...)
      if (!is.null(private$models) && !is.null(mi)) private$annotations[[name]] <- mi
      invisible(NULL)
    },
    addRows = function(rows, rowNames = NULL, miKey = NULL) {
      if (!is.null(private$models)) {
        first <- is.null(private$plan)
        if (first) {
          private$plan <- tryCatch(.miTablePlan(private$annotations, private$models),
            jaspMiDeclarationError = function(e) {
              # Ordinary tables still fill when their pooling declaration fails.
              marker <- jsonlite::toJSON(list(version = 3L, error = conditionMessage(e)), auto_unbox = TRUE)
              list(descriptor = as.character(marker), hidden = c(".miPooling", ".miModels"))
            })
          for (field in private$plan$hidden)
            super$addColumnInfo(name = field, type = if (field == ".miCompleteDf") "integer" else "string")
        }
        plan <- private$plan
        if (!is.null(plan$modelColumn)) {
          label <- rows[[plan$modelColumn]]
          block <- plan$blocks[[label]]
          if (is.null(block)) stop("Unregistered model in pooling table: ", label)
          key <- if (is.null(miKey)) "" else as.character(miKey)
          if (is.null(miKey) && length(block) != 1L)
            stop("Supply the row key for a repeated model label: ", label)
          metadata <- if (is.null(miKey)) block[[1L]] else block[[key]]
          if (is.null(metadata)) stop("Unknown pooling row in model ", label, ": ", key)
          rows <- c(rows, metadata)
        }
        if (first) {
          rows$.miPooling <- plan$descriptor
          rows$.miModels <- as.character(jsonlite::toJSON(lapply(private$models, `[[`, "terms")))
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
  # An entirely empty comparison still has a typed input schema in v3.
  if (!length(tested)) return(list(.miRole = "skip", .miHypothesisId = "", .miReferenceModelId = id,
                                   .miTermIds = "[]", .miEstimates = "[]", .miCovariance = "[]"))
  index <- match(tested, model$terms)
  covariance <- if (length(index) == 1L) matrix(model$se[index]^2, 1L, 1L) else
    stats::vcov(model$fit)[index, index, drop = FALSE]
  list(.miRole = role, .miHypothesisId = paste(model$id, role, sep = ":"),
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
    joint <- recipe(role, "jointZero", list(termIds = ".miTermIds", estimates = ".miEstimates",
                    covariance = ".miCovariance", completeDf = ".miCompleteDf"),
                    c(F = "F", df1 = "df1", df2 = "df2", p = "p", method = "method"),
                    bindings(c("F", "df1", "df2", "p")), selected = eligible, by = ".miHypothesisId",
                    carry = list(model = modelCol, modelId = ".miModelId", hypothesisId = ".miHypothesisId",
                                 referenceModelId = ".miReferenceModelId"),
                    identity = c(".miModelId", ".miReferenceModelId"))
    joint$where <- list(field = ".miRole", value = role)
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
