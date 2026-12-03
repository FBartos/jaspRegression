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
  covariance <- stats::vcov(fit)
  terms <- decodeColNames(names(beta))
  df <- stats::df.residual(fit)
  if (anyDuplicated(terms) || !length(beta) || df <= 0 || any(!is.finite(beta)) ||
      any(!is.finite(covariance)) || any(diag(covariance) <= 0))
    stop("Pooling requires distinct, estimable coefficients and positive variances and residual df.")

  # JASP supplies unit weights to lm() even for an unweighted analysis.
  weighted <- if (is.null(weights)) !is.null(fit$weights) else nzchar(weights)
  spec <- .miLmSpecification(fit, weights)
  models[[id]] <- list(id = id, label = label, beta = beta, terms = terms, df = df,
                       covariance = covariance, se = stats::coef(summary(fit))[, "Std. Error"],
                       design = stats::model.matrix(fit), referenceOnly = referenceOnly,
                       fisherR2 = !weighted && attr(stats::terms(fit), "intercept") == 1L,
                       specification = spec, response = stats::model.response(stats::model.frame(fit)),
                       weights = fit$weights)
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
          private$plan <- .miTablePlan(private$annotations, private$models)
          for (field in private$plan$hidden)
            super$addColumnInfo(name = field, type = if (field == ".miCompleteDf") "integer" else "string")
        }
        plan <- private$plan
        label <- rows[[plan$modelColumn]]
        block <- plan$blocks[[label]]
        if (is.null(block)) stop("Unregistered model in pooling table: ", label)
        key <- if (is.null(miKey)) "" else as.character(miKey)
        if (is.null(miKey) && length(block) != 1L)
          stop("Supply the row key for a repeated model label: ", label)
        metadata <- if (is.null(miKey)) block[[1L]] else block[[key]]
        if (is.null(metadata)) stop("Unknown pooling row in model ", label, ": ", key)
        rows <- c(rows, metadata)
        if (first) rows$.miPooling <- plan$descriptor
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
    shared <- match(reference$terms, model$terms)
    if (anyNA(shared) || !identical(as.vector(reference$design), as.vector(model$design[, shared, drop = FALSE])) ||
        !identical(model$response, reference$response) || !identical(model$weights, reference$weights))
      stop("A pooled model comparison requires nested fits with the same observations, weights and coding.")
    tested <- setdiff(model$terms, reference$terms)
  }
  # An entirely empty comparison still has a typed input schema in v3.
  if (!length(tested)) return(list(.miRole = "skip", .miHypothesisId = "", .miReferenceModelId = id,
                                   .miTermIds = "[]", .miEstimates = "[]", .miCovariance = "[]"))
  index <- match(tested, model$terms)
  covariance <- model$covariance[index, index, drop = FALSE]
  if (length(index) == 1L) covariance[1, 1] <- model$se[index]^2
  list(.miRole = role, .miHypothesisId = paste(model$id, role, sep = ":"),
       .miReferenceModelId = id, .miTermIds = as.character(jsonlite::toJSON(tested)),
       .miEstimates = as.character(jsonlite::toJSON(unname(model$beta[index]), digits = I(17))),
       .miCovariance = as.character(jsonlite::toJSON(unname(covariance), digits = I(17))))
}

.miReference <- function(ref, i, displayed, models) {
  if (inherits(ref, "miModelReference")) {
    reference <- models[[as.character(ref)]]
    if (is.null(reference)) stop("Unregistered comparison model: ", ref)
    return(reference)
  }
  if (identical(ref, "first")) return(displayed[[1L]])
  if (identical(ref, "previous")) return(if (i > 1L) displayed[[i - 1L]])
  stop("Specify 'first', 'previous', or miModel(id) as the comparison reference.")
}

# Compile annotations into the branch's existing v3 wire format. All column
# bindings below come from the declarations, including the display targets.
.miTablePlan <- function(annotations, models) {
  stat <- vapply(annotations, `[[`, "", "stat")
  primary <- vapply(annotations, function(a) is.null(a$id), FALSE)
  columns <- setNames(names(stat)[primary], stat[primary])
  if (anyDuplicated(names(columns))) stop("Ambiguous primary pooling column.")
  col <- function(role) unname(columns[[role]])
  modelCol <- col("model")
  displayed <- Filter(function(m) !m$referenceOnly, models)
  coefficient <- "term" %in% stat
  anova <- "anovaRow" %in% stat
  labels <- as.list(unname(columns[names(columns) %in% c("model", "term", "anovaRow")]))
  Fspec <- if ("F" %in% stat) annotations[[col("F")]]
  if (anova && !identical(Fspec$test, "overall")) stop("Expected an overall ANOVA test.")
  role <- if (anova) "overall" else "blockChange"
  if (anova) displayed <- Filter(function(m) length(setdiff(m$terms, "(Intercept)")) > 0L, displayed)

  blocks <- lapply(seq_along(displayed), function(i) {
    m <- displayed[[i]]
    common <- list(.miModelId = m$id, .miSpecification = m$specification, .miCompleteDf = m$df)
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
                     carry = list(modelId = ".miModelId"), identity = c(".miSpecification", ".miCompleteDf")) {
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
        stop("The secondary estimate requires an explicit point-mean rule.")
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
                    identity = c(".miSpecification", ".miModelId", ".miReferenceModelId"))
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
                        identity = c(".miSpecification", ".miCompleteDf", df))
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
  hidden <- unique(c(".miPooling", unlist(lapply(rows, names), use.names = FALSE)))
  list(blocks = blocks, modelColumn = modelCol, hidden = hidden,
       descriptor = do.call(.jaspPoolingDescriptor, unname(recipes)))
}

.miLmSpecification <- function(fit, weights) {
  terms <- stats::terms(fit)
  classes <- attr(terms, "dataClasses")
  designTerms <- attr(terms, "factors")
  if (length(designTerms))
    dimnames(designTerms) <- lapply(dimnames(designTerms), decodeColNames)

  factorCoding <- lapply(names(fit$xlevels), function(variable) {
    contrast <- stats::contrasts(fit$model[[variable]])
    list(variable = decodeColNames(variable), levels = as.list(fit$xlevels[[variable]]),
         contrast = contrast)
  })

  as.character(jsonlite::toJSON(list(
    response = decodeColNames(names(fit$model)[1L]), weights = if (length(weights)) decodeColNames(weights) else "",
    weightHash = if (!is.null(fit$weights)) digest::digest(as.double(fit$weights), algo = "sha256", serializeVersion = 2L),
    intercept = attr(terms, "intercept") == 1L,
    variableClasses = as.list(stats::setNames(classes, decodeColNames(names(classes)))),
    designTerms = list(variables = as.list(rownames(designTerms)), terms = as.list(colnames(designTerms)),
                       coding = designTerms),
    factorCoding = factorCoding
  ), auto_unbox = TRUE, digits = NA))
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
