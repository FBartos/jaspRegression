# One row in a native JASP table binds a result table to its pooling recipes.
# sourceTable is the exact serialized name, including any parent container.
.jaspPoolingBinding <- function(sourceTable, ...) {
  outputs <- lapply(list(...), function(recipe) {
    # Keep one-column keys as JSON arrays, including a one-column expected key.
    recipe$keys <- as.list(recipe$keys)
    if (!is.null(recipe$identity))
      recipe$identity <- as.list(recipe$identity)
    if (!is.null(recipe$expectedKeys))
      recipe$expectedKeys <- lapply(recipe$expectedKeys, as.list)
    recipe
  })
  descriptor <- list(version = 2L, outputs = outputs)
  data.frame(jaspPoolingFormat = "jasp.mi.pooling", sourceTable = sourceTable,
             descriptor = as.character(jsonlite::toJSON(descriptor, auto_unbox = TRUE, digits = I(17))))
}
