# One row in a native JASP table binds a result table to its pooling recipes.
# sourceTable is the exact serialized name, including any parent container.
.jaspPoolingBinding <- function(sourceTable, ...) {
  descriptor <- list(version = 2L, outputs = list(...))
  data.frame(jaspPoolingFormat = "jasp.mi.pooling", sourceTable = sourceTable,
             descriptor = as.character(jsonlite::toJSON(descriptor, auto_unbox = TRUE, digits = NA)))
}
