# Multiple-imputation regression prototype

Open R 4.5.2 in the root of this jaspRegression branch and source an example.

```r
source("inst/examples/mi-ozone.R")
source("inst/examples/mi-cholesterol.R")
source("inst/examples/mi-means.R")
```

Each script activates the project's renv environment, restores the dependencies it needs from `renv.lock`, and runs the module from this checkout. The first run can take several minutes while it downloads packages and sets up the jaspTools resources. Later runs reuse the project library. On Windows, building packages from source requires Rtools45.

The ozone example tests a single slope. The cholesterol example adds a three-level age factor after BMI. Both leave the completed-data analyses in `jaspResults`. The means example shows how a module author can declare a new poolable table, using mean BMI and mean cholesterol. All three print the JASP and mice results together. Run `source("examples/check-mi-pooling.R")` for the numerical comparisons and discovery checks.

## Implementation plan and scope

1. Impute once with mice. Run the fixed regression on each completed dataset using the module's syntax wrapper and the jaspSyntax form parser.
2. With `miPooling = TRUE`, the analysis adds companion tables to its regular output. They store model identity and complete-data df, unrounded coefficient estimates and SEs, keyed covariance entries including the intercept, and the coefficients tested by each overall or consecutive-block hypothesis.
3. The separate `poolJaspResults.R` file pools the saved results. It returns R data frames for coefficients, overall model tests, and changes between consecutive models, using JASP column names. A one-df test uses the squared pooled coefficient t and its Barnard-Rubin df. A multi-df test uses finite-df D1.
4. Compare with `mice::pool()` and `mice::D1()` on exactly the same completed data. Selection, bootstrap coefficients, and optimization are disabled for the prototype. Fit indices, descriptives, and diagnostic plots are available in individual runs only.

Supply one result per imputation of the same observations, with consistent factor coding, model specification, and any fixed WLS weights. To pool again later, save `jaspResults` with `saveRDS()` and pass the result of `readRDS()` to `poolJaspResults()`.
The finite-df D1 calculation follows the tested versions of mice and mitml. With very few imputations its denominator df can be degenerate. For example, with three imputations and a two-parameter hypothesis the routine can return df of 4 or an undefined result, depending on the data. The pooler preserves finite positive results for parity with mice and reports an error for an undefined F or denominator df.

## Declaring a poolable table

The means example applies the same `poolJaspResults()` function to an ordinary JASP table named `descriptives`. Its recipe binds the table's `average`, `samplingSE`, and `residualDf` columns to the three inputs of the `rubinScalar` rule. It requests a table called `pooledMeans` and chooses which statistics to display. The source table can also contain other columns.

Each analysis writes its recipes into one native JASP table using `.jaspPoolingBinding()`. The pooler locates this table anywhere in the result tree by its reserved `jaspPoolingFormat` field. Each row points to an exact serialized source-table name and holds a versioned JSON descriptor. A descriptor can request several outputs from the same source table. All names in the bindings are machine-readable identifiers.

| Recipe field | Meaning |
|---|---|
| `id`, `rule` | Name of the returned data frame and statistical rule to apply. |
| `keys` | Columns that identify the same row across imputations. |
| `identity` | Additional columns that must agree, such as units, the model specification or contrast coding. |
| `inputs` | Map from the rule's operands to actual source columns. |
| `carry`, `columns` | Map output names to source values that agree across imputations and to computed statistics, respectively. |
| `where`, `expectedKeys` | Optional row filter and ordered inventory of expected keys. Regression uses the inventory to detect rows lost from every imputation. |

`rubinScalar` accepts an estimate, its within-imputation SE, and complete-data df. `jointZero` accepts term IDs, an estimate vector, the matching within-imputation covariance matrix, and complete-data df. Regression supplies the tested subset for each joint hypothesis. Both rules require the same estimand and complete-data df in every imputation. An analysis with another estimand can reuse these rules when their assumptions apply. A genuinely different pooling method needs its own implementation in the pooler. Earlier, unannotated version 1 regression results use a separate compatibility reader.
