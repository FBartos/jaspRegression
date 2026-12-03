# Adding multiple-imputation pooling to a JASP analysis

This guide describes the module changes once jaspBase and the pooling runner provide the API demonstrated on this branch. Here the API lives in [jaspBasePoolingMock.R](../R/jaspBasePoolingMock.R). For a port to another module, use the shared API. The runner handles matching completed analyses, selecting imputations, applying pooling rules and rendering the report.

## Start with one table

Choose a table whose rows identify the same quantities, in the same order, in every completed dataset. Decide what each pooled column should report. For example, a casewise mean Cook’s distance needs just two existing cells per fit, its ID and distance.

1. At the start of each analysis evaluation, call `miCapture()` on each container that owns annotated tables and keep the returned container. For example, Linear Regression uses `modelContainer <- miCapture(modelContainer, option = "miPooling", enabled = ready && isTRUE(options$miPooling))`. This starts a fresh model registry even when the native container is reused. Child containers need their own capture context. Supplying the option name lets their tables refresh when capture is toggled.
2. Pass that parent to the existing table constructor. Declare each role in the column’s own `addColumnInfo()`, including columns created in loops and shared helpers. Keep the ordinary titles, types, formats, overtitles, dependencies and display conditions.
3. Declare any table-level options before filling the table from the existing analysis calculation. Use `setData()` to replace the data or `addRows()` to append. If the helper currently assigns columns individually, assemble those columns into a data frame and pass it to `setData()`. Keep the unrounded numerical values. With casewise output, emit the full ordered case roster during capture, even if the ordinary analysis offers a threshold filter.

For example, this helper expects a data frame with columns `caseN` and `cooksDistance`. Its caller supplies the parent and the cutoff already chosen by the analysis.

```r
addCaseDiagnostics <- function(parent, rows, cutoff) {
  tab <- createJaspTable(gettext("Influential Cases"), parent = parent)
  tab$addColumnInfo(name = "caseN", title = gettext("Case Number"), type = "integer",
                    mi = mi("id"))
  tab$addColumnInfo(name = "cooksDistance", title = gettext("Cook's Distance"), type = "number",
                    mi = mi("gen", threshold = cutoff))
  tab$setData(rows)
  parent[["influenceTable"]] <- tab
}
```

The pooled table places the mean and the threshold percentage side by side under the same overtitle. Omitting `threshold` gives just the mean. Use `perFitFootnotes = TRUE` on the constructor when the source table’s notes describe an individual fit, as its influence stars do. The pooled renderer then supplies its own notes. See the [shared influence-table constructor](../R/commonglm.R).

## Choose the roles for the table

The first argument to `mi()` describes the statistical meaning. The ordinary JASP column `type` still controls the display. Use the combination matching your layout. Leave unsupported quantities unannotated. The pooled report retains annotated tables and uses an em dash for displayed numerical values without a pooled result.

| Layout or quantity | Column declarations | Inputs and interpretation |
|---|---|---|
| Row and model identity | `mi("id")`, `mi("model")` | Use an ID for a case, variable, term, contrast, dimension or ANOVA row. Multiple ID columns in a plain table form a composite key, e.g. contrast and conditioning group. A model column contains the label of a registered fit. |
| Descriptive point summaries | `mi("gen")`, `mi("gen", pool = "rms")`, `mi("gen", pool = "common")` | The default `"mean"` averages aligned numerical cells. Use RMS for nonnegative scales such as SD or RMSE, and common for an invariant quantity. A standardized coefficient with only a point estimate uses the mean. |
| Threshold percentage alongside a mean | `mi("gen", threshold = cutoff)` or `mi("gen", threshold = c(lower, upper))` | Supply a finite cutoff for strictly greater than, or two finite ordered bounds for strictly outside the closed interval. For signed DFBETAS use `c(-1, 1)`. Each fit uses its own unrounded value and cutoff. Undefined values leave the percentage denominator, and zero defined values give NA. The percentage column uses native `pc` formatting. |
| Sample mean with uncertainty | `mi("id")`, `mi("mean")`, `mi("se")`, `mi("n")` | Supply the completed-data sample mean, its nonnegative sampling SE and a sample size of at least two. The adapter uses complete-data df = N − 1 and reports the common N. An SD column can independently use `mi("gen", pool = "rms")`. |
| Regression coefficients | `mi("model")`, `mi("id")`, `mi("coef")`, `mi("se")` | The row supplies a finite estimate and positive SE, and the registered fit supplies positive residual df. Mark displayed test and interval columns with `t`, `p`, `lower` and `upper`. Declare the fraction on either limit, for example `mi("lower", level = options$coefficientCiLevel)`. Levels on both limits must agree. |
| Scalar contrast family | `mi("id")`, `mi("coef")`, `mi("se")`, `mi("df")` | Each row supplies its own estimate, SE and positive complete-data df. Add optional test and interval roles as above. Before filling, call `tab$mi(family = tableId, adjust = method, null = 0)`. Supply the adjustment from the analysis options. Supported values are `"none"` (default), `"holm"`, `"hommel"` and `"bonferroni"`. A finite numeric null applies to the whole family. Adjustment applies to pooled p-values and intervals are pointwise. |
| Nested F test | `mi("F", test = "overall")` or `mi("F", ref = ...)` | Declare the hypothesis once on F. Model Summary binds `df1`, `df2` and `p` to the same test. Overall ANOVA uses `id` for the row type and one `df` column for regression, residual and total df. See the reference choices below. |
| Explained variance | `mi("R2")`, `mi("R2", adjusted = TRUE)`, `mi("R")` | For an unweighted intercept model, raw and adjusted R² use Fisher signed-root point pooling. The adjusted role allows negative inputs. Model R is the root from the unadjusted R² calculation and requires its R² column. |
| Part and partial correlation point estimates | `mi("cor")` on both columns | Supply `mi("model")` and `mi("id")`, then pass the term name as `miKey` and the row interpretation as `miScale` to `addRows()`. For unweighted intercept models, use `"signed"` for a native signed one-df effect and `"magnitude"` for an unsigned whole-term effect. Both columns reuse the same tag. The former uses Fisher z and the latter RMS. `"redundant"` and `"ambiguous"` produce a cell-level explanation. |
| Coefficient covariance | `mi("model")`, `mi("id")`, `mi("cov", term = coefficientId)` | Mark each covariance column with its coefficient coordinate. The adapter combines the table’s within-fit covariances with the between-fit covariance of the matching estimates. |
| Collinearity | `mi("model")`, `mi("id")`, `mi("eigenvalue")`, `mi("conditionIndex")`, `mi("varianceProportion", term = coefficientId)` | On the table, declare `tab$mi(scaledCrossproduct = function(fit) ...)`. Return a symmetric cross-product using the ordinary table’s scaling, with row and column names in fitted coefficient order. The rule decomposes the average matrix once per model. |

A plain ID-keyed arithmetic mean becomes a footnoted NA if any retained fit lacks that value. Other cases and outputs keep the same retained fits. The threshold percentage can still be defined for that cell.

**Choose the quantity before annotating a numerical column.** Average the displayed point values when the target is a typical completed-fit summary (for example a minimum, maximum or signed diagnostic). For an SD that represents within-fit spread, use `mi("gen", pool = "rms")`: average the within-fit variances and take their square root. Use `mi("gen", pool = "common")` for a fixed N. A sampling SE paired with an estimate uses `mi("se")` and the inferential rule for that estimate. A signed correlation and an unsigned multiple-correlation magnitude also represent different quantities, even if both columns display numbers between zero and one in the example data.

**Derived model columns.** For R² Change, use `mi("derived", from = "R2", operation = "difference", ref = "previous", first = 0)`. `from` is the native column name of the unadjusted `mi("R2")` source in the same Model Summary. The report subtracts the preceding model’s unrounded pooled R², using registration order and the declared baseline for the first row. A missing operand makes the corresponding difference unavailable. This binding follows the raw R² rule’s eligibility. F Change continues to use its own hypothesis test.

## Add model information only where the layout needs it

Register each eligible ordinary `lm` once per evaluation in the analysis’s model order, before creating its tables. Use distinct stable IDs and the labels that will appear in the model column. Keep the returned container on each registration. Reuse the same observations, factor coding and fixed weights across imputations. The model adapter checks the coefficient names and estimability. Its `weighted` argument is a single logical value, defaulting to whether the fit has weights. Linear Regression supplies the flag explicitly because its unweighted fits can carry a vector of ones.

```r
if (ready && isTRUE(options$miPooling)) {
  for (block in model)
    modelContainer <- registerMiModel(modelContainer, id = paste0("model", block$number - 1L),
                                      label = block$title, fit = block$fit, weighted = nzchar(options$weights))
}
```

Both `setData()` and `addRows()` support model-backed tables. The summary binds by model label. For coefficient, covariance and ANOVA rows, use stable row IDs or supply an explicit `miKey` if the table shows display labels. Use one key per row in a batch. The coefficient key is the fitted coefficient name, and the ANOVA keys are `"Regression"`, `"Residual"` and `"Total"`. On a matrix column, `term` identifies the **column** coefficient. The row key identifies the **row** coefficient. See the [regression constructors and row writers](../R/regressionlinear.R).

| Declaration on the F column | Comparison |
|---|---|
| `mi("F", test = "overall")` | The ANOVA regression row tests all slopes against zero. |
| `mi("F", ref = "previous")` | Compare each model with the previous displayed block in registration order. The first block compares its slopes with its implied null. An intercept-only first block has no test. |
| `mi("F", ref = "first")` | Compare later models with the first displayed block. The first row has no comparison. |
| `mi("F", ref = miModel("base"))` | Compare with a named registered fit. An undisplayed baseline can be registered with `id = "base", referenceOnly = TRUE`. |

When a display option hides F Change but leaves associated df or p visible, keep the F declaration and pass `visible = options$fChange` to `addColumnInfo()`. The hypothesis remains available. Model comparisons use registered fit metadata even when the Coefficients table is hidden.

A reference fit must use the same ordered observations, response, weights and offsets as the full fit. For explicit comparisons, retain the default `lm()` model frame or fit with `x = TRUE, y = TRUE`. The adapter can then check the original inputs and nesting even if the caller has since edited the data. If nested factor terms are recoded, D2 can use the full and reference log-likelihoods and parameter-count difference. The coefficient rule requires that the hypothesis can be expressed by selected full-model coefficients equal to zero.

## What the runner configures

The module computes one ordinary analysis at a time. The runner reuses one options form across completed datasets and constructs an explicit reference describing the intended full model and ordered rows. That reference contributes structure only. A casewise table needs every intended case in the reference.

| Pooler setting | Where it applies |
|---|---|
| `rules = list()` | Default model comparison is `"coefficient"`. One restriction uses the squared pooled t, several use the joint D1 Wald test. `rules = list(model_comparison = "likelihood")` selects D2 from the full and reference maximized log-likelihoods and parameter-count difference. Both choices use the same completed analyses. |
| `on_failure = "error"` or `"drop"` | The default stops on an incompatible imputation. Drop mode can exclude a whole failed run and records its reason. All tables share the retained set and at least two imputations must survive. Declaration errors make the affected table unavailable. A calculation that is undefined after selection affects only the cells that need it. |
| `diagnostics = TRUE` | Adds optional rule-specific companion tables in `poolJaspAnalysis()`. They are off by default. Scalar Monte Carlo precision warnings can appear on the primary table in either mode. |
| `conf.level` | Both interfaces use each table’s declared CI level by default. Where there is no declared level, they use 0.95 or the supplied `conf.level`. An explicit value must agree with every applicable declaration. `poolJaspResults()` returns `pooled[[tableId]][[outputId]]`. |

## Verify the analysis change

1. Run the analysis with capture off and on and compare the ordinary rendered tables. Exercise the output options that change the layout, including hidden columns or models.
2. Build `reference <- jaspPoolingReference(fullStructureRun)` and run `validateJaspPoolingDeclarations(reference)` in development. It identifies invalid declarations and display bindings by table.
3. Pool at least two completed runs with differing values. Check one case, term or hypothesis against an independent calculation. For a threshold, include an exact-boundary value and an undefined value. For a multi-model table, exercise the first comparison and at least one subsequent block.

With the example dependencies available, run these quick checks from the module root.

- Use `source("examples/check-mi-rules.R")` for the pooling calculations.
- Use `testthat::test_file("tests/testthat/test-mi-reader.R")` for result parsing and failure scope.
- Use `testthat::test_file("tests/testthat/test-mi-capture.R")` for the native table API with the current module installed.

The [full pooling checks](check-mi-pooling.R), [Chromium display checks](check-mi-display.R), and [worked scalar contrast family](../inst/examples/mi-lm-contrasts.R) exercise the wider workflow. The [prototype scope and porting notes](mi-pooling.md) list additional examples.
