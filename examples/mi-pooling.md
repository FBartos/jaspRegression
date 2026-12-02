# Multiple-imputation regression prototype

Open R 4.5.2 in the root of this jaspRegression branch and source an example.

```r
source("inst/examples/mi-ozone.R")
source("inst/examples/mi-cholesterol.R")
source("inst/examples/mi-means.R")
```

Each script activates the project's renv environment, restores the dependencies it needs from `renv.lock`, and runs the module from this checkout. The first run can take several minutes while it downloads packages and sets up the jaspTools resources. Later runs reuse the project library. On Windows, building packages from source requires Rtools45.

The ozone example tests a single slope. The cholesterol example adds a three-level age factor after BMI. Both keep one ordinary analysis per imputation in `jaspResults` and the pooled JASP report in `pooledAnalysis`. All three examples print the pooled numbers alongside mice. After running either regression example, open the individual or pooled report with:

```r
jaspTools::view(jaspResults[[1]])  # Standard single-dataset regression
jaspTools::view(pooledAnalysis)    # Pooled values in the same native tables
```

Run `source("examples/check-mi-pooling.R")` for the numerical comparisons and discovery checks. `examples/check-mi-display.R` independently renders the original regression module and the revised module in Chromium to compare their single-analysis tables.

## Implementation plan and scope

1. Impute once with mice. Run the fixed regression on each completed dataset using the module's syntax wrapper and the jaspSyntax form parser.
2. With `miPooling = TRUE`, the existing Coefficients, ANOVA and Model Summary tables carry hidden fields. Their recipes bind the ordinary cells, such as the unstandardized coefficient and SE, and supply extra inputs such as complete-data df and the covariance of the tested coefficients. The single-analysis viewer continues to display the original tables.
3. `poolJaspAnalysis()` puts each pooled value in its original row and column. The report opens with the number of imputations and a key to the methods actually used. Symbols on the corresponding cells refer back to this key. Table footnotes explain details specific to that table. The joint-test symbols are † for D1, ‡ for D2, and § for D3. This regression prototype uses D1 for multi-parameter tests and scalar Rubin pooling for one-parameter tests. An em dash marks a value available in an individual analysis that has no pooled value, such as R² change. Structurally empty cells, such as the standardized intercept, stay empty. `poolJaspResults()` returns the numerical data frames.
4. Compare with `mice::pool()`, `mice::pool.r.squared()`, and `mice::D1()` on the same completed data. A one-df test uses the squared pooled coefficient t and its Barnard-Rubin df. A multi-df test uses finite-df D1. The prototype supports fixed models with ordinary coefficient estimates.

For unweighted regression with an intercept, the Model Summary follows the R² method in mice. Transform each model's multiple R using Fisher's z, average across imputations, then back-transform. The pooled R² is the square of this pooled R. For adjusted R², mice 3.19.0 applies the same transform to the signed square root of each adjusted R². Individual negative values are allowed. The prototype displays a dash when the pooled root is negative (squaring would reverse its sign), when the transform is undefined, or for mixed perfect and imperfect fits. Identical perfect values give one if the underlying fits pass the variance checks. Weighted and no-intercept fits are outside these R² recipes. [mice R² method](https://amices.org/mice/reference/pool.r.squared.html)

JASP's RMSE is its residual standard error. Pool the completed fits' residual variances and take the square root to report it in outcome units. ANOVA sums and mean squares are descriptive averages over the same completed fits. The average model and residual sums of squares add to the average total. The test statistic and denominator df come from the separate pooled test. Dividing the two displayed mean squares does not reconstruct that test, and the pooled test df are not the divisors for the mean squares.

The Standardized column averages each coefficient after JASP standardizes it within its completed dataset. When some imputations supply a finite coefficient and others do not, the pooled cell shows an em dash. Intercepts and factor contrasts stay empty. Continuous interactions follow JASP's standardization of the product term. The SE, test, and interval columns refer to the unstandardized coefficient. Model R and standardized slopes use different pooling transformations, so their absolute values can differ even with a single predictor. [Van Ginkel (2020)](https://doi.org/10.1007/s11336-020-09696-4)

Supply one result per imputation of the same observations, with consistent factor coding, model specification, and any fixed WLS weights. To pool again later, save `jaspResults` with `saveRDS()` and pass the result of `readRDS()` to `poolJaspResults()`.
The finite-df D1 calculation follows the tested versions of mice and mitml. With very few imputations its denominator df can be degenerate. For example, with three imputations and a two-parameter hypothesis the routine can return df of 4 or an undefined result, depending on the data. The pooler preserves finite positive results for parity with mice and reports an error for an undefined F or denominator df.

## Declaring a poolable table

The means example applies the same functions to an ordinary JASP table named `descriptives`. Its recipe binds `average`, `samplingSE`, and hidden `.miCompleteDf` to the three inputs of the `rubinScalar` rule. Its display mapping writes the pooled mean and SE back to the original two numeric columns.

Use `.jaspPoolingDescriptor()` to serialize the recipes and attach the string once to an existing data row under `.miPooling`. The generic reader discovers this field anywhere in the result tree. JASP serializes dot-prefixed row fields but excludes them from its visible schema. When a table uses `showSpecifiedColumnsOnly`, register the hidden fields with `addColumnInfo()` as well. This preserves the metadata in the native JSON without creating a result table or adding a displayed column.

| Recipe field | Meaning |
|---|---|
| `id`, `rule` | Name of the returned data frame and statistical rule to apply. |
| `keys` | Columns that identify the same row across imputations. |
| `identity` | Additional columns that must agree, such as units, the model specification or contrast coding. |
| `inputs` | Map from the rule's operands to actual source columns. |
| `carry`, `columns` | Map output names to source values that agree across imputations and to computed statistics, respectively. |
| `where`, `expectedKeys` | Optional row filter and ordered inventory of expected keys. Regression uses the inventory to detect rows lost from every imputation. |
| `display` | Labels to retain and a mapping from native table cells to pooled statistics. A related-row mapping can place a result on another row, such as the ANOVA Residual row. |

`rubinScalar` accepts an estimate, its within-imputation SE, and complete-data df. `jointZero` accepts term IDs, an estimate vector, the matching within-imputation covariance matrix, and complete-data df. Regression supplies the tested subset for each joint hypothesis. Both rules require the same estimand and complete-data df in every imputation. The point-estimate rules include `meanPoint` for arithmetic means, `rmsPoint` for root mean squares, `fisherR2` for ordinary R and R², and `adjustedFisherR2` for adjusted R². `commonValue` carries a numeric value only after checking equality across imputations. Other analyses can reuse these rules when their assumptions apply. The numerical reader still accepts earlier version 1 and 2 results. Rendering a pooled native report requires the version 3 display mapping.
