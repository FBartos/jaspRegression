# Multiple-imputation regression prototype

Install this branch of jaspRegression into the R library you use for headless JASP analyses. The examples were tested with R 4.5.2, jaspBase 0.20.6, jaspSyntax 1.4.7, jaspTools 0.21.0, mice 3.19.0, and mitml 0.4.5.

From the branch root, run either example in R:

```r
source("inst/examples/mi-ozone.R")
source("inst/examples/mi-cholesterol.R")
```

The ozone example tests a single slope. The cholesterol example adds a three-level age factor after BMI. Both scripts print the JASP and mice results together and leave the completed-data analyses in `jaspResults`. Run `source("examples/check-mi-pooling.R")` for the numerical comparisons and row-alignment checks.

## Implementation plan and scope

1. Impute once with mice. Run the fixed regression on each completed dataset using the module's syntax wrapper and the jaspSyntax form parser.
2. With `miPooling = TRUE`, the analysis adds companion tables to its regular output. They store model identity and complete-data df, unrounded coefficient estimates and SEs, keyed covariance entries including the intercept, and the coefficients tested by each overall or consecutive-block hypothesis.
3. The separate `poolJaspResults.R` file pools the saved results. It returns R data frames for coefficients, overall model tests, and changes between consecutive models, using JASP column names. A one-df test uses the squared pooled coefficient t and its Barnard-Rubin df. A multi-df test uses finite-df D1.
4. Compare with `mice::pool()` and `mice::D1()` on exactly the same completed data. Selection, bootstrap coefficients, and optimization are disabled for the prototype. Fit indices, descriptives, and diagnostic plots are available in individual runs only.

Supply one result per imputation of the same observations, with consistent factor coding, model specification, and any fixed WLS weights. To pool again later, save `jaspResults` with `saveRDS()` and pass the result of `readRDS()` to `poolJaspResults()`.
With very few imputations, the finite-df D1 reference can be undefined. The pooler reports the affected test in that case. Its numerical D1 routine is the one used by the tested version of mitml.
