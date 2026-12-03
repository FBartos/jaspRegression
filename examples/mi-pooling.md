# Multiple-imputation regression prototype

For module changes after infrastructure integration, start with the [maintainer guide to adding pooling](mi-pooling-maintainers.md). This walkthrough covers the demonstration, statistical decisions and the port to jaspBase.

Open R 4.5.2 in the root of this jaspRegression branch and source an example.

```r
source("inst/examples/mi-ozone.R")
source("inst/examples/mi-cholesterol.R")
source("inst/examples/mi-means.R")
source("inst/examples/mi-lm-contrasts.R")
```

The regression and sample-means examples restore their dependencies from `renv.lock`. The standalone contrast and case-diagnostics scripts use that project environment. The first run can take several minutes while it downloads packages and sets up the jaspTools resources. Later runs reuse the project library. On Windows, building packages from source requires Rtools45.

The ozone example tests a single slope. The cholesterol example adds a three-level age factor after BMI. Both keep one ordinary analysis per imputation in `jaspResults` and the pooled JASP report in `pooledAnalysis`. The examples compare their numerical results with mice. After running either regression example, open the individual or pooled report with:

```r
jaspTools::view(jaspResults[[1]])  # Standard single-dataset regression
jaspTools::view(pooledAnalysis)    # Pooled values in the same native tables
```

Run `source("examples/check-mi-rules.R")` for a quick check of the pooling calculations or `source("examples/check-mi-pooling.R")` for the full comparisons and discovery checks. The [maintainer guide](mi-pooling-maintainers.md#verify-the-analysis-change) lists focused reader and native-capture tests. `examples/check-mi-display.R` compares ordinary tables before and after the prototype changes and checks the pooled HTML in Chromium.

## Reading the pooling code

Start with `poolJaspAnalysis()` in [poolJaspResults.R](../inst/examples/poolJaspResults.R). It finds the annotated tables, pools and fills each table in a loop, then places the completed tables into the report. `poolJaspResults()` uses the same table loop for numerical output. Sourcing this file loads its companion scripts.

| To follow | Open |
|---|---|
| How tables, models and rows match across imputations, and how missing inputs are reported | [jaspPoolingInputs.R](../inst/examples/jaspPoolingInputs.R) |
| Which inputs each rule requires, how it checks them, and how it calculates the result | [jaspPoolingRules.R](../inst/examples/jaspPoolingRules.R) |
| Where pooled values, denominator df, and footnotes go in the report | [renderPooledJasp.R](../inst/examples/renderPooledJasp.R) |

In the rules file, start with `rubinScalar` for a coefficient and its SE. For an omnibus or model-change test, follow `jointZero` into `.poolJaspJoint()`: one tested coefficient uses the squared pooled t, and several use finite-df D1 with their covariance. The descriptive and Fisher-scale rules follow in their own sections.

## Choosing a column annotation

The [maintainer’s role and settings reference](mi-pooling-maintainers.md#choose-the-roles-for-the-table) lists the supported layouts, required inputs and optional arguments. The regression table pools signed part and partial coefficients and whole-term magnitudes as described below.

## Running and interpreting the examples

1. Impute once with mice. Run the fixed regression on each completed dataset using the module's syntax wrapper and the jaspSyntax form parser.
2. With `miPooling = TRUE`, the module registers each fitted model once and tags statistics in the existing table declarations. The mock obtains complete-data df and coefficient covariances from the fits.
3. `poolJaspAnalysis()` puts each pooled value in its original row and column. The report opens with the number of imputations and a key to the methods used. The joint-test markers are † for D1 and ‡ for D2. D3 is an R-only reference comparison. An em dash marks a numerical result without a pooled value, such as AIC. Structurally empty cells, such as the standardized intercept, stay empty. `poolJaspResults()` returns the numerical data frames. Both interfaces use each table’s declared CI level or default to 95% for an undeclared level.
4. Compare with `mice::pool()`, `mice::pool.r.squared()`, and `mice::D1()` on the same completed data. A one-df test uses the squared pooled coefficient t and its Barnard-Rubin df. A multi-df test uses finite-df D1. The prototype supports fixed models with ordinary coefficient estimates.

For unweighted regression with an intercept, the Model Summary follows the R² method in mice. Transform each model's multiple R using Fisher's z, average across imputations, then back-transform. The pooled R² is the square of this pooled R. For adjusted R², mice 3.19.0 applies the same transform to the signed square root of each adjusted R². Individual negative values are allowed. The prototype displays a footnoted `NA` when the pooled root is negative (squaring would reverse its sign), when the transform is undefined, or for mixed perfect and imperfect fits. Identical perfect values give one if the underlying fits pass the variance checks. Weighted and no-intercept fits are outside these R² recipes. [mice R² method](https://amices.org/mice/reference/pool.r.squared.html)

JASP's RMSE is its residual standard error. Pool the completed fits' residual variances and take the square root to report it in outcome units. ANOVA sums and mean squares are descriptive averages over the same completed fits. The average model and residual sums of squares add to the average total. The test statistic and denominator df come from the separate pooled test. Dividing the two displayed mean squares does not reconstruct that test, and the pooled test df are not the divisors for the mean squares.

The Standardized column averages each coefficient after JASP standardizes it within its completed dataset. Pooling stops if the set of defined coefficient estimates changes between imputations. Intercepts and factor contrasts stay empty. Continuous interactions follow JASP's standardization of the product term. The SE, test, and interval columns refer to the unstandardized coefficient. Model R and standardized slopes use different pooling transformations, so their absolute values can differ even with a single predictor. [Van Ginkel (2020)](https://doi.org/10.1007/s11336-020-09696-4)

Supply one result per imputation of the same observations, with consistent factor coding, model specification, and any fixed WLS weights. To pool again later, save both `jaspResults` and `poolingReference` with `saveRDS()` and supply them to the pooler after reopening.
The finite-df D1 calculation follows the tested versions of mice and mitml. With very few imputations its denominator df can be degenerate. For example, with three imputations and a two-parameter hypothesis the routine can return df of 4 or an undefined result, depending on the data. The pooler preserves finite positive results for parity with mice and returns `NA` for the affected test with a footnote explaining an undefined F or denominator df.

D2 has its own denominator df, which can exceed the residual df of any completed fit. Equal likelihood-ratio statistics across all retained fits give the infinite-df limit. For highly variable likelihood ratios, mitml can return a negative D2 statistic with p = 1. The report preserves this result.

## What makes results comparable

Apply one analysis and options form to every completed dataset. That fixes the model blocks, contrast choices, scale and output options. The reader compares the analysis name from the envelope or native results when present. For anonymous results, the caller supplies the guarantee that the same analysis and options produced each run. The pooler uses the analysis’s declared hypotheses and complete-data inputs.

| Decision | Justification and boundary |
|---|---|
| Check the ordered coefficient names for each model and require finite estimates and positive SEs. | A level can disappear or a coefficient can become aliased in a completed dataset. Magnitudes of valid estimates and SEs are expected to vary. Registered model IDs cover a hidden Coefficients table as well. |
| Check each annotated table's schema, row order, stable keys and pattern of defined estimates. | The form fixes the requested layout. These checks catch missing, duplicated or permuted contrasts and permit an intentionally empty cell when it is empty throughout. For a plain ID-keyed arithmetic mean, the row IDs establish structure and a missing numeric operand affects only that cell. |
| Require a common estimand and complete-data df for each inferential output in this fixed-model demo. | The workflow assumes the same observations, units, coding, weights and interpretation of the contrast in each completed dataset. A coefficient name alone cannot certify these properties for arbitrary imported fits. An analysis with a data-dependent reference grid must encode stable cell identities or supply an appropriate comparison rule. |
| Validate the inputs of the selected pooling rule. | Scalar Rubin pooling needs an estimate, its SE and complete-data df. D1 also needs the tested coefficients' covariance. A structurally compatible set of analyses can still give an undefined pooled test, particularly with few imputations. |

These checks establish compatibility for a declared rule. For ordinary fixed-rank linear regression, common residual df also checks consistency of the effective sample size. A future module with data-dependent df, such as a Satterthwaite approximation, needs its own declared treatment of df. The imputation model and its statistical assumptions remain the analyst's responsibility. [Rubin pooling in mice](https://amices.org/mice/reference/pool.html) · [D1 in mice](https://amices.org/mice/reference/D1.html)

## Failed imputations

Both entry points require the same explicit `reference` in strict and drop mode. The runner builds it once from the intended full design, before processing imputations. The ozone example uses complete reference rows. The cholesterol example retains the full case roster, fills missing numeric reference values with placeholders and checks the intended factor levels. A complete-case subset is suitable only when it preserves the intended rows, design and estimability. For the native integration, the runner should obtain the structure directly from the analysis and its known full design. It should never infer the target from the first or most frequent imputed fit. The F Change reference model has a separate purpose: it defines a hypothesis within one imputation.

```r
poolingReference <- jaspPoolingReference(fullStructureRun)
pooled <- poolJaspResults(jaspResults, reference = poolingReference, on_failure = "drop")
attr(pooled, "imputations")  # original index, retained flag, reason code and message
report <- poolJaspAnalysis(jaspResults, reference = poolingReference, on_failure = "drop")
jaspTools::view(report)
```

- **Reference checks.** Preflight compares each run with the intended model, outputs, ordered keys and table layout. A run that lost a factor level can be excluded even if it is the first run or most runs lost that level. A run that reveals a larger model than the reference signals an incomplete reference and stops the operation. The reference supplies structure only. Its estimates, SEs and residual df do not enter a pooled calculation, and passing a run as the reference never counts it a second time.
- **One retained set applies to the whole report.** At least two runs must survive. Every estimate, variance, df calculation and display uses those same runs and their actual count. The first retained run supplies the display layout. A disagreement in complete-data df among retained fixed-model fits stops pooling. After preflight, a numerical failure affects only that rule on that row. Its statistics become typed `NA` values, and the report attaches the reason to the affected cells, including a denominator df displayed on a related row. The numerical output stores the row-aligned reasons in `attr(output, "poolingFailure")`. The pooler never searches for a subset that makes a pooled test succeed.
- **Reporting.** The report gives the retained and attempted counts and lists each exclusion. Both entry points attach the preflight record in drop mode. Input positions identify the runs; named inputs also retain their supplied IDs.

Exclusion can change inference. For example, if fits fail preferentially when an imputation yields few observations in a treatment group, retained fits represent a selected set of draws. The pooled estimate and its between-imputation variance can both change. Report the exclusions and investigate their causes when interpreting the pooled result.

## Declarations, diagnostics and failure scope

| Situation | Production behaviour and reason |
|---|---|
| Missing reference, conflicting analysis names or a reference that omits a fitted model | Stop. The intended analysis must be known before choosing eligible imputations. |
| A run has a fit error, an error in a participating output or its collection, a dropped coefficient, an unusable required SE, or different ordered rows | Strict mode stops. Drop mode records the reason and excludes the entire run. Every healthy output uses the same retained set. |
| A plot or other nonparticipating result has an error | Pool the participating tables if the analysis completed and their inputs are usable. |
| Unknown pooling role or rule, malformed recipe, or invalid cell mapping attributable to a table | Show a pooling error in that table's original position. Omit its numerical outputs and expose the table name and reason in `attr(pooled, "tableErrors")`. An implementation error provides no evidence that an imputation should be discarded. |
| A declared rule is undefined after selection | Write a footnoted `NA` for the affected cells. Other statistics in the same table still use the retained runs. |
| Corrupt envelope or ambiguous source table identity | Stop when the pooler cannot establish which analysis or table owns the data. |

For module development and CI, run `validateJaspPoolingDeclarations(poolingReference)` on representative option combinations, including optional columns, empty rows and related ANOVA df rows. It uses the runtime parser to check column roles, rule inputs, output bindings and the reference display layout. It reports affected tables without fitting or pooling models. The production report localizes declaration errors even when the preflight was skipped during development.

## Optional pooling diagnostics and default warning

**Diagnostic companions.** Set `poolJaspAnalysis(..., diagnostics = TRUE)` to insert a diagnostics table immediately after each successfully pooled table with visible results. Each row identifies the source row, quantity, pooling rule and retained count. Rubin overtitles group the within, between and total variance, df, RIV, lambda, FMI and Monte Carlo error. D1 overtitles group the number of restrictions, joint RIV and denominator df. For a one-restriction F test the Rubin diagnostics describe the underlying signed coefficient. Point summaries have only the applicable common fields. Diagnostic companions are off by default.

**Monte Carlo precision warning.** For each displayed scalar Rubin estimate, calculate `sqrt(B / m) / sqrt(T)` from the between-imputation variance, retained count and total variance. Above 0.10, add one standard **Warning:** footnote to the original table identifying the affected estimates and percentages. The estimate and the imputation set are retained. The guideline concerns repeatability of the point estimate across imputation draws. Joint F tests and descriptive summaries have different precision criteria. [White, Royston & Wood](https://doi.org/10.1002/sim.4067)

## Statistical scope for future analyses

- **Fixed-model comparisons.** Run `source("inst/examples/mi-lm-comparisons.R")` for an R-only comparison of D1, D2 (Wald and likelihood), and D3 on the existing ANOVA and F Change hypotheses. For full-rank unweighted nested Gaussian models fitted to the same observations, the complete-data Wald statistic is `q * F`, where `q` is the numerator df. The likelihood-ratio statistic is `n * log1p(q * F / df2)`. The example checks both against `mice::D2()`. D3 also needs likelihoods at pooled parameter values for the full and reduced models. Model selection by forward or backward search is outside the metadata-only workflow.
- **Individual contrasts.** A contrast estimate and its own SE can use scalar Rubin pooling. The shared options define custom contrast weights. Reuse a stable comparison ID and include conditioning cells when needed. A module that derives cell order from the data must preserve cell identity across imputations. A joint test additionally needs the tested estimate vector and its covariance from the model record.
- **Sources of inputs.** A table can use its own cells and shared model information. Hiding the Coefficients table must leave a model-comparison test unchanged. The analysis certifies nesting and identifies the tested terms; the pooler checks cross-imputation compatibility.
- **Model metadata for covariance and D3.** Registration has access to the live fit and its named coefficients. A result saved for later pooling contains only what the adapter writes into it. The coefficient covariance table stores its matching coefficient estimates to compute the between-imputation covariance. For D3, the full and reduced unweighted Gaussian models can each supply the full coefficient vector, classical coefficient covariance (or design cross-product), RSS and sample size. These summaries permit likelihood evaluation at pooled parameters without storing observations. Collect the additional quantities only when requested.
- **Custom hypotheses and multiplicity.** When the analysis defines a joint hypothesis using independent rows of a contrast matrix L and a null vector h, it can register the named contrasts Lβ − h and L V L′, with V the within-fit coefficient covariance. The simple block test already stores exactly these quantities for a subset of coefficients tested against zero. If the full β and V are shared, a hypothesis needs only its definition. The scalar contrast-family annotation records the adjustment method and family identifier; for Holm, pool the individual tests and adjust their pooled p-values within that family. The finite-df reference example exercises the table API.
- **Native layout.** Adding pooled R² intervals would require both CI columns in the ordinary analysis and an interval rule. The implemented R² roles return point estimates. A prediction table needing future-observation intervals may request the residual scale once per model block in its table metadata.
- **Scale and uncertainty.** The current standardized slope is a point mean. A future second estimate/SE family would require a suitable within-fit SE for that standardized estimand and support for binding both families in one coefficient table. For a ratio, pool on the appropriate analysis scale and back-transform the estimate and CI for display. Per-imputation CI endpoints alone do not define scalar Rubin pooling.
- **Supported inference.** The demo supports scalar Rubin pooling, finite-df D1, D2 likelihood, total coefficient covariance, and declared descriptive and Fisher-scale rules. D2 Wald remains an R-only demonstration. D3 and D4 are outside the metadata-only implementation. [mice D2](https://amices.org/mice/reference/D2.html) · [mice D3](https://amices.org/mice/reference/D3.html)

## Regression coverage and design decisions

### Table and contrast coverage

The frequentist **Linear Regression** form has nine poolable tables in this mock. The cholesterol example includes coefficient covariance, collinearity and casewise diagnostics, including leverage. The coefficient table can be hidden independently.

| Native table | Coverage |
|---|---|
| Model Summary | R, R², adjusted R², RMSE and the F Change comparison. ΔR² is the difference between unrounded pooled raw R² values relative to the preceding block, with zero as the first baseline. AIC/BIC and Durbin–Watson statistics have no pooled rule here. |
| ANOVA | Overall regression test, including the residual-row denominator df; descriptive averages for SS/MS and common total df. This is a model omnibus table. It does not provide Type II or Type III tests for each term. |
| Coefficients | Unstandardized estimates and inference, plus point means of displayed standardized slopes. Factor and interaction coefficients use the fitted model's coding. Separate VIF, tolerance and Vovk–Sellke columns have no pooled rule here. |
| Coefficients Covariance Matrix | Preserves the native non-intercept upper triangle. Each cell uses the average within-fit covariance plus `(1 + 1/m)` times the between-imputation covariance of the two estimates. Each matrix row carries its own coefficient estimate once. Numerical outputs are named `covariance:<column term>`. |
| Descriptives | Rubin-pooled mean and SE, common per-variable N, and SD defined as the square root of the mean sample variance. |
| Regression Equations | Unannotated. An equation could be rebuilt from pooled slopes and intercept. |
| Part And Partial Correlations | Fisher-scale point estimates for signed one-coefficient effects and RMS for unsigned whole-term magnitudes in ordinary unweighted intercept models. |
| Collinearity Diagnostics | Eigenvalues, condition indices and coefficient variance proportions for the combined design, with their original model blocks and dimensions. |
| Influential Cases | Each displayed numeric value is averaged by case over the final fits. Optional columns include leverage, DFFITS, coefficient-specific DFBETAS, covariance ratio and squared Mahalanobis distance. The case number is the row ID. Single-fit flags appear in the ordinary reports. |
| Residuals Statistics | Average the completed-fit minima, maxima and means. Report SD as the square root of the mean within-fit sample variance, and N as a common count. The residual SD uses the sample variance of the residuals. Model Summary RMSE uses the residual df of the fit. |
| Bootstrap Coefficients; Response Optimizer Settings, Solution and Optimization Plot Summary | Outside the fixed ordinary-fit pooling workflow, as are forward/backward/stepwise selection. |

**Pooling settings.** Pass a named `rules` list to either pooling entry point. The prototype exposes `model_comparison`. Use the default `"coefficient"` for scalar Rubin or joint D1, or select `"likelihood"` for D2. Both choices use the same reference and completed analyses. A comparison saves both maximized log-likelihoods and the parameter-count difference. It saves tested coefficients and their covariance when the hypothesis can be expressed through those coefficients. [mice D2](https://amices.org/mice/reference/D2.html)

```r
# Both calls consume exactly the same completed analyses and reference.
coefficientReport <- poolJaspAnalysis(jaspResults, poolingReference)
likelihoodReport  <- poolJaspAnalysis(jaspResults, poolingReference,
                                      rules = list(model_comparison = "likelihood"))
```

**D3 remains a reference comparison in the R-only example.** It tests a nested-model hypothesis while accounting for missing information through likelihoods evaluated again at pooled parameter values. Saving maximized likelihoods supports likelihood D2. Exact general D3 also requires that second evaluation or a model-specific sufficient summary. Omitting D3 leaves the same hypotheses testable via D1/D2 but does not reproduce the D3 statistic, df or p-value. [mice D3](https://amices.org/mice/reference/D3.html)

**Contrast audit across regression forms.** In Linear Regression, a factor contributes individual coded coefficients; the overall F and an F Change for a multi-coefficient block are genuine joint tests. The form has no custom marginal-mean contrast table. In **Generalized Linear Model**, the Estimated Marginal Means table can test each mean against a specified null. Its separate Contrasts table computes each user-defined weighted combination as its own row, including differences of differences for interactions. It has no omnibus F that jointly tests the entered custom rows. A multivariate-t multiplicity adjustment is a simultaneous-inference procedure, distinct from such an omnibus test. The GLM Model Summary separately compares null and full models using F or likelihood/deviance tests depending on family. Logistic Regression has nested-model likelihood comparisons and one-df coefficient Wald tests. Bayesian regression reports model evidence and inclusion quantities, outside these frequentist rules. See [GLM backend](../R/generalizedlinearmodel.R), [EMM form](../inst/qml/common/EmmComponent.qml) and [logistic backend](../R/regressionlogistic.R).

**Scalar contrast demonstration.** [mi-lm-contrasts.R](../inst/examples/mi-lm-contrasts.R) uses a fixed BMI reference grid, stable comparison IDs, and each row's own estimate, SE and complete-data df. The family declaration `table$mi(family = tableId, adjust = options$marginalMeansPAdjustment)` binds the rows supplied with `setData()`. The adapter supports a common numeric null, pointwise CIs, and none/Holm/Hommel/Bonferroni p-value adjustment after pooling. No model covariance or other results table is consulted. This demonstrates a finite-df Gaussian EMM table. The separate GLM form also offers z tests, response/link scales, ratios and covariate grids based on completed-data means and SDs; these require matching estimands/scales before a port. Its multivariate-t, Scheffé and Tukey adjustments and simultaneous CIs need dedicated support. General custom joint hypotheses and Type II/III ANOVA remain separate from this scalar path.

The other regression forms have additional outputs outside this linear-model showcase. Frequentist Logistic Regression includes factor descriptives, multicollinearity and influence diagnostics, a confusion matrix and classification performance metrics. Generalized Linear Model includes model fit/goodness of fit, outlier and multicollinearity tables in addition to its coefficients and EMM outputs. Bayesian Linear and Logistic Regression have model comparison, posterior coefficient summaries and descriptives. These require their own choices about estimands and uncertainty.

### Choosing a model-comparison rule

Use the default coefficient-based test for the ordinary fixed-model workflow. One restriction uses the squared pooled t. Several restrictions use D1 and their within-imputation covariance. Select D2 likelihood when the planned analysis calls for a likelihood-ratio comparison of nested models fitted by comparable ML procedures. Adding a factor main effect can recode coefficients for an interaction already in the reduced model. When the model spaces are nested but the tested restrictions cannot be expressed as a subset of full-model coefficients equal to zero, the coefficient rule reports a footnoted NA for that comparison. D2 can still compare those models. The setting applies to the pooled ANOVA F row and F Change, with their associated df and p-values. Choose it before inspecting the pooled results. Comparative simulations found several procedures suitable in many ANOVA settings, with performance depending on the design. [Grund, Lüdtke & Robitzsch](https://simongrund1.github.io/publications/2016-methodology/)

### Part and partial correlations

**Part and partial correlation inference.** For a one-df signed partial correlation under ordinary independent Gaussian sampling, pool Fisher z = atanh(r) using approximate within-imputation variance 1/(N − k − 3), where k counts independent control columns excluding the intercept and focal predictor. Back-transform the pooled estimate and interval endpoints with tanh. For a signed one-df semipartial correlation, use a sampling variance appropriate to the increment in R². For example, the modified Aloe–Becker estimator in `statpsych::ci.spcor` uses the signed semipartial correlation, the full model's unadjusted R² and N; use its unrounded Fisher-scale variance for Rubin pooling. These are candidate rules with sampling assumptions. JASP's unsigned multi-df factor effects and weighted fits require their own justification. A test of a factor's contribution can reuse the joint model-comparison rule with the specific term-dropped reference. [Partial-correlation Fisher transform](https://online.stat.psu.edu/stat505/Lesson06) · [Semipartial estimator and assumptions](https://search.r-project.org/CRAN/refmans/statpsych/html/ci.spcor.html)

**Worked diagnostic summaries.** [mi-lm-case-diagnostics.R](../inst/examples/mi-lm-case-diagnostics.R) shows both residual summaries, casewise Cook's distances and flag frequencies, and a native-shaped collinearity table from the average normalized cross-product matrix. These are descriptive choices for the analysis model. Van Buuren and Groothuis-Oudshoorn's package paper illustrates residual distributions for a missing-data model (Figure 14). An applied MICE example averages within-imputation Cook's distances by case before applying an influence criterion. [Package paper](https://www.jstatsoft.org/article/view/v045i03/v45i03.pdf#page=45) · [Applied influence example, p. 23](https://www.nber.org/system/files/chapters/c15409/c15409.pdf#page=23)

**Point estimates in the native table.** Both numeric columns declare `mi("cor")`. The analysis supplies the native term key and one row scale for both values. It already has the full and term-dropped fits and the coefficient used to assign direction. A signed one-df contrast gives `tanh(mean(atanh(r)))`. A positive whole-term magnitude gives `sqrt(mean(r^2))`, preserving the average squared contribution. A two-level factor can be unsigned when its term label does not match its coefficient name. The same coding caveat applies to reordered interaction labels. Each column is pooled separately, so sign changes across imputations can affect the pooled part and partial differently. The native table reports point estimates only. Fisher pooling for signed partial correlations follows the miceadds approach. For signed semipartial correlations this is the prototype’s point-estimate convention. A future interval would require a semipartial-specific within-fit variance. [miceadds partial-correlation example](https://search.r-project.org/CRAN/refmans/miceadds/help/micombine.cor.html) · [Semipartial Fisher interval](https://search.r-project.org/CRAN/refmans/statpsych/html/ci.spcor.html)

A rank-preserving term deletion can occur when an interaction stays in the reduced model. A redundant or ambiguous comparison, inconsistent scales, a missing estimate or a weighted or no-intercept fit gives a footnoted NA. An identical signed endpoint in every fit returns that endpoint. Mixing a perfect signed correlation with any different value gives a footnoted NA. These rules require no within-fit correlation SE, covariance block or extra refit for pooling.

### Combined-design attachment

The native table annotates its model and dimension as `model` and `id`. Mark the numeric columns `eigenvalue`, `conditionIndex`, and `varianceProportion` (with the registered coefficient ID). The table constructor declares one function that supplies the cross-product for each registered fit.

```r
collDiagTable$mi(scaledCrossproduct = function(fit) crossprod(.linregGetScaledPredictorMatrix(fit)))
```

The mock checks coefficient order against the registered fit and saves one triangle of the matrix on the block's first row. The pooled table decomposes the equally weighted average once per model. Individual imputations can still be more ill-conditioned. A repeated eigenvalue leaves its individual variance proportions unidentified. A missing matrix affects only that model's diagnostic cells.

### Influential Cases

The case number uses `mi("id")`. The remaining numeric columns use `mi("gen")` to summarize the same case across the retained final fits. Pooling capture includes the full ordered model-frame roster, which the reference must also contain. Both the standardized-residual and Cook’s-distance cutoff fields remain editable for the pooled percentages. Turning capture off restores the selected row filter.

| Native column | Meaning of the pooled value |
|---|---|
| Outcome, predicted value, residual | Arithmetic mean of the completed outcomes, fitted values or raw residuals for that case. An observed outcome stays at its observed value. A missing outcome displays its mean imputation. Mean residual equals mean outcome minus mean fitted value. |
| Standardized residual | Mean of the signed residuals after each fit applies its own standardization. |
| Leverage, Cook’s distance | Mean hat-matrix diagonal or mean Cook’s distance across completed fits. |
| DFFITS, DFBETAS | Mean signed deletion effect on the fitted value or on the named coefficient, respectively, in the units of the diagnostic. Opposite directions can cancel. |
| Covariance ratio, Mahalanobis | Arithmetic mean of the per-fit covariance determinant ratios or of the squared distances returned by `stats::mahalanobis()`. |

For a mean in a plain ID-keyed table, an undefined input in any retained imputation gives a footnoted `NA` for that cell. In ordinary Linear Regression, deleting a unit-leverage case can lose rank and leave DFBETAS undefined. A case with zero WLS weight remains aligned by case number and can have unavailable influence diagnostics. Changes to case IDs, row order or coefficient structure still use the usual strict/drop checks.

Each quantity describes the completed fits. A prediction interval would require a variance rule for the intended prediction target. A declared threshold adds one numeric percentage column immediately after the source column, under the same overtitle. Single-fit threshold stars are omitted from the pooled table. [R regression deletion diagnostics](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/influence.measures.html) · [R squared Mahalanobis distance](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/mahalanobis.html)

**Published practice.** Nguyen, Carlin and Lee describe inspecting residuals against fitted values for each completed analysis dataset to see whether a pattern recurs. Chapdelaine et al. checked 20 completed datasets individually, investigated cases flagged in at least five, and retained them in the analyses. Steurer and Spiegel’s NBER working paper averaged per-fit Cook’s distances and used a cutoff of 4/n to define a common exclusion set. These are examples of different screening decisions. [Model-checking guidance](https://doi.org/10.1186/s12982-017-0062-6) · [Repeated-flag application](https://doi.org/10.1186/s12913-023-09468-7) · [Mean Cook’s distance application, §4.4](https://www.nber.org/system/files/chapters/c15409/c15409.pdf#page=23)

**Threshold percentages.** Each retained fit compares its own unrounded value with the cutoff declared by its analysis. `mi("gen", threshold = 4/n)` counts Cook’s distances strictly above 4/n. `mi("gen", threshold = c(-1, 1))` counts DFBETAS strictly outside [−1, 1]. An exact boundary value contributes zero. Each pooled row displays the percentage of its defined values that pass. Undefined values are excluded from the denominator, and zero defined values give NA. A table note explains reduced denominators. The native percentage format takes a numeric proportion (0.20 displays as 20%); the cell contains only the percentage. A fit-dependent bound that varies across runs is shown as a range in the heading.

Linear Regression uses the configured Cook’s-distance and standardized-residual cutoffs and the `influence.measures()` screening criteria for DFBETAS, DFFITS, covariance ratio and leverage. Outcomes, predictions, raw residuals and Mahalanobis distance retain their means alone. In the cholesterol example, the specified Cook’s cutoff is 4/25 = 0.16. Case 6 has mean Cook’s distance 0.083 and a threshold percentage of 20%.

### Column declarations

See [adding model information and choosing the comparison reference](mi-pooling-maintainers.md#add-model-information-only-where-the-layout-needs-it) for the module-facing API and row keys. The [native table declarations](../R/regressionlinear.R) and [shared diagnostic columns](../R/commonglm.R) show how Linear Regression uses it.

## Porting the mock to jaspBase

[R/jaspBasePoolingMock.R](../R/jaspBasePoolingMock.R) holds the proposed jaspBase API, its ordinary-lm adapter and the serializer for the prototype result format. The regression module owns its eligibility checks, column declarations, row keys and model registrations. The mock targets nine linear regression tables and an explicit scalar contrast layout. The sample-means example illustrates the existing lower-level wire format.

1. Move the column declaration helper and model registration API to jaspBase. Put the model registry on the results container and scope its lifetime to the analysis evaluation. Preserve model registration order and separate reference-only models from displayed blocks.
2. Extend the existing jaspTable R wrapper with the optional column annotation and stable row key. The mock uses an R6 subclass to accept these arguments. Existing calls without annotations still use the ordinary table defaults. The optional `visible` flag keeps the F Change definition available to the pooler when that column is hidden.
3. Store annotations, stable keys and the required fit summaries directly in native table metadata. Carry them through both result JSON and the native save/restore paths. The mock adapts them to the existing reader by writing hidden columns and one descriptor per table. Only coefficient IDs are saved for model compatibility. A fit is used locally to obtain the covariance for a requested joint test.
4. Update the reader in [jaspPoolingInputs.R](../inst/examples/jaspPoolingInputs.R) and the report writer in [renderPooledJasp.R](../inst/examples/renderPooledJasp.R) to consume the native metadata. During prototyping, regenerate example results after a format change. Introduce saved-file compatibility when the format ships. Remove the local constructor and subclass once jaspBase supplies the API.

Run `examples/check-mi-pooling.R` to compare the pooled results with mice and check serialization, missing rows and report placement. Run `examples/check-mi-display.R <output-directory> <Chromium-executable>` from the module root to compare ordinary result tables and their rendered HTML with the pre-demo module.
