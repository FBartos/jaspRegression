# Multiple-imputation pooling in jaspRegression

With the option `miPooling`, Linear Regression, Logistic Regression, Correlation and the Generalized Linear Model can be run on every completed data set and pooled with `jaspBase::poolJaspAnalysis()`. [`mi-pooling.R`](mi-pooling.R) is a worked example of Linear Regression that compares the results with mice. The [jaspBase guide](https://github.com/jasp-stats/jaspBase/blob/master/guides/mi-pooling.md) describes the pooling, and how tables are annotated for it. All four analyses need complete data and no bootstrapping.

## Linear Regression

| Table | Pooled results |
|---|---|
| Model Summary | R, R² and adjusted R² on the Fisher z scale. R² change is the difference between the pooled R² of successive models. RMSE is the root of the average residual variance. The F change tests the terms that a model adds to the previous one, with D1 or with the likelihood-ratio version of D2. Not pooled: AIC, BIC and the Durbin-Watson test. |
| ANOVA | D1 test of all predictors of a model. The residual degrees of freedom are the denominator degrees of freedom of that test. The sums of squares and mean squares are averages: their ratio is not the pooled F. |
| Coefficients | Rubin's rules, with tests and confidence intervals. The standardized estimates are averages. Not pooled: tolerance and VIF. |
| Descriptives | Means with Rubin's rules. SDs are roots of the average variance. |
| Part and partial correlations | Fisher's z for a covariate or an interaction of covariates, whose correlation has the sign of the coefficient. The root mean square for a factor, whose correlation has no sign. |
| Coefficients covariance matrix | Total covariance matrix of the pooled estimates. |
| Collinearity diagnostics | Eigenvalues, condition indices and variance proportions of the average scaled cross-product of the design matrices. |
| Casewise diagnostics | All cases, also in the separate runs: a case can be an outlier in some imputations only. This is the one table that the option changes. Attach case IDs with `jaspBase::jaspPoolingCases()` if the order of the cases may differ between the data sets. Every diagnostic is the average over the imputations, next to the percentage of imputations in which it passes its cutoff. |
| Residuals statistics | Averages. SDs are roots of the average variance. |

R, R² and the part and partial correlations are pooled only for unweighted models with an intercept. Pooling requires the Enter method, without bootstrapping or the response optimizer, and complete data.

## Logistic Regression

| Table | Pooled results |
|---|---|
| Model Summary | The ΔΧ² tests the terms that a model adds to the previous one, with D1 or with the likelihood-ratio version of D2. Not pooled: deviance, AIC, BIC and the pseudo R². |
| Coefficients | Rubin's rules with complete-data degrees of freedom of infinity, as the tests are z tests. Odds ratios and their confidence intervals are transformed after pooling. The standardized estimates are averages. With robust standard errors the Wald statistic is left out, because the ordinary one does not use them. |
| Multicollinearity | Not pooled. |
| Confusion matrix and performance metrics | Averages. |
| Casewise diagnostics | As in Linear Regression. |

Pooling requires the Enter method.

## Correlation

| Quantity | Pooled results |
|---|---|
| Pearson's r, Spearman's ρ, Kendall's τ | Rubin's rules for Fisher's z, with the standard error that the analysis reports for the effect size. p and the confidence interval follow from the pooled z, so with identical data sets p can still differ from the t test or exact test of the ordinary table. JASP's standard error of Kendall's effect size is the one of τ itself; pooling converts it to the Fisher z scale. |
| Partial correlations | Pearson's r as above, without a confidence interval. Spearman and Kendall without a test, because the analysis has no standard error for them. |
| One-sided alternatives | The correlations only. |
| Covariance | Average. |
| Assumption checks | Not pooled. |

## Generalized Linear Model

| Table | Pooled results |
|---|---|
| Model Summary | Tests of H₁ against H₀, with D1 or with the likelihood-ratio version of D2. Not pooled: deviance, AIC and BIC. |
| Model Fit | Not pooled. |
| Coefficients | Rubin's rules. The confidence intervals are based on the pooled standard errors. The ordinary ones are profile-likelihood intervals. |
| Estimated marginal means | On the scale of the link, then transformed back. |
| Contrasts | On the scale of the table. The p-values are adjusted after pooling. Not available: the multivariate-t adjustment. |
| Multicollinearity, largest residuals | Not pooled. |
| Casewise diagnostics | As in Linear Regression. |

Multinomial and ordinal models are included. Firth logistic regression is not, because its tests and intervals are based on the penalized likelihood.
