# Multiple-imputation pooling of Linear Regression

With the option `miPooling`, Linear Regression can be run on every completed data set and pooled with `jaspBase::poolJaspAnalysis()`. [`mi-pooling.R`](mi-pooling.R) is a worked example that compares the results with mice. The [jaspBase guide](https://github.com/jasp-stats/jaspBase/blob/master/guides/mi-pooling.md) describes the pooling, and how tables are annotated for it.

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
