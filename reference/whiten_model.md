# Fit a whitening model for EEG data

The input matrix `X` is assumed to have trials/epochs in rows and
channels or features in columns. This function estimates a centering
vector and a whitening matrix, optionally using regularization
(shrinkage) and dimensionality reduction.

## Usage

``` r
whiten_model(
  X,
  center = TRUE,
  method = c("SVD", "ZCA", "ZCA-cor", "PCA", "PCA-cor", "Cholesky"),
  n_comp = NULL,
  var_threshold = NULL,
  lambda = "auto",
  lambda_method = c("oas", "lw"),
  sample_weight = NULL,
  cov_estimator = c("empirical", "mcd", "tyler", "regularized_tyler"),
  tyler_tol = 1e-06,
  tyler_max_iter = 200,
  tyler_eps = 1e-06,
  eig_method = c("auto", "base", "rspectra"),
  fast = FALSE,
  sign_reference = NULL,
  shrink_target = c("identity", "diagonal"),
  na_action = c("error", "omit")
)
```

## Arguments

- X:

  Numeric matrix \[n_trials x n_channels\].

- center:

  Logical; whether to subtract column means before computing the
  covariance.

- method:

  Whitening method; one of `"SVD"`, `"ZCA"`, `"ZCA-cor"`, `"PCA"`,
  `"PCA-cor"`, `"Cholesky"`. Underscore aliases `"ZCA_cor"` and
  `"PCA_cor"` are also accepted.

- n_comp:

  Integer (optional); Number of components to keep. Only applicable for
  "PCA", "PCA-cor", and "SVD".

- var_threshold:

  Numeric in (0, 1\]; cumulative explained variance threshold for
  automatic component selection. Ignored by non-reduction methods.

- lambda:

  Numeric in \[0, 1\] for covariance shrinkage, or `"auto"` for
  unweighted empirical covariance. Zero leaves the estimate unchanged
  and one gives full shrinkage. For `"regularized_tyler"`, supply a
  number in (0, 1\] and use `shrink_target = "identity"`.

- lambda_method:

  Method used when `lambda = "auto"`. One of `"oas"` or `"lw"`.

- sample_weight:

  Optional non-negative sample weights with length `nrow(X)`.

- cov_estimator:

  One of `"empirical"`, `"mcd"`, `"tyler"` or `"regularized_tyler"`.
  Both Tyler estimators require `center = TRUE`.

- tyler_tol:

  Relative Frobenius tolerance for the Tyler iterations.

- tyler_max_iter:

  Maximum number of Tyler iterations.

- tyler_eps:

  Numerical floor for squared Mahalanobis distances in the Tyler
  iterations. Regularized Tyler uses unit-length directions.

- eig_method:

  Eigen solver backend; one of `"auto"`, `"base"`, or `"rspectra"`.

- fast:

  Logical; if `TRUE`, allow faster approximate settings for iterative
  eigensolvers.

- sign_reference:

  Optional reference vectors used for stable component sign orientation
  in `"PCA"`, `"PCA-cor"`, and `"SVD"`.

- shrink_target:

  Covariance shrinkage target; one of `"identity"` (shrink toward a
  scaled identity `(tr(S)/d) I`, the default) or `"diagonal"` (shrink
  correlations toward zero while preserving the per-channel variances
  `diag(S)`). `lambda = "auto"` works with both: it uses Ledoit-Wolf /
  OAS for the identity target and the scale-invariant Schaefer-Strimmer
  intensity for the diagonal target (`lambda_method` is then ignored).

- na_action:

  How to handle non-finite values in `X`; one of `"error"` (default) or
  `"omit"` (drop offending rows/trials with a warning).

## Value

A `whiten_model` with the fitted transform, `channel_names` (NULL for
positional matching) and `kept_rows` (original row indices of the
initial training data retained after omission). For both Tyler
estimators, `tyler_converged` and `tyler_iterations` record the
convergence status and iteration count. If the iteration limit is
reached without convergence, the final iterate is returned with a
warning.

## Details

With a rank-deficient covariance, use shrinkage or specify `n_comp` or
`var_threshold` for PCA, PCA-cor or SVD. Only directions above the
numerical rank tolerance can be retained. Correlation-based methods
require positive variances.

For short windows with more channels than observations,
`"regularized_tyler"` starts at the identity, shrinks each Tyler update
toward the identity by `lambda`, then normalizes the trace to the number
of channels (Chen, Wiesel and Hero, 2011, equations 8-9). This completes
the shrinkage step. In contrast, `"tyler"` applies the supplied
shrinkage once after estimating the scatter.

The published iteration estimates shape for centered elliptical data.
This implementation subtracts the weighted mean and uses normalized
sample weights in the iteration. Zero-weight rows do not contribute.
Regularized Tyler skips zero-length centered rows with a warning and
requires positive total variance. Both Tyler estimators recover scale
using the weighted median of positive squared Mahalanobis distances
divided by the median of a chi-squared distribution with one degree of
freedom per channel. This Gaussian calibration restores measurement
units. The empirical covariance of transformed data can differ from the
identity.

## References

Chen, Y., Wiesel, A. and Hero, A. O. III (2011). Robust Shrinkage
Estimation of High-Dimensional Covariance Matrices. *IEEE Transactions
on Signal Processing*, 59(9), 4097-4107.
[doi:10.1109/TSP.2011.2138698](https://doi.org/10.1109/TSP.2011.2138698)

## See also

[`predict.whiten_model`](https://yiming-s.github.io/eegwhiten/reference/predict.whiten_model.md)
to apply the model,
[`unwhiten`](https://yiming-s.github.io/eegwhiten/reference/unwhiten.md)
for inverse transforms,
[`whiten_fit`](https://yiming-s.github.io/eegwhiten/reference/whiten_fit.md)
for the low-level API,
[`whiten_matrix`](https://yiming-s.github.io/eegwhiten/reference/whiten_matrix.md)
for one-shot whitening,
[`check_whitening`](https://yiming-s.github.io/eegwhiten/reference/check_whitening.md)
for diagnostics.

## Examples

``` r
set.seed(42)
X_train <- matrix(rnorm(300 * 16), 300, 16)
colnames(X_train) <- paste0("Ch", 1:16)

m <- whiten_model(X_train, method = "PCA", var_threshold = 0.95,
                  lambda = "auto")
Z <- predict(m, X_train)
print(m)
#> <whiten_model>
#>   method      : PCA 
#>   dimensions  : 16 -> 16 
#>   n_comp      : 16 
#>   var_threshold: 0.95 
#>   explained_var: 1 
#>   lambda      : 1 
#>   shrink_target: identity 
#>   eig_method  : auto 
#>   fast_mode   : FALSE 
#>   cov_estimator: empirical 
#>   weighted_fit: FALSE 
#>   n_obs       : 300 
#>   updates     : 0 
#>   lambda_mode :auto (oas)

short <- whiten_model(X_train[1:10, ], method = "ZCA",
                      cov_estimator = "regularized_tyler", lambda = 0.3)
short$tyler_converged
#> [1] TRUE
```
