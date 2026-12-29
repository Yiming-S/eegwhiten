# Automatically Tune Whitening Hyperparameters

Performs cross-validation across candidate whitening configurations and
returns the best model fit on full data.

## Usage

``` r
auto_tune_whitening(
  X,
  y = NULL,
  methods = c("SVD", "ZCA", "ZCA-cor", "PCA", "PCA-cor", "Cholesky"),
  n_comp_grid = NULL,
  var_threshold_grid = NULL,
  lambda_grid = list("auto", 0, 0.05, 0.1),
  lambda_method = c("oas", "lw"),
  shrink_target = c("identity", "diagonal"),
  cov_estimator_grid = "empirical",
  sample_weight = NULL,
  cv_folds = 5L,
  seed = NULL,
  scoring = c("auto", "unsupervised", "accuracy", "legacy", "gaussian_loglik"),
  score_fn = NULL,
  tyler_tol = 1e-06,
  tyler_max_iter = 200,
  tyler_eps = 1e-06,
  eig_method = c("auto", "base", "rspectra"),
  fast = FALSE,
  sign_reference = NULL,
  top_n = 5L,
  fast_tune = TRUE,
  fold_id = NULL
)
```

## Arguments

- X:

  Numeric matrix `[n_samples x n_features]`.

- y:

  Optional labels for supervised tuning. With explicit
  `scoring = "gaussian_loglik"`, only the length is checked. Labels do
  not affect folds or scoring in that mode.

- methods:

  Candidate whitening methods.

- n_comp_grid:

  Optional integer grid for `n_comp`.

- var_threshold_grid:

  Optional numeric grid in `(0, 1]` for `var_threshold`.

- lambda_grid:

  Candidate shrinkage values. Can include numeric values in `[0, 1]` and
  `"auto"`.

- lambda_method:

  Method used when `lambda = "auto"`.

- shrink_target:

  Covariance shrinkage target passed to
  [`whiten_model`](https://yiming-s.github.io/eegwhiten/reference/whiten_model.md);
  one of `"identity"` or `"diagonal"`.

- cov_estimator_grid:

  Candidate covariance estimators. Choices are `"empirical"`, `"mcd"`,
  `"tyler"` and `"regularized_tyler"`. The last uses a positive numeric
  `lambda` inside each iteration and requires the identity target. Its
  grid skips zero and `"auto"`. Each strength is fitted separately. For
  both Tyler estimators a non-converged training fit fails its fold.

- sample_weight:

  Optional sample weights (used in training folds).

- cv_folds:

  Number of random folds. Stratification requires at least this many
  samples per class. Ignored when `fold_id` is supplied.

- seed:

  Optional random seed.

- scoring:

  With `"auto"`, use nearest-centroid `"accuracy"` when labels are
  supplied and `"unsupervised"` otherwise. The unsupervised score is the
  negative Frobenius norm of the difference between the validation
  covariance and the identity, divided by the square root of the output
  dimension. `"legacy"` uses the previous negative sum of the absolute
  mean variance error and the off-diagonal Frobenius norm. These two
  scores need two validation rows per fold. `"gaussian_loglik"` compares
  full-dimensional covariance models by mean held-out Gaussian log
  density and allows singleton validation folds. See Details.

- score_fn:

  Optional custom scoring function. For unsupervised tuning, called as
  `score_fn(Z_valid)`. For supervised tuning, called as
  `score_fn(Z_train, y_train, Z_valid, y_valid)`. Each Z is a matrix of
  transformed rows using only the training fit. Return one finite number
  per fold. Higher scores win. Leave this argument `NULL` with
  `scoring = "gaussian_loglik"`.

- tyler_tol:

  Convergence tolerance for Tyler covariance.

- tyler_max_iter:

  Maximum iterations for Tyler covariance.

- tyler_eps:

  Numerical stabilization floor for Tyler covariance.

- eig_method:

  Eigen solver backend.

- fast:

  Logical; fast mode for eigensolver.

- sign_reference:

  Optional reference vectors for sign stabilization.

- top_n:

  Number of top configurations retained in the summary table.

- fast_tune:

  Logical; if `TRUE` (default), use an analytic shrinkage path for
  `"PCA"`, `"SVD"` and `"ZCA"` (all methods for `"gaussian_loglik"`)
  with empirical or Tyler covariance, `shrink_target = "identity"`, no
  `sample_weight`, and no `sign_reference`. Each fold's covariance is
  eigendecomposed once (with an exact base solver, so `eig_method` and
  `fast` are not used for these candidates) and reused across the entire
  `lambda`/`n_comp`/`var_threshold` grid, which can be dramatically
  faster. Set to `FALSE` to force a full model refit per candidate.
  Folds with a nearly isotropic target or numerically singular
  covariance use the full fit to handle eigenvalue ties and rank
  selection.

- fold_id:

  Optional numeric, character or factor vector with one fold label per
  row. Each distinct label defines one validation set. Use subject or
  session IDs to hold out entire groups. Each training set needs at
  least two rows and, for supervised scoring, all classes.

## Value

A list of class `whiten_tune` containing the best model, best
parameters, cross-validation ranking, the row assignments `fold_id`, and
a `failures` data frame with each failed configuration, fold label and
error. Only candidates with finite scores on every fold are ranked. The
ranking column `mean_explained_var` averages the fraction of the fitted
spectrum retained across training folds (correlation spectrum for
PCA-cor, 1 for full dimensions). Folds are weighted equally. Ties in
mean score favor lower standard deviation, then the original grid order.
For built-in `"accuracy"`, `"unsupervised"` and `"gaussian_loglik"`
scores, ranking compares means and standard deviations to 12 significant
digits to ignore roundoff. Custom scores retain full precision. Gaussian
results include `score_units` and `score_space`. A selected Tyler fit
includes `tyler_iterations` and `tyler_converged` for the final fit.

## Details

For `scoring = "gaussian_loglik"`, each fold estimates a center \\\mu\\
and covariance \\S\\ on the training rows. For a held-out row \\x\\ with
\\p\\ channels the score in nats is \$\$-\frac{1}{2}\left\[p\log(2\pi) +
\log\det S + (x-\mu)^\top S^{-1}(x-\mu)\right\].\$\$ The fold score
averages these log densities over its validation rows. Higher scores
indicate better predictive density under the Gaussian model. All
candidates must describe the same observed variables in the same units.
Leave `n_comp_grid` and `var_threshold_grid` `NULL`. A reduced transform
would need a model for the discarded directions. All whitening methods
give the same density for a fixed center and covariance, so one method
suffices to compare estimators.

## References

Engemann, D. A. and Gramfort, A. (2015). Automated model selection in
covariance estimation and spatial whitening of MEG and EEG signals.
NeuroImage, 108, 328-342.
[doi:10.1016/j.neuroimage.2014.12.040](https://doi.org/10.1016/j.neuroimage.2014.12.040)

## See also

[`whiten_model`](https://yiming-s.github.io/eegwhiten/reference/whiten_model.md),
[`report_whitening`](https://yiming-s.github.io/eegwhiten/reference/report_whitening.md)

## Examples

``` r
set.seed(42)
X <- matrix(rnorm(150 * 6), 150, 6)
tuned <- auto_tune_whitening(
  X,
  methods = c("PCA", "ZCA"),
  n_comp_grid = c(3),
  lambda_grid = list(0, 0.1),
  cv_folds = 3, seed = 1, top_n = 4
)
head(tuned$ranking)
#>   method n_comp var_threshold lambda cov_estimator mean_score   sd_score
#> 1    PCA      3            NA    0.1     empirical -0.2951358 0.06301186
#> 2    PCA      3            NA      0     empirical -0.3022695 0.06151731
#> 3    PCA     NA            NA    0.1     empirical -0.3948762 0.05494795
#> 4    ZCA     NA            NA    0.1     empirical -0.3948762 0.05494795
#>   n_success mean_explained_var
#> 1         3          0.5859150
#> 2         3          0.5954611
#> 3         3          1.0000000
#> 4         3          1.0000000
# Hold out one entire recording at a time
sessions <- rep(c("A", "B", "C"), each = 50)
auto_tune_whitening(X, methods = "ZCA", fold_id = sessions)
#> <whiten_tune>
#>   scoring     : unsupervised 
#>   cv_folds    : 3 
#>   best method : ZCA 
#>   best n_comp : NA 
#>   best lambda : auto 
#>   best cov_est: empirical 
#>   top 4 configurations:
#>  method n_comp var_threshold lambda cov_estimator mean_score   sd_score
#>     ZCA     NA            NA   auto     empirical -0.3322644 0.08906488
#>     ZCA     NA            NA    0.1     empirical -0.4359845 0.08866262
#>     ZCA     NA            NA   0.05     empirical -0.4458181 0.08784189
#>     ZCA     NA            NA      0     empirical -0.4562210 0.08700123
#>  n_success mean_explained_var
#>          3                  1
#>          3                  1
#>          3                  1
#>          3                  1
# Compare training covariances using the held-out channels in original units.
density_fit <- auto_tune_whitening(
  X, methods = "ZCA", scoring = "gaussian_loglik", fold_id = sessions,
  cov_estimator_grid = c("empirical", "regularized_tyler"),
  lambda_grid = list("auto", 0.1, 0.5)
)
density_fit$ranking
#>   method n_comp var_threshold lambda     cov_estimator mean_score   sd_score
#> 1    ZCA     NA            NA   auto         empirical  -8.451249 0.07040027
#> 2    ZCA     NA            NA    0.5 regularized_tyler  -8.488918 0.05709239
#> 3    ZCA     NA            NA    0.5         empirical  -8.489507 0.06153998
#> 4    ZCA     NA            NA    0.1         empirical  -8.548151 0.06589009
#> 5    ZCA     NA            NA    0.1 regularized_tyler  -8.564920 0.06444868
#>   n_success mean_explained_var
#> 1         3                  1
#> 2         3                  1
#> 3         3                  1
#> 4         3                  1
#> 5         3                  1
```
