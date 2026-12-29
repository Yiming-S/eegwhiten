# Per-epoch channel covariance matrices from an EEG tensor

Computes one channel-by-channel covariance matrix per trial/epoch from a
3D EEG tensor. These covariances are the natural input for Riemannian
pipelines such as
[`tangent_space`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md)
and Euclidean / Riemannian recentering.

## Usage

``` r
epoch_covariances(
  X_tensor,
  lambda = 0,
  center = TRUE,
  shrinkage = NULL,
  cov_estimator = c("empirical", "regularized_tyler"),
  tyler_tol = 1e-06,
  tyler_max_iter = 200,
  tyler_eps = 1e-06
)
```

## Arguments

- X_tensor:

  Numeric 3D array `[n_trials, n_channels, n_time]`.

- lambda:

  For empirical covariances, a number in `[0, 1]` or `"auto"` controls
  shrinkage toward a scaled identity
  (`(1 - lambda) C + lambda (tr(C)/p) I`). `"auto"` selects a per-epoch
  Ledoit-Wolf intensity from that epoch's time samples. Useful when the
  number of time samples is small relative to the number of channels.
  Defaults to 0 (no shrinkage). When `center = TRUE` and
  `n_time <= n_channels`, empirical covariances are rank-deficient (not
  positive-definite) unless `lambda > 0`; a warning is emitted in that
  case.

- center:

  Logical; whether to subtract each channel's mean over time before
  computing the covariance.

- shrinkage:

  Deprecated; use `lambda`.

- cov_estimator:

  Use empirical covariance (default) or `"regularized_tyler"` for the
  trace-normalized shrinkage iteration described in
  [`whiten_model`](https://yiming-s.github.io/eegwhiten/reference/whiten_model.md).
  The latter requires `center = TRUE` and a numeric `lambda` in
  `(0, 1]`. The iteration incorporates this intensity once per step.

- tyler_tol:

  Relative Frobenius tolerance for the Tyler iterations.

- tyler_max_iter:

  Maximum number of Tyler iterations.

- tyler_eps:

  Numerical floor for squared Mahalanobis distances in the Tyler
  iterations. Regularized Tyler uses unit-length directions.

## Value

A list of `[n_channels x n_channels]` covariance matrices, one per
trial. They are suitable as
[`tangent_space`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md)
input when positive-definite. An epoch with zero total variance after
centering gives a zero empirical covariance and an error with
regularized Tyler estimation.

## See also

[`tangent_space`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md),
[`recenter`](https://yiming-s.github.io/eegwhiten/reference/recenter.md)

Other riemannian:
[`fit_cov_subspace()`](https://yiming-s.github.io/eegwhiten/reference/fit_cov_subspace.md),
[`riemann_distance()`](https://yiming-s.github.io/eegwhiten/reference/riemann_distance.md),
[`spd_mean()`](https://yiming-s.github.io/eegwhiten/reference/spd_mean.md),
[`tangent_space()`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md),
[`untangent_space()`](https://yiming-s.github.io/eegwhiten/reference/untangent_space.md)

## Examples

``` r
set.seed(1)
X <- array(rnorm(20 * 8 * 64), dim = c(20, 8, 64))
covs <- epoch_covariances(X, lambda = 0.05)
length(covs)
#> [1] 20
short <- epoch_covariances(X[, , 1:6], lambda = 0.4,
                           cov_estimator = "regularized_tyler")
```
