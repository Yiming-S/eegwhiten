# Introduction to eegwhiten

## Overview

`eegwhiten` provides covariance whitening and covariance-based
transfer-learning tools for EEG and other multichannel signals. The core
is a model-based fit/transform workflow:

- **Rows** are trials/epochs/samples; **columns** are channels/features.
- Fit once on training data, then apply to new data.
- Six whitening methods, covariance shrinkage, robust estimators,
  dimensionality reduction, and cross-validated tuning.

On top of whitening it adds the pieces needed for cross-session /
cross-subject work: **Euclidean alignment** and **per-domain
recentering**, **Riemannian tangent-space** mapping, and
**generalized-eigenvalue (“relative”) whitening**.

``` r

library(eegwhiten)
```

## Quick start: fit, transform, invert

``` r

mix <- chol(toeplitz(0.7^(0:15)))
X_train <- matrix(rnorm(300 * 16), 300, 16) %*% mix
X_test  <- matrix(rnorm(120 * 16), 120, 16) %*% mix
colnames(X_train) <- paste0("Ch", 1:16)
colnames(X_test)  <- colnames(X_train)

m <- whiten_model(X_train, method = "PCA", var_threshold = 0.95, lambda = "auto")
print(m)
#> <whiten_model>
#>   method      : PCA 
#>   dimensions  : 16 -> 13 
#>   n_comp      : 13 
#>   var_threshold: 0.95 
#>   explained_var: 0.9625 
#>   lambda      : 0.0372 
#>   shrink_target: identity 
#>   eig_method  : auto 
#>   fast_mode   : FALSE 
#>   cov_estimator: empirical 
#>   weighted_fit: FALSE 
#>   n_obs       : 300 
#>   updates     : 0 
#>   lambda_mode :auto (oas)

Z_test <- predict(m, X_test)
dim(Z_test)
#> [1] 120  13

# Inverse transform (note: model-first argument order)
X_rec <- unwhiten(m, Z_test)
dim(X_rec)
#> [1] 120  16
```

## Diagnostics

Whitening targets the fitted covariance. Shrinkage and changes between
training and test data can leave residual covariance.
[`check_whitening()`](https://yiming-s.github.io/eegwhiten/reference/check_whitening.md)
reports several measures, including a bounded `whiteness` score in
`[0, 1]`.

``` r

d <- check_whitening(predict(m, X_train))
c(diag_mean = d$diag_mean, offdiag_frob = d$offdiag_frob,
  whiteness = d$whiteness, logdet = d$logdet)
#>     diag_mean  offdiag_frob     whiteness        logdet 
#>  9.610668e-01  6.243396e-15  9.334432e-01 -5.370078e-01
```

Compare the input correlations and the held-out output covariance.

``` r

par(mfrow = c(1, 2), mar = c(1, 1, 2.5, 1))
heat(cor(X_test), "before: cor(X)")
heat(cov(predict(m, X_test)), "after: cov(Z)")
```

![Side-by-side heatmaps showing strong input correlation before
whitening and an approximately diagonal covariance matrix after
whitening.](eegwhiten-intro_files/figure-html/vis-before-after-1.png)

## Whitening methods

| Method   | Description                          | Dim. reduction |
|----------|--------------------------------------|:--------------:|
| PCA      | Eigen-decomposition based            |      Yes       |
| PCA-cor  | PCA on correlation (scale-invariant) |      Yes       |
| SVD      | Same spectral transform as PCA       |      Yes       |
| ZCA      | Zero-phase, closest to original data |       No       |
| ZCA-cor  | ZCA on correlation                   |       No       |
| Cholesky | Cholesky factorization               |       No       |

To whiten average-referenced data without adding variance to the null
direction, restrict the transform to the positive subspace. Named
columns are matched to their training order at prediction time.

``` r

X_avg <- X_train - rowMeans(X_train)
reduced <- whiten_model(X_avg, method = "PCA", var_threshold = 1, lambda = 0)
reduced$dim_out
#> [1] 15
```

## Regularization and shrinkage targets

Covariance shrinkage stabilizes whitening for high-dimensional /
low-sample data. `lambda = "auto"` chooses the intensity with OAS or
Ledoit-Wolf. The target is a scaled identity by default, or `"diagonal"`
to shrink correlations toward zero while preserving each channel’s
variance.

``` r

m_auto <- whiten_model(X_train, method = "ZCA", lambda = "auto", lambda_method = "oas")
m_auto$lambda
#> [1] 0.03719743

m_diag <- whiten_model(X_train, method = "ZCA", lambda = 0.3, shrink_target = "diagonal")
m_diag$shrink_target
#> [1] "diagonal"
```

### Regularized Tyler estimation for short windows

With ten observations across sixteen channels, centering limits the
empirical covariance rank to nine. The regularized Tyler estimator of
[Chen, Wiesel and Hero (2011)](https://doi.org/10.1109/TSP.2011.2138698)
shrinks each shape update toward the identity and rescales its trace to
the number of channels. Use `center = TRUE`,
`shrink_target = "identity"` and a numeric `lambda` in (0, 1\]. The
package estimates scale from the median squared Mahalanobis distance
with Gaussian calibration.

``` r

short <- whiten_model(X_train[1:10, ], method = "ZCA",
                      cov_estimator = "regularized_tyler", lambda = 0.3)
short$tyler_converged
#> [1] TRUE
short$tyler_iterations
#> [1] 30
max(abs(short$W %*% short$cov %*% t(short$W) - diag(16)))
#> [1] 1.998401e-15
```

This residual checks the fitted covariance. The sample covariance of ten
transformed rows still has rank at most nine. The ordinary `"tyler"`
option applies the requested shrinkage after fitting. The `"mcd"` option
requires **robustbase**.

## Spatial filters and patterns

The whitening filters (rows of `W`) and the corresponding forward
patterns are both available. Patterns – not raw filter weights – are the
right object to interpret as scalp topographies (Haufe et al., 2014).

``` r

fp <- whitening_patterns(whiten_model(X_train, method = "PCA", n_comp = 4))
dim(fp$filters)   # components x channels
#> [1]  4 16
dim(fp$patterns)  # channels x components
#> [1] 16  4
```

## Hyperparameter tuning

[`auto_tune_whitening()`](https://yiming-s.github.io/eegwhiten/reference/auto_tune_whitening.md)
cross-validates over methods and parameters and returns a tuned object
you can predict with directly.

``` r

tuned <- auto_tune_whitening(
  X_train, methods = c("PCA", "ZCA"),
  n_comp_grid = c(8, 12), lambda_grid = list("auto", 0.1),
  cv_folds = 3, seed = 123, top_n = 4
)
print(tuned)
#> <whiten_tune>
#>   scoring     : unsupervised 
#>   cv_folds    : 3 
#>   best method : PCA 
#>   best n_comp : 8 
#>   best lambda : auto 
#>   best cov_est: empirical 
#>   top 4 configurations:
#>  method n_comp var_threshold lambda cov_estimator mean_score   sd_score
#>     PCA      8            NA   auto     empirical -0.3852697 0.07208917
#>     PCA      8            NA    0.1     empirical -0.3857703 0.07237298
#>     PCA     12            NA    0.1     empirical -0.4647983 0.06273726
#>     PCA     12            NA   auto     empirical -0.4726498 0.07290319
#>  n_success mean_explained_var
#>          3          0.8685521
#>          3          0.8510205
#>          3          0.9373047
#>          3          0.9466559

Z <- predict(tuned, X_test)   # uses the best model
dim(Z)
#> [1] 120   8
```

### Select a covariance estimator by held-out likelihood

The next example divides the training data into five simulated sessions.
For each session, the other four determine the center and covariance.
The score averages the held-out Gaussian log densities in the original
channel space, including the log determinant of the fitted covariance.
The ranking gives each session equal weight, even for unequal session
sizes. See [Engemann and Gramfort
(2015)](https://doi.org/10.1016/j.neuroimage.2014.12.040) for
likelihood-based covariance model selection in MEG and EEG.

``` r

session <- rep(1:5, each = 60)
density_fit <- auto_tune_whitening(
  X_train, methods = "ZCA", scoring = "gaussian_loglik", fold_id = session,
  cov_estimator_grid = c("empirical", "regularized_tyler"),
  lambda_grid = c(0.1, 0.3, 0.6)
)
density_fit$ranking[, c("cov_estimator", "lambda", "mean_score", "n_success")]
#>       cov_estimator lambda mean_score n_success
#> 1 regularized_tyler    0.1  -18.17856         5
#> 2         empirical    0.1  -18.17898         5
#> 3 regularized_tyler    0.3  -18.52784         5
#> 4         empirical    0.3  -18.79632         5
#> 5 regularized_tyler    0.6  -19.55157         5
density_fit$failures
#>  [1] method             n_comp             var_threshold      lambda            
#>  [5] cov_estimator      mean_score         sd_score           n_success         
#>  [9] mean_explained_var fold_id            error             
#> <0 rows> (or 0-length row.names)
dim(predict(density_fit, X_test))
#> [1] 120  16
```

A higher mean score in nats per observation indicates better predictive
density. Compare the same channels in the same units. Leave the
dimension grids unset because a truncated transform does not specify a
density in the discarded directions. One method suffices for a fixed
center and covariance. An unconverged Tyler fit disqualifies that
candidate. The selected model is refitted on all training rows before
predicting the separate test data.

## Cross-session / cross-subject transfer

Independent per-matrix whitening removes the very between-session
covariance structure transfer learning needs. `eegwhiten` offers
alignment instead.

**Per-domain recentering**
([`recenter()`](https://yiming-s.github.io/eegwhiten/reference/recenter.md))
aligns each session by its *own* covariance, mapping every domain to the
identity – the Euclidean Alignment idea of He and Wu (2019):

``` r

X_list <- list(
  matrix(rnorm(200 * 8), 200, 8),
  matrix(rnorm(180 * 8), 180, 8) %*% diag(1:8)  # a shifted session
)

out <- whiten_batch(X_list, mode = "recenter")
round(diag(cov(out[[2]]$Z)), 3)   # each domain -> identity
#> [1] 1 1 1 1 1 1 1 1
```

Across several drifting sessions, recentering collapses the
between-session Riemannian distances toward zero:

``` r

sessions <- lapply(1:6, function(s) {
  S <- crossprod(matrix(rnorm(64), 8, 8)) + diag(8)
  matrix(rnorm(200 * 8), 200, 8) %*% chol(S * runif(1, 0.5, 2))
})
pair_d <- function(cl) {
  d <- c(); k <- length(cl)
  for (i in 1:(k - 1)) for (j in (i + 1):k) d <- c(d, riemann_distance(cl[[i]], cl[[j]]))
  d
}
raw <- pair_d(lapply(sessions, cov))
rc  <- pair_d(lapply(whiten_batch(sessions, mode = "recenter"), function(o) cov(o$Z)))
boxplot(list(raw = raw, recentered = rc), ylab = "pairwise Riemannian distance",
        col = c("#FDDBC7", "#2166AC"), main = "between-session distance")
```

![Boxplot comparing pairwise Riemannian distances before and after
recentering, with recentered sessions much closer
together.](eegwhiten-intro_files/figure-html/vis-align-1.png)

**Euclidean alignment**
([`euclidean_alignment()`](https://yiming-s.github.io/eegwhiten/reference/euclidean_alignment.md))
instead builds one shared transform from a grand-mean covariance:

``` r

ea <- euclidean_alignment(X_list, input = "raw", mean_method = "logeuclid")
str(ea$aligned, max.level = 1)
#> List of 2
#>  $ : num [1:200, 1:8] -1.196 -0.572 0.591 1.129 0.689 ...
#>  $ : num [1:180, 1:8] 0.566 -1.6467 1.492 -0.0236 -1.0221 ...
```

At prediction time, `self_center = TRUE` uses the mean of the entire
test batch. Use the training mean for single observations. The inverse
reads the batch mean from the prediction unless you supply `center`
explicitly.

``` r

m_tr <- whiten_model(X_list[[1]], method = "ZCA", lambda = 0.1)
Z_drift <- predict(m_tr, X_list[[2]], self_center = TRUE)
dim(Z_drift)
#> [1] 180   8
```

## Riemannian tangent space

The standard Riemannian BCI pipeline projects per-trial covariance
matrices to the tangent space at a reference mean and vectorizes them,
so ordinary linear classifiers can be used.
[`epoch_covariances()`](https://yiming-s.github.io/eegwhiten/reference/epoch_covariances.md)
builds the covariances from a trial tensor;
[`tangent_space()`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md)
maps them.

``` r

X_tensor <- array(rnorm(40 * 8 * 128), dim = c(40, 8, 128))
covs <- epoch_covariances(X_tensor, lambda = 0.05)
V <- tangent_space(covs, mean_method = "riemann")
dim(V)                       # 40 trials x p(p+1)/2 features
#> [1] 40 36

covs_rec <- untangent_space(V)   # inverse map
max(abs(covs_rec[[1]] - covs[[1]]))
#> [1] 2.844947e-15
```

### Shared subspaces and trimmed training references

After common average referencing, every time sample sums to zero across
channels. All covariances therefore share a null direction. Estimate the
leading eigenvectors of the mean training covariance once and reuse that
basis for each held-out trial, following the projection approach of
[Sabbagh et
al. (2020)](https://doi.org/10.1016/j.neuroimage.2020.116893).

``` r

avg <- sweep(X_tensor, c(1, 3), apply(X_tensor, c(1, 3), mean), "-")
avg[3, , ] <- 5 * avg[3, , ]
C <- epoch_covariances(avg)
space <- fit_cov_subspace(C[1:30])
space$rank
#> [1] 7
train_cov <- predict(space, C[1:30])
test_cov <- predict(space, C[31:40])
```

An eight-channel montage with one shared null direction retains seven
directions. Each projected covariance must be positive definite. If
trials have different null directions, the rank of their average can
exceed the rank usable by individual trials. Select a lower rank using
only training data or regularize individual epochs when short windows
cause the deficiency.

``` r

train <- tangent_space(train_cov, trim = 0.1)
info <- attr(train, "trimming")
info$dropped
#> [1]  3 14 29
info$distances[info$dropped]
#> [1] 8.2699404 0.9455116 1.0118878
test <- tangent_space(test_cov, ref = attr(train, "reference"))
dim(train)
#> [1] 30 28
dim(test)
#> [1] 10 28
restored <- lift_cov_subspace(space, untangent_space(test))
max(abs(restored[[1]] - C[[31]]))
#> [1] 3.108624e-15
```

The example increases the amplitude of trial 3 before fitting. With
`trim = 0.1`, the algorithm computes the initial mean, ranks the 30
training covariances by their distance to it, then refits the mean once
using the nearest 27. The mean and the distances use the same metric.
All trials receive 28 features. Inspect the excluded trials because a
rare class can also lie far from the mean. For background on robust
covariance averaging, see [Uehara et
al. (2017)](https://doi.org/10.1162/NECO_a_00963).

Refit the basis and reference within each training fold. Pass the fixed
reference to
[`tangent_space()`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md)
on held-out trials. Lifting reconstructs only the part of a covariance
in the retained subspace.

### Riemannian distances, means, and barycenter whitening

The geometry primitives behind alignment are available directly.
[`spd_mean()`](https://yiming-s.github.io/eegwhiten/reference/spd_mean.md)
computes the geometric (Riemannian), log-Euclidean, or arithmetic mean
of a set of covariances;
[`riemann_distance()`](https://yiming-s.github.io/eegwhiten/reference/riemann_distance.md)
gives the affine-invariant distance; and
[`barycenter_whitener()`](https://yiming-s.github.io/eegwhiten/reference/barycenter_whitener.md)
fits a whitener that maps the geometric mean of a set of covariances to
the identity.

``` r

M <- spd_mean(covs, metric = "riemann")
riemann_distance(covs[[1]], M)
#> [1] 0.7281764

bw <- barycenter_whitener(covs, metric = "riemann")
Z_bw <- predict(bw, matrix(rnorm(100 * 8), 100, 8))
dim(Z_bw)
#> [1] 100   8
```

Use `spd_mean(covs, trim = 0.1, return_info = TRUE)` to inspect the
mean, distances and indices directly. Both
[`barycenter_whitener()`](https://yiming-s.github.io/eegwhiten/reference/barycenter_whitener.md)
and
[`euclidean_alignment()`](https://yiming-s.github.io/eegwhiten/reference/euclidean_alignment.md)
accept `trim`. In `whiten_batch(mode = "ea")`, set `ea_trim`. The
default is zero throughout.

`lambda = "auto"` also works with `shrink_target = "diagonal"` (a
scale-invariant Schaefer-Strimmer intensity), and with `"auto"` inside
[`epoch_covariances()`](https://yiming-s.github.io/eegwhiten/reference/epoch_covariances.md)
for per-epoch shrinkage.

## Relative / generalized-eigenvalue whitening

[`whiten_relative()`](https://yiming-s.github.io/eegwhiten/reference/whiten_relative.md)
whitens one covariance by a reference covariance and diagonalizes the
target – the building block of CSP and xDAWN. The returned `values` are
the per-component variance ratios.

``` r

Sigma_signal <- cov(matrix(rnorm(200 * 6), 200, 6) %*% diag(c(4, 3, 2, 1, 1, 1)))
Sigma_noise  <- cov(matrix(rnorm(200 * 6), 200, 6))
gr <- whiten_relative(Sigma_signal, reference = Sigma_noise, n_comp = 3)
round(gr$values, 3)
#> [1] 16.613 12.002  3.587
```

## Online updates with forgetting

[`whiten_model_update()`](https://yiming-s.github.io/eegwhiten/reference/whiten_model_update.md)
refreshes a model from summary moments. A `decay < 1` down-weights past
data. The example fixes the shrinkage intensity because forgetting does
not re-estimate automatic shrinkage. Unweighted cumulative updates can
re-estimate OAS. Threshold-based models reselect the number of
components unless the update uses `keep_n_comp = TRUE`.

``` r

X_new <- matrix(rnorm(80 * 16), 80, 16)
stream <- whiten_model(X_train, method = "ZCA", lambda = 0.05)
m2 <- whiten_model_update(stream, X_new, decay = 0.9)
m2$n_obs
#> [1] 380
```

## Tensor data

3D EEG tensors (trials x channels x time) are handled directly.

``` r

m_t <- whiten_model_tensor(X_tensor, method = "ZCA", lambda = 0)
Z_t <- predict_tensor(m_t, X_tensor)
dim(Z_t)
#> [1]  40   8 128
X_t_rec <- unwhiten_tensor(m_t, Z_t)
dim(X_t_rec)
#> [1]  40   8 128
```

## Reporting

``` r

txt <- report_whitening(m, data = X_train, file = NULL)
cat(substr(txt, 1, 280), "...\n")
#> # Whitening Report
#> 
#> - Generated at: 2026-12-29 02:50:41 UTC
#> - Method: PCA
#> - Dimensions: 16 -> 13
#> - n_comp: 13
#> - var_threshold: 0.95
#> - explained_var: 0.9625
#> - lambda: 0.0372
#> - lambda_input: auto
#> - lambda_method: oas
#> - shrink_target: identity
#> - cov_estimator: empirical
#> - sample_wei ...
```

## References

- He, H., and Wu, D. (2019). Transfer learning for brain-computer
  interfaces: A Euclidean space data alignment approach. *IEEE TBME*.
- Barachant, A., et al. (2012). Multiclass brain-computer interface
  classification by Riemannian geometry. *IEEE TBME*.
- Haufe, S., et al. (2014). On the interpretation of weight vectors of
  linear models in multivariate neuroimaging. *NeuroImage*.
