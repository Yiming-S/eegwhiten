# eegwhiten

<p align="center">
  <img src="man/figures/eegwhiten-cover.svg" alt="eegwhiten cover: correlated EEG channels are whitened with a reusable model and mapped to decorrelated features" width="100%">
</p>

<!-- badges: start -->
[![R-CMD-check](https://github.com/Yiming-S/eegwhiten/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/Yiming-S/eegwhiten/actions/workflows/R-CMD-check.yml)
[![Codecov test coverage](https://codecov.io/gh/Yiming-S/eegwhiten/graph/badge.svg)](https://app.codecov.io/gh/Yiming-S/eegwhiten)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

[Documentation](https://yiming-s.github.io/eegwhiten/) ·
[Tutorial](https://yiming-s.github.io/eegwhiten/articles/eegwhiten-intro.html) ·
[Function reference](https://yiming-s.github.io/eegwhiten/reference/)

Whitening transforms for EEG and multichannel signals using a model-based API:
fit a whitening model once on training data, then apply the same transform to
validation/test data. Rows are trials, epochs, or samples; columns are channels
or features.

Core capabilities:

- Reusable whitening models with inverse transforms and diagnostics.
- Six transforms: `PCA`, `PCA-cor`, `ZCA`, `ZCA-cor`, `SVD`, and `Cholesky`.
- Shrinkage, robust covariance estimators, dimensionality reduction, tuning, and
  reporting.
- Cross-session tools: Euclidean alignment, per-domain recentering, Riemannian
  tangent-space mapping, and relative/generalized-eigenvalue whitening.

## Installation

```r
# install.packages("devtools")
devtools::install_github("Yiming-S/eegwhiten")
```

For local development:

```r
# install.packages("pkgload")
pkgload::load_all(".")
```

## Quick Start

```r
library(eegwhiten)
set.seed(42)

X_train <- matrix(rnorm(300 * 16), 300, 16)
X_test  <- matrix(rnorm(120 * 16), 120, 16)
colnames(X_train) <- paste0("Ch", 1:16)
colnames(X_test)  <- colnames(X_train)

# Fit whitening model on training data
m <- whiten_model(
  X_train,
  method = "PCA",
  var_threshold = 0.95,
  lambda = "auto",
  lambda_method = "oas"
)

# Apply to new data
Z_test <- predict(m, X_test)

# Diagnostics
diag <- check_whitening(Z_test)
diag$diag_mean

# Inverse transform (approximate if reduced)
X_test_rec <- unwhiten(m, Z_test)
```

## What whitening does

A fitted transform `W` maps the fitted covariance `S` to the identity on the
retained components. You can check this directly with
`m$W %*% m$cov %*% t(m$W)`. With empirical covariance and no shrinkage,
the training sample covariance of centered, whitened data is also the identity.
On held-out data, or with shrinkage, use `check_whitening()` to measure the
remaining covariance error. Evaluate any effect on classification with
held-out subjects or sessions.

If the covariance is rank deficient, use positive shrinkage for a full
transform or select the positive subspace with PCA, PCA-cor or SVD.
For example, `whiten_model(X_train, method = "PCA", lambda = 0, var_threshold = 1)`
retains the full numerical rank. A requested `n_comp` above that rank fails.
Correlation methods require positive channel variances.

When both inputs have channel names, prediction and updates match the
training order. Missing, unexpected, blank and duplicate labels are rejected.
If either input has no labels, keep the original column order. For tensors,
put the channel names on the second axis. When omitting rows, pass weights
for the original rows and use `result$kept_rows` to subset labels.

## Features

- Multiple whitening methods: `PCA`, `PCA-cor`, `ZCA`, `ZCA-cor`, `SVD`, `Cholesky`
- Shrinkage regularization with manual `lambda` or `lambda = "auto"` (`oas`/`lw`)
- Shrinkage targets: scaled identity or `diagonal` (preserves channel variances)
- Dimensionality reduction via `n_comp` or `var_threshold`
- Weighted fitting with `sample_weight`; non-finite handling via `na_action`
- Covariance estimators: `empirical`, `tyler`, `regularized_tyler`, `mcd` (requires `robustbase`)
- Incremental updates with optional exponential forgetting: `whiten_model_update(..., decay)`
- Batch modes: independent, shared model, EA alignment, and per-domain `recenter`
- Cross-session helpers: `recenter()`, and `predict(..., self_center = TRUE)`
- Riemannian pipeline: shared covariance subspaces, trimmed reference means and tangent-space features
- Relative / generalized-eigenvalue whitening (CSP/xDAWN-style): `whiten_relative()`
- Spatial filters and forward patterns: `whitening_patterns()`
- Automatic hyperparameter tuning with an analytic fast path: `auto_tune_whitening()`
- Markdown reports for fitted models and tuning results: `report_whitening()`

## At a glance

The first figure shows covariance on a held-out sample. The second compares
the filters. PCA and SVD use the same spectral decomposition for symmetric
positive covariance matrices and differ in their component labels.

![Whitening before and after](man/figures/01-before-after.png)

![Six whitening transforms](man/figures/02-methods-W.png)

For cross-session / cross-subject data, per-domain recentering pulls the
sessions together in the Riemannian tangent space:

![Tangent-space embedding](man/figures/06-tangent-embedding.png)

Shrinkage and robust covariance estimators keep whitening stable when the
sample is small or contaminated:

![Covariance estimators](man/figures/08-estimators.png)

All figures are reproducible with `Rscript tools/make-figures.R`.

## Core APIs

### 1) One-shot whitening

```r
res <- whiten_matrix(X_train, method = "ZCA", lambda = 0.1)
Z <- res$Z
```

### 2) Fit/transform workflow

```r
m <- whiten_model(X_train, method = "PCA", n_comp = 8, lambda = 0.05)
Z_train <- predict(m, X_train)
Z_test <- predict(m, X_test)
```

### 3) Incremental update without full refit

```r
X_new <- matrix(rnorm(80 * 16), 80, 16)
m <- whiten_model_update(m, X_new)
```

## Advanced Usage

### Weighted fitting + robust covariance

```r
w <- rexp(nrow(X_train), rate = 1) + 0.1

m_w <- whiten_model(
  X_train,
  method = "ZCA",
  lambda = 0.1,
  sample_weight = w,
  cov_estimator = "empirical"
)

m_tyler <- whiten_model(
  X_train,
  method = "ZCA",
  lambda = 0,
  cov_estimator = "tyler"
)

# Requires robustbase
# m_mcd <- whiten_model(X_train, method = "ZCA", cov_estimator = "mcd", lambda = 0)
```

For short windows, `regularized_tyler` shrinks the shape estimate toward the
identity at each iteration. Use centered observations, the identity target
and a fixed `0 < lambda <= 1`. The same estimator is available per trial in
`epoch_covariances()`.

```r
short <- whiten_model(X_train[1:10, ], method = "ZCA",
                      cov_estimator = "regularized_tyler", lambda = 0.3)
c(converged = short$tyler_converged, iterations = short$tyler_iterations)
```

### Automatic tuning

```r
tuned <- auto_tune_whitening(
  X_train,
  methods = c("PCA", "ZCA", "PCA-cor"),
  n_comp_grid = c(6, 8, 10),
  lambda_grid = list("auto", 0.05, 0.1),
  cv_folds = 5,
  scoring = "unsupervised",
  seed = 123
)

best_model <- tuned$best_model
head(tuned$ranking)
```

To hold out entire sessions, supply one fold label per row. Each distinct
label is held out once. The example uses five consecutive recordings of 60 rows.

```r
session <- rep(1:5, each = 60)
by_session <- auto_tune_whitening(X_train, methods = "ZCA", fold_id = session)
by_session$failures
```

Only candidates that succeed on every fold enter the ranking. Supervised
tuning uses nearest-centroid accuracy. The default unsupervised score is
`-||cov(Z) - I||_F / sqrt(ncol(Z))`. Use `scoring = "legacy"` to reproduce
the previous mean-variance and off-diagonal criterion. When comparing output
dimensions, inspect `ranking$mean_explained_var` alongside the score. It gives
the mean fraction of the fitted spectrum retained across training folds.

To compare covariance estimators on unseen sessions, score the Gaussian
log density of each held-out row in the original units. Higher scores are
better. Each session has equal weight. Keep all channels and leave both
dimension grids unset. One whitening method suffices because rotation does
not change the fitted density.

```r
density_fit <- auto_tune_whitening(
  X_train, methods = "ZCA", scoring = "gaussian_loglik", fold_id = session,
  cov_estimator_grid = c("empirical", "regularized_tyler"),
  lambda_grid = c(0.1, 0.3, 0.6)
)
density_fit$ranking
Z_test <- predict(density_fit, X_test)
```

### Batch whitening

```r
X_list <- list(
  matrix(rnorm(200 * 16), 200, 16),
  matrix(rnorm(180 * 16), 180, 16),
  matrix(rnorm(220 * 16), 220, 16)
)

# Independent per matrix
out_ind <- whiten_batch(X_list, mode = "independent", method = "PCA", n_comp = 8)

# Shared model from first matrix
out_shared <- whiten_batch(X_list, mode = "shared_model", method = "PCA", n_comp = 8)

# EA alignment mode
out_ea <- whiten_batch(X_list, mode = "ea", ea_mean = "logeuclid")
```

### Euclidean Alignment (EA) model API

```r
ea <- euclidean_alignment(X_list, input = "raw", mean_method = "logeuclid")
Z1 <- predict(ea$model, X_list[[1]])
X1_back <- inverse_ea(ea$model, Z1, center = ea$centers[[1]])
```

### Cross-session recentering (per-domain alignment)

`recenter()` maps each session's covariance to the identity using a separate
transform for that session. This follows the alignment principle described
by [He and Wu (2020)](https://doi.org/10.1109/TBME.2019.2913914).
`euclidean_alignment()` uses a single transform for the whole input list.

```r
X_list <- list(
  matrix(rnorm(200 * 16), 200, 16),
  matrix(rnorm(180 * 16), 180, 16)
)

# Each domain whitened to identity, independently
out <- whiten_batch(X_list, mode = "recenter")

# Single matrix
rc <- recenter(X_list[[1]])

# Center the entire test batch on its own mean (requires at least two rows)
m <- whiten_model(X_list[[1]], method = "ZCA", lambda = 0.1)
Z_test <- predict(m, X_list[[2]], self_center = TRUE)
X_back <- unwhiten(m, Z_test)  # uses the batch mean stored on Z_test
```

### Riemannian tangent space

Project per-trial SPD covariances to the tangent space at a reference mean and
vectorize them for a downstream linear classifier — the standard Riemannian BCI
pipeline.

```r
X_tensor <- array(rnorm(40 * 8 * 128), dim = c(40, 8, 128))
covs <- epoch_covariances(X_tensor, lambda = 0.05)
V <- tangent_space(covs, mean_method = "riemann")  # [40 x p(p+1)/2]
covs_rec <- untangent_space(V)                     # inverse map
```

### Average referencing and distant trials

Subtracting the across-channel mean leaves a shared null direction. Fit an
orthonormal basis on the training covariances before computing a reference.
In this example, eight channels give seven directions and 28 features.

```r
avg <- sweep(X_tensor, c(1, 3), apply(X_tensor, c(1, 3), mean), "-")
C <- epoch_covariances(avg)
space <- fit_cov_subspace(C[1:30])
train <- tangent_space(predict(space, C[1:30]), trim = 0.1)
attr(train, "trimming")$dropped
test <- tangent_space(predict(space, C[31:40]), ref = attr(train, "reference"))
restored <- lift_cov_subspace(space, untangent_space(test))
```

Here `trim = 0.1` excludes the three most distant training trials from
the second estimate of the reference. All 30 training rows and all 10
test rows remain available. Fit the basis and reference again inside each
training fold when cross-validating a downstream classifier.

### Relative / generalized-eigenvalue whitening

Whiten one covariance by another (e.g. signal vs. noise), the basis of CSP and
xDAWN.

```r
X <- matrix(rnorm(200 * 8), 200, 8)
Sigma_signal <- cov(X)
Sigma_noise  <- cov(matrix(rnorm(200 * 8), 200, 8))

res <- whiten_relative(Sigma_signal, reference = Sigma_noise, n_comp = 6)
Z <- X %*% t(res$W)   # res$values are the per-component variance ratios
```

### Online updates with forgetting

A model fitted with `var_threshold` reselects its dimension after each
update. Set `keep_n_comp = TRUE` on an update to keep the current dimension.
The update warns if the retained variance then falls below the threshold.
Unweighted cumulative updates recompute automatic OAS shrinkage. With
forgetting, weights, Ledoit-Wolf or diagonal shrinkage, the model retains
the last automatic intensity and warns on the first such update.
Inspect `m$lambda_update` for the policy applied.

```r
X_stream_1 <- matrix(rnorm(200 * 16), 200, 16)
X_stream_2 <- matrix(rnorm(200 * 16), 200, 16)

m <- whiten_model(X_stream_1, method = "ZCA", lambda = 0.05)
# decay < 1 down-weights past data to track non-stationary drift
m <- whiten_model_update(m, X_stream_2, decay = 0.9)
```

## Tensor Data (trial × channel × time)

```r
X_tensor <- array(rnorm(20 * 8 * 100), dim = c(20, 8, 100))

m_t <- whiten_model_tensor(X_tensor, method = "ZCA", lambda = 0)
Z_tensor <- predict_tensor(m_t, X_tensor)
X_tensor_rec <- unwhiten_tensor(m_t, Z_tensor)
```

## Reporting

By default, `report_whitening()` returns Markdown text in memory. Supply
`file` to save a report. An explicit path replaces any existing file there.

```r
# Preview a model report
txt <- report_whitening(m, data = X_train)
cat(txt)

# Tuning report (includes ranking table)
report_whitening(tuned, data = X_train, file = "whitening-tuned-report.md")
```

## Testing

Run testthat tests:

```r
testthat::test_local()
```

Generate test report markdown:

```r
Rscript tools/generate-test-report.R --output tests/test-report.md
```

## Notes

- `lambda = "auto"` currently supports `cov_estimator = "empirical"`.
- `whiten_model_update()` currently supports models using empirical covariance moments.
- `mcd` estimator requires package `robustbase`.
- For train/test workflows, avoid fitting whitening independently on train and test matrices.

## License

MIT

---

**Maintainer:** [Yiming Shen](https://yimings.com.cn) · ORCID [0009-0004-6282-3755](https://orcid.org/0009-0004-6282-3755) · Project page: [yimings.com.cn/portfolio/2024-r-package-eegwhiten/](https://yimings.com.cn/portfolio/2024-r-package-eegwhiten/)
