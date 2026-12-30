# eegwhiten

<p align="center">
  <img src="man/figures/eegwhiten-cover.svg" alt="eegwhiten cover: correlated EEG channels are whitened with a reusable model and mapped to decorrelated features" width="100%">
</p>

<!-- badges: start -->
[![R-CMD-check](https://github.com/Yiming-S/eegwhiten/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/Yiming-S/eegwhiten/actions/workflows/R-CMD-check.yml)
[![Codecov test coverage](https://codecov.io/gh/Yiming-S/eegwhiten/graph/badge.svg)](https://app.codecov.io/gh/Yiming-S/eegwhiten)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25778248.svg)](https://doi.org/10.5281/zenodo.25778248)
<!-- badges: end -->

[Documentation](https://yiming-s.github.io/eegwhiten/) ·
[Get started](https://yiming-s.github.io/eegwhiten/articles/eegwhiten-intro.html) ·
[Tutorials](https://yiming-s.github.io/eegwhiten/articles/index.html) ·
[Function Reference](https://yiming-s.github.io/eegwhiten/reference/) ·
[Citation](#citation) ·
[Project Overview](https://yimings.com.cn/portfolio/2024-r-package-eegwhiten/)

**eegwhiten** is an R package for EEG whitening and covariance alignment
across recording sessions and participants. It supports PCA, ZCA, PCA-cor,
ZCA-cor, SVD and Cholesky whitening, robust covariance estimation and
Riemannian tangent-space features.

## Which transform should I use?

- **How do I whiten EEG data without fitting on the test session?**
  Fit `whiten_model()` on the training sessions and call `predict()` on the
  held-out session. Use one row per sample or trial and one column per channel
  or feature. See the [R example](#quick-start).
- **Why is my EEG covariance matrix rank deficient after average referencing?**
  Subtracting the mean across channels makes their sum zero at each time point.
  Use `fit_cov_subspace()` on the training covariances and project new trials
  into the [same subspace](#average-referencing-and-distant-trials).
- **When should I use Euclidean alignment?**
  Use `euclidean_alignment()` to estimate one shared reference from a set of
  trial covariance matrices. To [align each session separately](#cross-session-recentering-per-domain-alignment),
  use `recenter()` on each session.

## From EEG trials to cross-session classification

Have one covariance matrix per trial? Use the
[tangent-space tutorial](https://yiming-s.github.io/eegwhiten/articles/eeg-tangent-space.html)
to choose a training reference, map new trials and reconstruct their
covariances. To compare tangent-space features with common spatial patterns
(CSP) or band power on the same EEG trials, use
[BCIFeatR](https://yiming-s.github.io/BCIFeatR/).

Once you have a feature table for each session, keep the columns in the
same order. [DA4BCI for R](https://yiming-s.github.io/DA4BCI/) and
[DA4BCI for Python](https://yiming-s.github.io/DA4BCI-Python/) let you
measure the shift between sessions and compare alignment methods.

[Follow the cross-session classification tutorial in R](https://yimings.com.cn/eeg-cross-session-classification-in-r/)
to see where optional whitening fits into the analysis.

## EEG tutorials in R

Each example generates its own data and checks the result in R.

| Question | Worked example |
|:---|:---|
| Which coordinates should I use? | [PCA, ZCA and Cholesky whitening](https://yiming-s.github.io/eegwhiten/articles/whiten-eeg-in-r.html) |
| Can future trials affect a prediction? | [Preventing data leakage](https://yiming-s.github.io/eegwhiten/articles/prevent-data-leakage.html) |
| How can I use unlabeled calibration trials? | [Cross-session Euclidean alignment](https://yiming-s.github.io/eegwhiten/articles/euclidean-alignment.html) |
| Why did average referencing reduce the rank? | [A shared covariance subspace](https://yiming-s.github.io/eegwhiten/articles/rank-deficient-eeg.html) |
| How do I get one feature vector per trial? | [Riemannian tangent-space mapping](https://yiming-s.github.io/eegwhiten/articles/eeg-tangent-space.html) |
| How do outliers affect covariance? | [Tyler estimation and shrinkage](https://yiming-s.github.io/eegwhiten/articles/robust-covariance.html) |
| Why did a component reverse polarity? | [Aligning PCA signs across sessions](https://yiming-s.github.io/eegwhiten/articles/pca-signs.html) |
| How do I adapt to a changing signal? | [Online whitening with forgetting](https://yiming-s.github.io/eegwhiten/articles/online-whitening.html) |

[Compare eegwhiten, whitening, CovTools and pyRiemann](https://yiming-s.github.io/eegwhiten/articles/compare-eeg-tools.html)
by the data each function accepts, the result it returns and the quantities
you need for the next recording.

## Installation

### Version 1.1.0

Install the [tagged release](https://github.com/Yiming-S/eegwhiten/releases/tag/v1.1.0)
to reproduce the tutorials.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("Yiming-S/eegwhiten", ref = "v1.1.0", upgrade = "never")
```

The [R-universe registry](https://github.com/Yiming-S/yiming-s.r-universe.dev/blob/main/packages.json)
tracks the same release. To install from R-universe and resolve dependencies
from CRAN, run the following in R.

```r
install.packages("eegwhiten", repos = c(
  "https://yiming-s.r-universe.dev",
  "https://cloud.r-project.org"
))
```

To install from a source archive, run the following command in the
directory containing the archive. R's package installer needs `withr`
2.5.0 or newer.

```sh
R CMD INSTALL eegwhiten_1.1.0.tar.gz
```

### Development version

For development, install from GitHub with `devtools` or load a local
checkout with `pkgload`. Run the second command from the repository root.

```r
devtools::install_github("Yiming-S/eegwhiten")
# For a local checkout
pkgload::load_all(".")
```

### Optional BLAS configuration

eegwhiten uses the BLAS and LAPACK libraries linked to R. No extra library
is required. Check the active libraries in a fresh R session.

```r
sessionInfo()[c("BLAS", "LAPACK")]
```

For a comparison, use separate R installations with the same R and
eegwhiten versions. On macOS an R build linked to Apple Accelerate is one
option. On Linux you can use a build linked to OpenBLAS. To request one
thread for a single OpenBLAS run from a POSIX shell, use

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript --vanilla analysis.R
```

These variables control threading. The R installation determines the
library. Compare elapsed times on your own channel counts and check
numerical agreement before changing your usual setup. See the
“Optional BLAS configuration” section of the package tutorial
for a reproducible timing example.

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

`check_whitening(Z)$rank` measures the numerical rank of the sample
covariance of the transformed rows. When it is below the output dimension,
`logdet` is `-Inf` and `check_condition(Z)` returns `Inf` for multichannel data.
This can happen on a short test batch even with a full-rank training model.

When both inputs have channel names, prediction and updates match the
training order. Missing, unexpected, blank and duplicate labels are rejected.
If either input has no labels, keep the original column order. For tensors,
put the channel names on the second axis. When omitting rows, pass weights
for the original rows and use `result$kept_rows` to subset labels.
For raw Euclidean alignment, give the trials unique IDs. If both lists
are named, `inverse_ea()` pairs each aligned trial with its own saved mean
even after reordering. Otherwise supply means in the same order as the trials.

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

### 3) Check the fitted transform and compare calibration sessions

```r
d <- diagnose_whitening(m, X_test)
d$reference$cov_dev_frob       # Numerical error on the fitted covariance
d$observed$cov_dev_frob        # Residual error on held-out observations
d$observed$relative_drift      # Change from the empirical training covariance
d$observed$reconstruction_rmse # Error in the original units after reduction

# A separate calibration block, kept apart from the test set
calibration <- matrix(rnorm(100 * 16), 100, 16)
colnames(calibration) <- colnames(X_train)
next_fit <- whiten_model(calibration, method = "PCA", n_comp = 8, lambda = 0.05)
comparison <- diagnose_components(m, next_fit)
comparison$matches
comparison$principal_angles_deg
```

The component table identifies sign changes, changes of order and close
eigenvalues. A stable subspace can still contain rotated components. The
diagnostic leaves both fits unchanged. Keep the original transform when
a classifier expects fixed coordinates.

### 4) Incremental update without full refit

```r
X_new <- matrix(rnorm(80 * 16), 80, 16)
updated <- whiten_model_update(m, X_new)
```

Keep `m` to undo its own predictions. The updated model uses the merged
centered scatter and a new transform. Saved fits carry an integer model
format in `attr(m, "eegwhiten_schema")`. Older unmarked fits remain usable.
An unsupported format fails before prediction, inversion or updating.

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
tuned$distinct_ranking
```

To hold out entire sessions, supply one fold label per row. Each distinct
label is held out once. The example uses five consecutive recordings of 60 rows.

```r
session <- rep(1:5, each = 60)
by_session <- auto_tune_whitening(X_train, methods = "ZCA", fold_id = session)
by_session$failures
```

Only candidates that succeed on every fold enter the ranking. Supervised
tuning uses nearest-centroid accuracy. For `p` input channels and `k` retained
components, the default unsupervised score is
`-sqrt((||cov(Z) - I_k||_F^2 + p - k) / p)`. Each discarded direction counts
as a zero-variance output. This prevents a one-component fit from avoiding
all off-diagonal error at no cost. Higher scores are better.

Use `dimension_policy = "retained"` for the previous score
`-||cov(Z) - I_k||_F / sqrt(k)`. The separate `scoring = "legacy"` criterion
uses mean variance and off-diagonal error. To require at least 90% of the
fitted spectrum on **each training fold**, set `min_explained_var = 0.9`.
`ranking$mean_explained_var` reports the average across folds.

`ranking` keeps method-level results. `distinct_ranking` groups full-rank
rotations with the same estimator, shrinkage setting and matching fold
scores. The default fast path reuses eligible projections. Use
`fast_tune = FALSE` to refit every candidate. Each table has its own
`top_n` limit.

For `regularized_tyler`, the fast path reuses each covariance across
methods and dimensions only within one training fold and one exact
shrinkage value, with `sign_reference = NULL`. Each candidate retains its
own transform, validation and score. Close variance thresholds remain
distinct even when their printed values look identical.

A supplied `seed` controls the fold split, stochastic estimators and custom
scores. Tuning restores the caller's random number state even if a fit
fails. With `seed = NULL`, random draws advance the current stream.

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

# Estimate a separate shrinkage intensity for each raw matrix
out_auto <- whiten_batch(X_list, mode = "ea", ea_input = "raw", lambda = "auto")
vapply(out_auto, function(o) o$lambda, numeric(1))
```

The EA and recentering modes keep zero shrinkage when you omit `lambda`.
Explicit shrinkage changes the reference estimate. The transform still
acts on the original data. For precomputed covariances supply a numeric
intensity. Set `ea_input` explicitly for ambiguous square matrices.

With `mode = "shared_model"`, the first matrix supplies the training
model. With `mode = "ea"`, every matrix contributes to the initial
reference. To hold out sessions, fit EA on training data only and reuse
that model for prediction. If an individual fit or prediction fails,
sequential and parallel processing both stop with the first failing input
index in list order, for example `X_list[[3]]`.

### Euclidean Alignment (EA) model API

```r
ea <- euclidean_alignment(X_list, input = "raw", mean_method = "logeuclid")
Z1 <- predict(ea$model, X_list[[1]])
X1_back <- inverse_ea(ea$model, Z1, center = ea$centers[[1]])
```

For precomputed covariances, pass a list or a three-dimensional array
indexed by trial, channel and channel. Array inputs return aligned arrays.
The fitted covariances remain a list. Each trial is checked separately.
Keep existing lists in list form to avoid conversion.

```r
C <- array(0, c(2, 2, 2))
C[1, , ] <- diag(c(2, 3))
C[2, , ] <- diag(c(4, 1))
ea <- euclidean_alignment(C, input = "cov", mean_method = "euclid")
Z <- predict(ea$model, C)
stopifnot(isTRUE(all.equal(inverse_ea(ea$model, Z), C)))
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

For repeated use, fit the map once on the training set. It saves the
reference, both square-root factors, channel labels and feature order.
Keep columns in the original order when selecting rows.

```r
map <- fit_tangent_space(covs[1:30])
held_out <- predict(map, covs[31:40])
one <- inverse_tangent(map, held_out[1, , drop = FALSE])
stopifnot(max(abs(one[[1]] - covs[[31]])) < 1e-9)
```

For pyRiemann's centered sample covariance and tangent vector order, use
`convention = "pyriemann"` in both calls. This divides by the number of
time points and reads the upper triangle row by row. The R defaults use
`n - 1` and column order. Use the same channel basis and reference in both
languages. If subsetting strips matrix attributes, pass the original
`ref` and `convention` explicitly to `untangent_space()`.

```r
C <- epoch_covariances(X_tensor, convention = "pyriemann")
train <- tangent_space(C[1:30], mean_method = "euclid", convention = "pyriemann")
test <- tangent_space(C[31:40], ref = attr(train, "reference"), convention = "pyriemann")
restored <- untangent_space(test)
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

# Save and inspect a temporary tuning report
path <- tempfile(fileext = ".md")
report_whitening(tuned, data = X_train, file = path)
head(readLines(path))
unlink(path)
```

## Optional modeling interfaces

The installed examples provide a `recipes` step and an `mlr3pipelines`
operator. For the recipe, install `recipes` (>= 1.1.0) and its dependency
`rlang`. For the operator, install `mlr3pipelines` (>= 0.12.0) with
`mlr3`, `paradox` and `R6`. Source the relevant script in each session.
Both learn the transform on training rows, replace the selected
predictors and preserve outcomes and other columns. Both examples use
the same simulated trials.

```r
set.seed(117)
trials <- data.frame(y = factor(rep(0:1, 50)), C3 = rnorm(100),
                     Cz = rnorm(100), C4 = rnorm(100))
train_data <- trials[1:80, ]
test_data <- trials[81:100, ]
```

```r
source(system.file("examples", "recipes_whiten.R", package = "eegwhiten"))
rec <- recipes::recipe(y ~ ., data = train_data)
rec <- step_eegwhiten(rec, C3, Cz, C4, method = "PCA", n_comp = 2)
fitted <- recipes::prep(rec, training = train_data)
scores <- recipes::bake(fitted, new_data = test_data)
```

```r
source(system.file("examples", "mlr3_whiten.R", package = "eegwhiten"))
train_task <- mlr3::TaskClassif$new("train", backend = train_data, target = "y")
test_task <- mlr3::TaskClassif$new("test", backend = test_data, target = "y")
op <- PipeOpEEGWhiten$new(columns = c("C3", "Cz", "C4"))
whitened_train <- op$train(list(train_task))[[1]]
whitened_test <- op$predict(list(test_task))[[1]]
```

## Testing

Run testthat tests:

```r
testthat::test_local()
```

Generate the test report from the repository root in a terminal.

```sh
Rscript tools/generate-test-report.R --output tests/test-report.md
```

From a checkout with the current package installed, run these independent
checks with the relevant optional dependencies:

```sh
Rscript inst/bench/tuning_regression.R out/tuning-metrics.csv
Rscript inst/bench/verify_recipes.R
Rscript inst/bench/verify_mlr3.R
python3 inst/bench/eegbci.py /path/to/eegmmidb/1.0.0
```

The last command uses NumPy, MNE, pyRiemann and a local copy of the
[PhysioNet EEG Motor Movement/Imagery Dataset](https://physionet.org/content/eegmmidb/1.0.0/).
For subjects S001 to S005 it fits a shared subspace and arithmetic reference
on runs 4 and 8 and holds out run 12. It compares covariances, tangent
features and nearest-centroid predictions in the same basis. Agreement
measures interoperability. The script reports balanced accuracy separately.

## Notes

- `lambda = "auto"` currently supports `cov_estimator = "empirical"`.
- `whiten_model_update()` currently supports models using empirical covariance moments.
- `mcd` estimator requires package `robustbase`.
- With `eig_method = "auto"`, fits consider `RSpectra` for 48 or more
  channels when a specified count retains at most half of them. Small
  and near-full problems use R's built-in solver. Use `eig_method = "base"`
  to choose it explicitly.
- For train/test workflows, avoid fitting whitening independently on train and test matrices.

## Citation

If you used eegwhiten 1.1.0, cite the archived version.

> Shen, Y. (2026). *eegwhiten* (Version v1.1.0) [Computer software]. Zenodo.
> [https://doi.org/10.5281/zenodo.25778249](https://doi.org/10.5281/zenodo.25778249)

Run `citation("eegwhiten")` in R for the citation and BibTeX entry.
The [all-versions DOI](https://doi.org/10.5281/zenodo.25778248) links to the latest release.

## License

MIT

---

**Maintainer:** [Yiming Shen](https://yimings.com.cn/) · ORCID [0009-0004-6282-3755](https://orcid.org/0009-0004-6282-3755)
