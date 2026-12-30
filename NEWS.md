# eegwhiten (development version)

* `diagnose_whitening()` separates fitted, training and observed covariance
  diagnostics. `diagnose_components()` compares PCA axes and subspaces.
* `fit_tangent_space()` saves a training reference and feature convention
  for repeated prediction and reconstruction with `inverse_tangent()`.
* Predictions with an unnamed basis or reference use each trial's own order.
  Raw EA reconstruction matches named trial means by ID.
* Automatic reduction uses the dense solver for small matrices including
  two-channel inputs. Correlation whitening checks symmetry after scaling.
  PCA-cor checks discarded directions for negative eigenvalues. Sign
  references must be finite and match known channel names.
* Empirical covariance and online updates use centered scatter to avoid
  cancellation. Relative whitening resolves small variance ratios with an
  SVD when the generalized spectrum is poorly conditioned.
* Tuning preserves distinct variance thresholds and reuses regularized
  Tyler estimates for matching training folds and shrinkage values.
* Fitted objects record their format independently of the package version.
  Prediction, inversion and updates continue to accept unmarked models.

# eegwhiten 1.1.0

* Covariance batches use less overhead for strict Cholesky checks. With
  shrinkage, a conservative Cholesky test on a temporary copy can avoid
  full eigenvalue checks. Borderline inputs retain the spectral check.
  The tutorial describes optional BLAS settings and timing comparisons.
* `euclidean_alignment()`, `predict()` for EA models and `inverse_ea()`
  accept covariance arrays indexed by trial, row and column. EA checks
  covariance batches once and reuses the same transform across trials.
* `whiten_batch()` identifies the first failing matrix by its input index
  in both sequential and parallel runs. It checks that `n_cores` is a
  positive integer and preserves names on successful batches.
* `auto_tune_whitening(seed = ...)` restores the caller's random number
  state on both success and error. This uses `withr`, now a runtime
  dependency. Base and full automatic eigendecompositions avoid loading
  the optional `RSpectra` package.
* Both optional modeling interfaces now check their prerequisites when
  sourced. Their regression tests cover training and held-out data.
* `ZCA()` returns the symmetric covariance square root as `Phi` and its
  row-standardized correlations as `Psi`. Whitening diagnostics report
  numerical rank and a log determinant of `-Inf` for singular outputs.
* Alignment recognizes named covariances with reordered axes. EA and
  recentering apply explicit shrinkage to reference estimation and report
  the intensity for each input. Omitting `lambda` preserves zero shrinkage
  in these modes.
* `untangent_space()` matches a supplied reference to the stored channel
  order. The optional `convention = "pyriemann"` selects the empirical
  covariance divisor and tangent coordinate order used by pyRiemann.
* Unsupervised tuning now counts discarded dimensions as zero-variance
  outputs. Use `dimension_policy = "retained"` for the previous behavior.
  `min_explained_var` filters candidates on each training fold.
* Tuning reuses eligible full-dimensional scores and groups equivalent
  methods in `distinct_ranking`. The method-level `ranking` remains
  available. Custom scores and close classification ties use individual
  fits. If a full-data refit fails, tuning records the failure and tries
  the next ranked candidate.
* The installed examples include optional `recipes` and `mlr3pipelines`
  interfaces. The repository includes a paired R and Python check on
  held-out PhysioNet EEG recordings.
* `report_whitening()` returns Markdown text by default. To save a report,
  pass a path such as `file = "whitening-report.md"`. This replaces an
  existing file at that path.
* The bundled example now simulates the specified channel covariance and
  calls `unwhiten()` with the model first. The `PCA()` help page documents
  the shape and meaning of each optional output.
* `fit_cov_subspace()` learns a common basis for rank-deficient training
  covariances. Use `predict()` to project new trials and
  `lift_cov_subspace()` to return to channel coordinates.
* `spd_mean()`, `tangent_space()`, `barycenter_whitener()` and
  `euclidean_alignment()` accept `trim`. A positive fraction excludes
  distant trials from reference estimation while retaining every output.
  `whiten_batch(mode = "ea")` exposes the same option as `ea_trim`.
* `cov_estimator = "regularized_tyler"` applies identity shrinkage at each
  iteration. Model fitting and `epoch_covariances()` accept a fixed positive
  intensity. Fitted Tyler models report convergence and iteration counts.
* `auto_tune_whitening(scoring = "gaussian_loglik")` compares full-dimensional
  estimates by their held-out Gaussian log density in the original feature
  space. Tuning excludes unconverged Tyler fits and records failed folds.

* Automatic covariance shrinkage and Tyler estimation now respect changes
  in signal units. Zero-weight rows no longer affect Tyler estimation.
* Covariance geometry uses relative spectral tolerances. The Riemannian
  mean reduces its step when needed and warns if it fails to converge.
* Prediction, alignment and updates match named channels. Self-centered
  predictions carry the batch mean for inversion and require at least two
  observations. Row omission returns `kept_rows` for label alignment.
* PCA, PCA-cor and SVD accept explicit dimension reduction on rank-deficient
  covariances. Numerical rank limits the retained directions.
* Threshold-based updates reselect the dimension unless `keep_n_comp = TRUE`.
  Cumulative unweighted OAS fits refresh the shrinkage intensity. The
  `lambda_update` field records the policy for each update.
* Tuning accepts `fold_id` for group holdout, checks class counts, excludes
  incomplete configurations from the ranking and records fold errors in `failures`.
  Ties use the same rule for ranking and refitting.
* The default unsupervised score now measures the full covariance deviation
  divided by the square root of the output dimension. Set `scoring = "legacy"`
  for the previous criterion. Nearest-centroid scoring avoids the quadratic
  pairwise distance matrix. Analytic tuning reuses fold projections.
* The package citation reads the installed version from its metadata.

# eegwhiten 1.0.0

First stable release. The public API is now considered stable: the six whitening
transforms, the `whiten_model()` fit/`predict()` workflow (including dimension
reduction, shrinkage, and robust covariance estimators), the covariance-alignment
tools (Euclidean alignment, recentering, barycenter whitening), the Riemannian
tangent-space helpers, and the diagnostics/reporting functions. No breaking
changes from 0.5.2; this release marks the transition out of the experimental
lifecycle.

# eegwhiten 0.5.2

* Added a gallery of demonstration figures to the README and pkgdown site
  (whitening before/after, the six transforms, tangent-space alignment, and
  covariance-estimator comparisons), plus live illustrations in the vignette.
  All figures are reproducible with `tools/make-figures.R`.

# eegwhiten 0.5.1

## Bug fixes

* `whiten_batch(mode = "ea", center = TRUE)` now reports the per-matrix
  centering vector actually subtracted (the column means) instead of a zero
  vector, so reconstructing from `(Z, W, center)` recovers the original data.
  `euclidean_alignment()` now returns these vectors in a `centers` list.
* A model fitted with `lambda = "auto"` and `shrink_target = "diagonal"` now
  reports `lambda_method = "ss"` (Schaefer-Strimmer, the estimator actually
  used) instead of the ignored `"oas"`/`"lw"` input, in the object and in
  `print()` / `summary()`.

# eegwhiten 0.5.0

## New features

* `riemann_distance()` and `spd_mean()` expose the affine-invariant Riemannian
  (and log-Euclidean / Euclidean) distance and mean of SPD covariance matrices.
* `barycenter_whitener()` fits a whitener that maps the geometric mean of a set
  of covariances to the identity (align to the Riemannian barycenter).
* `lambda = "auto"` now works with `shrink_target = "diagonal"`, using the
  scale-invariant Schaefer-Strimmer shrinkage intensity (verified against
  `corpcor::estimate.lambda`).
* `epoch_covariances()` accepts `lambda = "auto"` for a per-epoch Ledoit-Wolf
  shrinkage intensity.

# eegwhiten 0.4.1

* `predict()` now works directly on an `auto_tune_whitening()` result, applying
  the selected best model.
* The scale-invariant positive-definiteness fix now also covers `whiten_fit()`
  and the standalone `ZCA_cor()` / `PCA_cor()` functions (correlation-based
  methods check the correlation matrix), and the relative tolerance is a single
  named constant.
* The introductory vignette now covers the alignment, Riemannian tangent-space,
  relative-whitening, shrinkage-target, and online-update features.
* Refreshed the package description; removed dead internal helpers.

# eegwhiten 0.4.0

## Correctness

* `cov_estimator = "tyler"` now restores the covariance scale (Tyler's iteration
  estimates only the trace-normalized shape), so whitening with it produces
  approximately unit-variance data instead of decorrelated-but-mis-scaled data.
* The positive-definiteness check is now scale-invariant (relative to the
  largest eigenvalue), so well-conditioned data at any magnitude -- e.g. EEG in
  volts -- is no longer falsely rejected. Correlation-based methods test
  positive-definiteness on the correlation matrix.

## API consistency

* Functions taking a model and data now use a consistent model-first argument
  order: `unwhiten(model, Z)`, `unwhiten_fast(model, Z)`,
  `unwhiten_tensor(model, Z_tensor)`, and `inverse_ea(model, Z)`. The old
  data-first order still works with a deprecation warning.
* `epoch_covariances()` shrinkage argument is renamed `lambda` (matching the
  rest of the package); `shrinkage` is deprecated.
* `predict.whiten_model()` argument `recenter` is renamed `self_center` to avoid
  clashing with the `recenter()` function; `recenter` is deprecated.
* `recenter()`, `whiten_relative()`, the tuning result (`whiten_tune`), and
  `ea_model` now have `print()` methods (and `predict()` where applicable),
  instead of returning bare lists.

## Packaging

* Added pkgdown configuration, a coverage workflow, R-devel/oldrel CI, a
  `CITATION`, README badges, `cran-comments.md`, `CONTRIBUTING.md`, and
  `CODE_OF_CONDUCT.md`.

# eegwhiten 0.3.0

## New features

* **Riemannian tangent space mapping.** `tangent_space()` and
  `untangent_space()` project SPD covariance matrices to/from the tangent space
  at a reference mean (Riemann / log-Euclidean / Euclidean), with an isometric
  vectorization. `epoch_covariances()` builds per-trial covariances from an EEG
  tensor as input.
* **Per-domain recentering.** `recenter()` aligns a matrix by its own
  covariance (true Euclidean Alignment semantics), and `whiten_batch()` gains
  `mode = "recenter"`. `predict.whiten_model()` gains `recenter = TRUE` to
  center new data on its own mean for cross-session / cross-subject transfer.
* **Relative (generalized-eigenvalue) whitening.** `whiten_relative()` whitens
  one covariance by a reference covariance and diagonalizes the target — the
  CSP / xDAWN building block — returning filters, variance ratios, and patterns.
* **Online updates with forgetting.** `whiten_model_update()` gains a `decay`
  argument for exponential down-weighting of past data to track non-stationary
  drift.
* **Diagonal shrinkage target.** `whiten_model()` (and wrappers) gain
  `shrink_target = "diagonal"` to shrink correlations toward zero while
  preserving per-channel variances.
* **Non-finite handling.** `whiten_model()` (and wrappers) gain
  `na_action = "omit"` to drop trials containing non-finite values.
* **Spatial filters and patterns.** `whitening_patterns()` returns the
  whitening filters and the corresponding forward patterns (Haufe et al., 2014).
* **Richer diagnostics.** `check_whitening()` now also reports `cov_dev_frob`,
  `logdet`, and a bounded `whiteness` score.

## Performance

* **Single eigendecomposition per fit.** Covariance-based methods
  (`PCA`, `SVD`, `ZCA`) no longer eigendecompose the covariance twice; the
  decomposition is computed once and reused.
* **Analytic shrinkage path in tuning.** `auto_tune_whitening(fast_tune = TRUE)`
  eigendecomposes each fold's covariance once and reuses it across the entire
  `lambda` / `n_comp` / `var_threshold` grid (identity target, covariance-based
  methods), which is substantially faster and numerically equivalent to a full
  refit per candidate.

## Bug fixes

* `auto_tune_whitening()` no longer errors when `var_threshold_grid` is
  supplied.
