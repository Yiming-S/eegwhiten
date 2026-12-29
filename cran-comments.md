## eegwhiten 1.1.0

This is the first CRAN submission of eegwhiten. The package fits whitening
transforms on training data and reuses them on new EEG trials. It also
supports per-trial covariance estimation, shared subspaces for rank-deficient
data, session alignment and grouped cross-validation.

## Local checks on 2026-12-29 (UTC)

I ran both checks on the same source archive on macOS (Apple Silicon)
with R 4.4.2, HTML Tidy 5.8.0 and V8 8.0.1.

* `R CMD check` reported 0 errors, 0 warnings and 0 notes.
* `R CMD check --as-cran` reported 0 errors, 0 warnings and 2 notes.
  The first identifies the package as a new submission. The second says
  that R could not verify the current time. I checked the archive separately
  and found no future timestamps.

All 1,373 test expectations passed with no skips. Examples, vignette
rebuilding and both the HTML and PDF manuals passed the strict check.

## Continuous integration

GitHub Actions checks the package on Ubuntu (R-devel, R-release,
R-oldrel-1), macOS (R-release) and Windows (R-release). Windows skips
the Unix-only comparison of parallel and sequential batch processing.

## Notes

* `robustbase` is a Suggests dependency used only by the optional
  `cov_estimator = "mcd"` code path; it is guarded with `requireNamespace()`.
