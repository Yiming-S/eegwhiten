## eegwhiten 1.1.0

This is the first CRAN submission of eegwhiten. The package fits whitening
transforms on training data and reuses them on new EEG trials. It also
supports per-trial covariance estimation, shared subspaces for rank-deficient
data, session alignment and grouped cross-validation.

## Local checks on 2026-12-29 (UTC)

I built eegwhiten_1.1.0.tar.gz with R 4.6.2 on macOS (Apple Silicon).
Both checks used that same source archive.

* R 4.6.2 ran `R CMD check` with 0 errors, 0 warnings and 0 notes.
* R-devel (2026-12-28 r91183) ran `R CMD check --as-cran` with
  0 errors, 0 warnings and 1 note. The only note was "New submission".

All 1,467 expectations in 244 test blocks passed on both versions of R
with no skips. The strict check included CRAN incoming checks, examples,
vignette rebuilding and the HTML and PDF manuals. File timestamps passed.

## Continuous integration

GitHub Actions checks the package on Ubuntu (R-devel, R-release,
R-oldrel-1), macOS (R-release) and Windows (R-release and R-devel).
Windows skips three tests of Unix-only parallel batch processing.

## Notes

* The optional MCD estimator and partial eigensolver use `robustbase`
  and `RSpectra`, respectively. Both check availability before use.
* The installed examples for `recipes` and `mlr3pipelines` use optional
  dependencies listed in Suggests. The corresponding tests run when
  the required frameworks are available.
