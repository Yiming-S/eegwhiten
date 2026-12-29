# Fit and apply a shared covariance subspace

Estimate a single orthonormal basis from training covariances and reuse
it for every trial. This removes shared null directions, such as the one
introduced by common average referencing, before applying SPD methods.

## Usage

``` r
fit_cov_subspace(covs, rank = NULL, eps = 1e-12)

# S3 method for class 'cov_subspace'
predict(object, newdata, ...)

lift_cov_subspace(model, covs)

# S3 method for class 'cov_subspace'
print(x, ...)
```

## Arguments

- covs:

  For fitting, a positive semidefinite covariance matrix, a list of such
  matrices, or an array of shape `[n, p, p]`. For lifting, supply
  positive-definite covariances in the reduced coordinates.

- rank:

  Number of leading eigenvectors to retain. The default uses the
  numerical rank of the arithmetic mean of the training covariances.

- eps:

  Relative tolerance strictly between zero and one. Each matrix's cutoff
  is `eps` times its largest eigenvalue. Negative eigenvalues within
  this tolerance are treated as numerical noise.

- object, model, x:

  A fitted `cov_subspace` object.

- newdata:

  Covariances to project, in the same formats as for fitting. Named rows
  and columns are matched to the training channels. Unnamed matrices
  must already be in the correct order.

- ...:

  Unused.

## Value

`fit_cov_subspace()` returns a `cov_subspace` object with the `basis`
(channels by components), retained `rank`, `channel_names`, training
mean `eigenvalues` and rank cutoff `threshold`, relative tolerance
`eps`, and the `min_eigenvalues` of all projected training matrices.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns a list of
positive-definite matrices, even for one input. `lift_cov_subspace()`
returns a list of positive semidefinite matrices in channel coordinates.
[`print()`](https://rdrr.io/r/base/print.html) returns the fitted object
invisibly.

## Details

Let `U` contain the leading eigenvectors of the training mean. Each
trial is projected to `t(U) %*% C %*% U`. The minimum eigenvalue of each
projection must exceed the cutoff for its original covariance. The rank
of the mean alone cannot guarantee this when trials have different null
directions. Fitting and prediction both stop at a failed projection.
Select the rank within the training fold and keep the basis fixed at
prediction time.

Lifting computes `U %*% D %*% t(U)` for a reduced covariance `D`. It
recovers the original covariance only when all its signal directions lie
in the fitted subspace.

## References

Sabbagh, D., Ablin, P., Varoquaux, G., Gramfort, A., and Engemann, D. A.
(2020). Predictive regression modeling with MEG/EEG: from source power
to signals and cognitive states. NeuroImage, 222, 116893, Section 2.5.
[doi:10.1016/j.neuroimage.2020.116893](https://doi.org/10.1016/j.neuroimage.2020.116893)

## See also

[`epoch_covariances`](https://yiming-s.github.io/eegwhiten/reference/epoch_covariances.md),
[`tangent_space`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md)

Other riemannian:
[`epoch_covariances()`](https://yiming-s.github.io/eegwhiten/reference/epoch_covariances.md),
[`riemann_distance()`](https://yiming-s.github.io/eegwhiten/reference/riemann_distance.md),
[`spd_mean()`](https://yiming-s.github.io/eegwhiten/reference/spd_mean.md),
[`tangent_space()`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md),
[`untangent_space()`](https://yiming-s.github.io/eegwhiten/reference/untangent_space.md)

## Examples

``` r
set.seed(1)
X <- array(rnorm(12 * 4 * 64), c(12, 4, 64))
X <- sweep(X, c(1, 3), apply(X, c(1, 3), mean), "-")
covs <- epoch_covariances(X)
fit <- fit_cov_subspace(covs[1:8])
train <- tangent_space(predict(fit, covs[1:8]))
test <- tangent_space(predict(fit, covs[9:12]), ref = attr(train, "reference"))
restored <- lift_cov_subspace(fit, untangent_space(test))
max(abs(restored[[1]] - covs[[9]]))
#> [1] 1.776357e-15
```
