# Mean of a set of SPD covariance matrices

Computes the average of several symmetric positive-definite covariance
matrices under one of three geometries: the affine-invariant Riemannian
(geometric / Karcher) mean, the log-Euclidean mean, or the arithmetic
(Euclidean) mean.

## Usage

``` r
spd_mean(
  covs,
  metric = c("riemann", "logeuclid", "euclid"),
  tol = 1e-06,
  max_iter = 50,
  eps = 1e-12,
  trim = 0,
  return_info = FALSE
)
```

## Arguments

- covs:

  A list of `[p x p]` SPD matrices, or a 3D array `[n, p, p]`.

- metric:

  One of `"riemann"`, `"logeuclid"`, or `"euclid"`.

- tol:

  Convergence tolerance for the Riemannian mean.

- max_iter:

  Maximum iterations for the Riemannian mean.

- eps:

  Relative tolerance in `(0, 1)`. The smallest eigenvalue must exceed
  `eps` times the largest for spectral transforms.

- trim:

  Fraction in `[0, 1)` excluded from reference estimation. The default
  of zero uses all matrices.

- return_info:

  If `TRUE`, return the mean and trimming diagnostics.

## Value

A `[p x p]` SPD matrix. Named inputs are matched to the first named
covariance. The Riemannian solver shortens steps when the tangent
residual stalls and warns if the requested tolerance is not reached.
With `return_info = TRUE`, the result is a list containing `mean`,
`trim`, the original integer indices `kept` and `dropped`, and
`distances` from the initial mean in input order.

## Details

First compute the mean of all training covariances. Rank them by
distance to this mean using the same metric. Exclude the farthest
`floor(trim * n)` matrices and recompute the mean once. At the cutoff,
relative ties within `1e-11` favor earlier input positions. With just
two matrices the mean is their midpoint, so they always tie. Choose the
fraction using training data only. A distant observation may be a valid
member of a minority class.

## References

Uehara, T., Sartori, M., Tanaka, T., and Fiori, S. (2017). Robust
averaging of covariances for EEG recordings classification in motor
imagery brain-computer interfaces. Neural Computation, 29, 1631-1666.
[doi:10.1162/NECO_a_00963](https://doi.org/10.1162/NECO_a_00963)

## See also

[`riemann_distance`](https://yiming-s.github.io/eegwhiten/reference/riemann_distance.md),
[`barycenter_whitener`](https://yiming-s.github.io/eegwhiten/reference/barycenter_whitener.md),
[`tangent_space`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md)

Other riemannian:
[`epoch_covariances()`](https://yiming-s.github.io/eegwhiten/reference/epoch_covariances.md),
[`fit_cov_subspace()`](https://yiming-s.github.io/eegwhiten/reference/fit_cov_subspace.md),
[`riemann_distance()`](https://yiming-s.github.io/eegwhiten/reference/riemann_distance.md),
[`tangent_space()`](https://yiming-s.github.io/eegwhiten/reference/tangent_space.md),
[`untangent_space()`](https://yiming-s.github.io/eegwhiten/reference/untangent_space.md)

## Examples

``` r
set.seed(1)
covs <- lapply(1:5, function(i) cov(matrix(rnorm(200 * 4), 200, 4)))
M <- spd_mean(covs, metric = "riemann")
dim(M)
#> [1] 4 4
training <- c(covs, list(100 * diag(4)))
robust <- spd_mean(training, trim = 0.2, return_info = TRUE)
robust$dropped
#> [1] 6
tangent_space(covs[1:2], ref = robust$mean)
#>             [,1]        [,2]         [,3]         [,4]        [,5]        [,6]
#> [1,] -0.18773087 -0.01871561 -0.006154497  0.098156319 -0.04331886  0.02386616
#> [2,]  0.08364262 -0.09991836 -0.021552672 -0.007568829  0.12253616 -0.12244556
#>             [,7]        [,8]        [,9]      [,10]
#> [1,] -0.01966543 -0.06632393  0.01562358 0.10855139
#> [2,]  0.10739348  0.07025256 -0.02624991 0.01074517
#> attr(,"reference")
#>              [,1]         [,2]         [,3]        [,4]
#> [1,]  1.039268997 -0.005169692 -0.002215960  0.08692197
#> [2,] -0.005169692  1.028186801  0.004154898  0.04239020
#> [3,] -0.002215960  0.004154898  1.115651636 -0.05273266
#> [4,]  0.086921974  0.042390197 -0.052732665  1.07063338
#> attr(,"eps")
#> [1] 1e-12
#> attr(,"p")
#> [1] 4
#> attr(,"mean_method")
#> [1] "riemann"
```
