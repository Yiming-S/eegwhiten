# Incrementally Update a Whitening Model

Updates a fitted `whiten_model` using only summary moments from new
observations, avoiding a full refit from all historical data. Currently
supports models fitted with `cov_estimator = "empirical"`.

## Usage

``` r
whiten_model_update(
  model,
  X_new,
  sample_weight = NULL,
  decay = 1,
  keep_n_comp = FALSE
)
```

## Arguments

- model:

  A `whiten_model` object.

- X_new:

  Numeric matrix of new samples with `ncol(X_new) = model$dim_in`. Named
  channels are matched to the training order when the model stores
  channel names.

- sample_weight:

  Optional non-negative sample weights for `X_new`.

- decay:

  Forgetting factor in `(0, 1]` applied to the stored moments before
  adding the new batch. `decay = 1` (default) gives the standard
  cumulative update that weights all observations equally; `decay < 1`
  exponentially down-weights past data, which lets the model track
  non-stationary drift in streaming / online settings.

- keep_n_comp:

  If `TRUE`, retain the current output dimension for this update and
  warn if it falls short of `var_threshold`. By default, a
  threshold-based model reselects the number of components. A model
  fitted with an explicit `n_comp` always keeps that count.

## Value

Updated `whiten_model` object. The `lambda_update` field records whether
the intensity was supplied numerically (`"fixed"`), estimated again
(`"recomputed"`), or carried over from a previous automatic fit
(`"frozen"`).

## Details

Unweighted cumulative updates recompute automatic OAS shrinkage.
Ledoit-Wolf and Schaefer-Strimmer require information beyond the stored
second moments. For these estimators, or after using weights or
forgetting, an automatic fit retains its last shrinkage intensity. The
first such update issues a warning. Refit on the original data to
estimate a new automatic intensity.

## See also

[`whiten_model`](https://yiming-s.github.io/eegwhiten/reference/whiten_model.md)

## Examples

``` r
set.seed(1)
X1 <- matrix(rnorm(200 * 8), 200, 8)
m <- whiten_model(X1, method = "ZCA", lambda = 0.1)
X2 <- matrix(rnorm(100 * 8), 100, 8)
m_updated <- whiten_model_update(m, X2)
m_updated$n_obs
#> [1] 300

# Online tracking with exponential forgetting
m_drift <- whiten_model_update(m, X2, decay = 0.9)
```
