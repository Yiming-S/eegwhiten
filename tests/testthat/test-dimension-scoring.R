test_that("unsupervised comparisons count every discarded direction", {
  set.seed(1)
  X <- matrix(rnorm(120 * 6), 120, 6)
  folds <- rep(1:3, each = 40)
  # Independent calculation using a zero-padded output in the original dimension.
  score <- function(i, k, pad) {
    model <- whiten_model(X[folds != i, ], method = "PCA", n_comp = k, lambda = .2)
    Z <- predict(model, X[folds == i, ])
    if (pad && k < 6) Z <- cbind(Z, matrix(0, nrow(Z), 6 - k))
    -norm(cov(Z) - diag(ncol(Z)), "F") / sqrt(ncol(Z))
  }
  for (fast in c(FALSE, TRUE)) {
    for (policy in c("full", "retained")) {
      res <- auto_tune_whitening(X, methods = "PCA", n_comp_grid = c(1, 3),
                                 fold_id = folds, lambda_grid = .2,
                                 dimension_policy = policy, fast_tune = fast)
      for (k in c(1, 3, 6)) {
        row <- if (k == 6) is.na(res$ranking$n_comp) else res$ranking$n_comp %in% k
        value <- mean(vapply(1:3, score, numeric(1), k, policy == "full"))
        expect_equal(res$ranking$mean_score[row], value, tolerance = 1e-10)
      }
    }
  }
})

test_that("white noise is not rewarded for discarding nearly every component", {
  set.seed(1)
  X <- matrix(rnorm(240 * 16), 240, 16)
  fit <- auto_tune_whitening(X, methods = "PCA", n_comp_grid = c(1, 2, 4, 8), seed = 1001)
  expect_equal(fit$best_model$dim_out, 16)
  expect_identical(fit$dimension_policy, "full")
  expect_error(auto_tune_whitening(X, dimension_policy = "unknown"), "arg")
})

test_that("a training-fold variance floor also works with custom scores", {
  set.seed(91)
  X <- matrix(rnorm(240), 40, 6)
  tune <- function(floor, fast) auto_tune_whitening(
    X, methods = "PCA", n_comp_grid = 1, var_threshold_grid = .92,
    cv_folds = 4, seed = 26, lambda_grid = .1, min_explained_var = floor,
    score_fn = function(Z) -ncol(Z), fast_tune = fast
  )
  for (fast in c(TRUE, FALSE)) {
    expect_identical(tune(0, fast)$best_model$dim_out, 1L)
    fit <- tune(.9, fast)
    expect_true(all(fit$ranking$mean_explained_var >= .9))
    expect_equal(nrow(fit$failures), 4L)
    expect_true(all(grepl("min_explained_var", fit$failures$error)))
    expect_true(all(fit$ranking$mean_score <= -2))
  }
  expect_error(tune(-.1, TRUE), "min_explained_var")
  expect_error(tune(1.01, TRUE), "min_explained_var")
})

test_that("reports show rank and the log determinant on singular data", {
  X <- cbind(1:8, 2:9)
  model <- whiten_model(X, lambda = .2)
  report <- report_whitening(model, data = X)
  expect_match(report, "rank: 1/2")
  expect_match(report, "logdet: -Inf")
  expect_output(print(summary(model, data = X)), "1/2, logdet=-Inf")
})
