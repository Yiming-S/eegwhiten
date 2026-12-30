test_that("serialized fits retain their format and accept unmarked legacy objects", {
  set.seed(724)
  X <- matrix(rnorm(96), 32, 3)
  S <- cov(X)
  tuned <- auto_tune_whitening(X, methods = "PCA", lambda_grid = 0.05, cv_folds = 2)
  m <- tuned$best_model
  cases <- list(list(m, X), list(tuned, X),
                list(euclidean_alignment(list(X), input = "raw")$model, X),
                list(barycenter_whitener(S), X), list(recenter(X), X),
                list(whiten_relative(S, diag(3)), X),
                list(fit_cov_subspace(S, rank = 2), S),
                list(fit_tangent_space(S), S))
  for (pair in cases) {
    model <- unserialize(serialize(pair[[1L]], NULL))
    expect_identical(attr(model, "eegwhiten_schema"), 1L)
    result <- predict(model, pair[[2L]])
    attr(model, "eegwhiten_schema") <- NULL
    expect_equal(predict(model, pair[[2L]]), result)
    attr(model, "eegwhiten_schema") <- 999L
    expect_error(predict(model, pair[[2L]]), "Unsupported eegwhiten model format")
  }
  Z <- predict(m, X)
  attr(m, "eegwhiten_schema") <- 999L
  expect_error(unwhiten(m, Z), "model format")
  expect_error(unwhiten_fast(m, Z), "model format")
  expect_error(whiten_model_update(m, X), "model format")
  expect_error(diagnose_whitening(m), "model format")
  expect_error(report_whitening(m, data = X), "model format")
  expect_error(whitening_patterns(m), "model format")
  expect_error(summary(m), "model format")
})
