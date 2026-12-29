test_that("the packaged workflow simulates the specified covariance and reuses the training fit", {
  path <- system.file("examples", "whitening_workflow_example.R",
                      package = "eegwhiten", mustWork = TRUE)
  example <- new.env(parent = baseenv())
  expect_silent(withr::with_preserve_seed(sys.source(path, envir = example)))

  # Check the exact matrix products rather than a noisy sample covariance.
  R <- chol(example$Sigma)
  expect_equal(unname(example$X_train), example$Z_train %*% R)
  expect_equal(unname(example$X_test), example$Z_test %*% R)
  expect_equal(example$wmod$center, colMeans(example$X_train))
  expect_equal(example$Xw_test, stats::predict(example$wmod, example$X_test))
  expect_equal(unname(example$diag_res$cov_matrix), diag(example$n_chan), tolerance = 1e-10)
  expect_equal(example$X_train_recon, example$X_train, tolerance = 1e-10)
})
