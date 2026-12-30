test_that("nearby thresholds retain distinct component cuts", {
  A <- diag(sqrt(c(9, 0.8, 0.2)))
  X <- rbind(A, -A, A, -A)
  thresholds <- 0.9 + c(-1e-10, 1e-10)
  for (fast in c(TRUE, FALSE)) {
    out <- auto_tune_whitening(
      X, methods = "PCA", lambda_grid = 0, fold_id = rep(1:2, each = 6),
      var_threshold_grid = rep(thresholds, 2L),
      score_fn = function(Z) -abs(ncol(Z) - 2), fast_tune = fast
    )
    expect_identical(nrow(out$ranking), 3L)
    expect_identical(out$best_params$var_threshold, thresholds[2L])
    expect_equal(out$best_model$dim_out, 2L)
    expect_equal(out$ranking$mean_score, c(0, -1, -1))
  }
})

test_that("regularized Tyler estimates scale with folds and strengths, not methods", {
  # Instrument private copies. The installed namespace is never modified.
  tune <- eegwhiten::auto_tune_whitening
  fit <- eegwhiten::whiten_model
  env <- new.env(parent = environment(tune))
  environment(tune) <- environment(fit) <- env
  env$whiten_model <- fit
  calls <- numeric()
  env$.estimate_covariance <- function(X, ..., lambda) {
    calls <<- c(calls, lambda)
    eegwhiten:::.estimate_covariance(X, ..., lambda = lambda)
  }
  set.seed(51)
  X <- matrix(rnorm(450), 90, 5)
  grid <- c(0.1, 0.2, 0.5)
  run <- function(fast) {
    tune(X, scoring = "gaussian_loglik", fold_id = rep(1:5, each = 18),
         lambda_grid = grid, cov_estimator_grid = "regularized_tyler",
         top_n = 20L, fast_tune = fast)
  }
  a <- run(TRUE)
  expect_equal(length(calls), 5L * 3L + 1L)
  expect_equal(calls, c(rep(grid, 5L), a$best_params$lambda))
  calls <- numeric()
  b <- run(FALSE)
  expect_equal(length(calls), 5L * 3L * 6L + 1L)
  expect_equal(a, b, tolerance = 1e-12)
})

test_that("Tyler reuse preserves weighted projections, labels and fold failures", {
  set.seed(184)
  X <- matrix(rnorm(300), 60, 5, dimnames = list(NULL, letters[1:5]))
  w <- runif(60)
  w[1:2] <- 0
  score <- function(train, y_train, valid, y_valid) {
    if (attr(valid, "method") == "PCA" && ncol(valid) == 2L) stop("PCA cut")
    as.numeric(colnames(train)[1L] == "SV1") + mean(valid) + mean(train)
  }
  tune <- function(fast) auto_tune_whitening(
    X, y = rep(1:2, 30), methods = c("SVD", "ZCA", "PCA", "PCA-cor"),
    n_comp_grid = 2L, var_threshold_grid = 0.8, sample_weight = w,
    fold_id = rep(1:3, each = 20), lambda_grid = c(0.15, 0.25),
    cov_estimator_grid = "regularized_tyler", score_fn = score, top_n = 30L,
    fast_tune = fast, eig_method = "base"
  )
  cached <- tune(TRUE)
  expect_equal(nrow(cached$failures), 6L)
  expect_equal(cached, tune(FALSE), tolerance = 1e-12)
})

test_that("failed Tyler estimates are reported separately for every candidate", {
  set.seed(8)
  X <- matrix(rnorm(180), 60, 3)
  tune <- function(fast) suppressWarnings(auto_tune_whitening(
    X, methods = c("PCA", "ZCA"), lambda_grid = 0.15,
    cov_estimator_grid = c("empirical", "regularized_tyler"),
    fold_id = rep(1:3, each = 20), tyler_max_iter = 1L, fast_tune = fast
  ))
  cached <- tune(TRUE)
  expect_equal(cached$failures, tune(FALSE)$failures)
  expect_equal(nrow(cached$failures), 6L)
  expect_true(all(grepl("did not converge", cached$failures$error)))
})

test_that("a tuning result and its selected model each enforce format compatibility", {
  set.seed(44)
  X <- matrix(rnorm(120), 40, 3)
  out <- auto_tune_whitening(X, methods = "PCA", lambda_grid = 0.1, cv_folds = 2L)
  expect_identical(attr(out, "eegwhiten_schema"), attr(out$best_model, "eegwhiten_schema"))
  attr(out, "eegwhiten_schema") <- 99L
  expect_error(predict(out, X), "Unsupported")
  expect_error(report_whitening(out), "Unsupported")
  attr(out, "eegwhiten_schema") <- NULL
  expect_equal(predict(out, X), predict(out$best_model, X))
  attr(out$best_model, "eegwhiten_schema") <- 99L
  expect_error(predict(out, X), "Unsupported")
  expect_error(report_whitening(out), "Unsupported")
  expect_error(whiten_model_update(out$best_model, X), "Unsupported")
})
