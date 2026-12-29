test_that("distinct summaries retain all full rotations before truncating", {
  set.seed(42)
  X <- matrix(rnorm(300 * 16), 300, 16) %*% chol(toeplitz(0.65^(0:15)))
  methods <- c("Cholesky", "SVD", "ZCA", "PCA-cor", "ZCA-cor", "PCA")
  for (mode in c("unsupervised", "gaussian_loglik", "accuracy")) {
    tune <- function(fast) {
      auto_tune_whitening(X, rep(1:2, 150), methods = methods, scoring = mode,
                          seed = 11, fast_tune = fast, top_n = 3)
    }
    a <- tune(TRUE)
    b <- tune(FALSE)
    expect_equal(a$ranking, b$ranking, tolerance = 1e-9)
    expect_equal(a$distinct_ranking, b$distinct_ranking, tolerance = 1e-9)
    expect_equal(a$ranking$method, methods[1:3])
    expect_equal(a$best_model$method, methods[1])
    expect_equal(a$distinct_ranking$method, rep(methods[1], 3))
    expect_equal(length(unique(a$distinct_ranking$lambda)), 3L)
    expect_equal(a$distinct_ranking$equivalent_methods, rep(paste(methods, collapse = ", "), 3))
    expect_output(print(a), "equivalent_methods")
    report <- report_whitening(a, file = NULL)
    expect_match(report, paste(methods, collapse = ", "), fixed = TRUE)
    a$distinct_ranking <- NULL
    expect_output(print(a), "configurations")
    expect_match(report_whitening(a, file = NULL), "Tuning Summary")
  }
})

test_that("one full score per fold and covariance suffices on the fast path", {
  set.seed(1)
  X <- matrix(rnorm(600), 100, 6)
  # Count calls in a private copy, without changing package bindings.
  tune <- eegwhiten::auto_tune_whitening
  local_env <- new.env(parent = environment(tune))
  calls <- 0L
  local_env$.tune_score <- function(...) {
    calls <<- calls + 1L
    eegwhiten:::.tune_score(...)
  }
  environment(tune) <- local_env
  for (fast in c(TRUE, FALSE)) {
    calls <- 0L
    a <- tune(X, cv_folds = 3, lambda_grid = c(0.1, 1), fast_tune = fast, seed = 7,
              top_n = 100)
    expect_equal(calls, if (fast) 6L else 36L)
    expect_equal(nrow(a$ranking), 12L)
    expect_equal(nrow(a$distinct_ranking), 2L)
  }
})

test_that("explicit reductions and different covariance estimators stay separate", {
  set.seed(12)
  X <- matrix(rnorm(360), 90, 4)
  t <- auto_tune_whitening(
    X, methods = c("PCA", "SVD", "PCA-cor", "ZCA"), n_comp_grid = 2,
    var_threshold_grid = 0.8, lambda_grid = 0.2, cv_folds = 3, seed = 51,
    cov_estimator_grid = c("empirical", "regularized_tyler"), top_n = 100
  )
  expect_equal(nrow(t$ranking), 20L)
  r <- t$distinct_ranking
  reduced <- !is.na(r$n_comp) | !is.na(r$var_threshold)
  expect_equal(sum(reduced), 12L)
  expect_true(all(r$equivalent_methods[reduced] == ""))
  expect_setequal(r$cov_estimator[!reduced], c("empirical", "regularized_tyler"))
  expect_equal(r$equivalent_methods[!reduced], rep("PCA, SVD, PCA-cor, ZCA", 2))
})

test_that("custom, legacy, and stochastic estimator candidates are never grouped", {
  set.seed(43)
  X <- matrix(rnorm(360), 90, 4)
  run <- function(...) auto_tune_whitening(X, methods = c("PCA", "SVD", "ZCA"),
                                          lambda_grid = 0.2, cv_folds = 3, seed = 4, ...)
  custom <- run(score_fn = function(z) as.numeric(attr(z, "method") == "SVD"))
  expect_equal(custom$best_model$method, "SVD")
  for (a in list(custom, run(scoring = "legacy"), run(score_fn = function(z) 1))) {
    expect_equal(nrow(a$distinct_ranking), 3L)
    expect_true(all(a$distinct_ranking$equivalent_methods == ""))
  }
  if (requireNamespace("robustbase", quietly = TRUE)) {
    mcd <- run(cov_estimator_grid = "mcd")
    expect_equal(nrow(mcd$distinct_ranking), 3L)
  }
})

test_that("a failing covariance method never masks a valid correlation method", {
  set.seed(9)
  X <- matrix(rnorm(360), 90, 4)
  X[, 1] <- 1e-9 * X[, 1]
  run <- function(fast) {
    auto_tune_whitening(X, methods = c("PCA", "Cholesky", "ZCA-cor", "PCA-cor"),
                        lambda_grid = 0, cv_folds = 3, seed = 9, fast_tune = fast)
  }
  a <- run(TRUE)
  b <- run(FALSE)
  expect_equal(a$ranking, b$ranking)
  expect_equal(a$failures, b$failures)
  expect_equal(nrow(a$failures), 6L)
  expect_setequal(a$failures$method, c("PCA", "Cholesky"))
  expect_equal(a$distinct_ranking$equivalent_methods, "ZCA-cor, PCA-cor")
})

test_that("near ties use method-specific classification decisions", {
  score <- eegwhiten:::.default_supervised_score
  centers <- rbind(c(-1, 0), c(1, 0))
  near <- matrix(c(1e-13, 0), 1)
  expect_true(is.na(score(centers, 1:2, near, 2, check_ties = TRUE)))
  expect_equal(score(centers, 1:2, near, 2), 1)
  set.seed(1)
  X <- rbind(matrix(rnorm(32), 8, 4), matrix(0, 8, 4))
  X[9, ] <- colMeans(X[1:8, ])
  X[10:16, ] <- matrix(rnorm(28), 7, 4)
  run <- function(fast) {
    auto_tune_whitening(X, rep(1:2, 8), lambda_grid = 0.1, fold_id = rep(1:2, each = 8),
                        top_n = 6, fast_tune = fast)
  }
  a <- run(TRUE)
  b <- run(FALSE)
  expect_equal(a$ranking, b$ranking)
  expect_equal(a$distinct_ranking, b$distinct_ranking)
  expect_equal(nrow(a$failures), 0L)
  single <- function(fast) {
    auto_tune_whitening(X, rep(1:2, 8), methods = "PCA", lambda_grid = c(.1, .2, .3),
                        fold_id = rep(1:2, each = 8), fast_tune = fast)
  }
  expect_equal(single(TRUE)$ranking, single(FALSE)$ranking)
})

test_that("coordinate-dependent scores use the actual fitted PCA basis", {
  set.seed(29)
  X <- matrix(rnorm(120), 12, 10)
  # Training folds have a repeated zero eigenvalue before shrinkage.
  fit <- function(fast) {
    auto_tune_whitening(X, methods = "PCA", lambda_grid = c(.1, .2, .3),
                        fold_id = rep(1:3, each = 4), fast_tune = fast,
                        score_fn = function(z) var(z[, 10]))
  }
  expect_identical(fit(TRUE)$ranking, fit(FALSE)$ranking)
})

test_that("a failed full fit falls through to the next candidate beyond top_n", {
  set.seed(1)
  X <- matrix(rnorm(60), 20, 3)
  id <- factor(rep(c("early", "late"), each = 10))
  X[id == "late", 1] <- X[id == "late", 1] + 1e8
  # Within-session ranks are full. Across sessions, one variance dominates.
  run <- function(methods) auto_tune_whitening(
    X, methods = methods, lambda_grid = 0, fold_id = id, top_n = 1,
    score_fn = function(z) as.numeric(attr(z, "method") == "PCA")
  )
  a <- run(c("PCA", "PCA-cor"))
  expect_equal(a$ranking$method, "PCA-cor")
  expect_equal(a$best_model$method, "PCA-cor")
  expect_equal(a$distinct_ranking$method, "PCA-cor")
  expect_equal(a$failures$method, "PCA")
  expect_true(is.na(a$failures$fold_id))
  expect_equal(a$failures$n_success, 2L)
  expect_error(run("PCA"), "failed on the full data")
})
