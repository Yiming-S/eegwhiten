# Independent reference in the observed channel space.
reference_log_density <- function(valid, center, S) {
  q <- stats::mahalanobis(valid, center, S)
  -0.5 * (ncol(valid) * log(2 * pi) + log(det(S)) + mean(q))
}

test_that("Gaussian scoring uses only training estimates and equal fold weights", {
  set.seed(692)
  X <- matrix(rnorm(90), 30, 3, dimnames = list(NULL, c("C3", "C4", "Cz")))
  ids <- rep(c("S1", "S2", "S3"), c(1, 12, 17))
  X[ids == "S1", ] <- c(8, -3, 5)
  X[, 2] <- 2 * X[, 2] + 0.7 * X[, 1]
  expected <- vapply(unique(ids), function(id) {
    train <- X[ids != id, , drop = FALSE]
    valid <- X[ids == id, , drop = FALSE]
    reference_log_density(valid, colMeans(train), cov(train))
  }, numeric(1))
  for (fast in c(TRUE, FALSE)) {
    result <- auto_tune_whitening(X, scoring = "gaussian_loglik", methods = "ZCA",
                                  lambda_grid = 0, fold_id = ids, fast_tune = fast)
    expect_equal(result$ranking$mean_score, mean(expected), tolerance = 1e-11)
    expect_equal(result$ranking$sd_score, sd(expected), tolerance = 1e-11)
    expect_equal(result$score_units, "nats per observation")
    expect_equal(result$score_space, "original")
    expect_equal(result$best_model$center, colMeans(X))
    expect_match(report_whitening(result, file = NULL), "nats per observation")
  }
})

test_that("all six full transforms have the same original-space likelihood", {
  set.seed(613)
  X <- matrix(rnorm(240), 60, 4)
  X[, 1] <- X[, 1] * 3
  methods <- c("SVD", "PCA-cor", "PCA", "Cholesky", "ZCA-cor", "ZCA")
  tune <- function(x, fast) {
    auto_tune_whitening(x, scoring = "gaussian_loglik", methods = methods, seed = 31,
                        lambda_grid = list(0, 0.2, 1, "auto"), top_n = 30, fast_tune = fast)
  }
  a <- tune(X, TRUE)
  b <- tune(X, FALSE)
  expect_equal(nrow(a$ranking), 24L)
  expect_equal(a$ranking, b$ranking, tolerance = 1e-10)
  expect_equal(a$ranking$method, rep(methods, 4))
  expect_equal(a$best_params$method, methods[1])
  for (scores in split(a$ranking$mean_score, a$ranking$lambda)) {
    expect_equal(diff(range(scores)), 0, tolerance = 1e-12)
  }
  scale_factor <- 1e-6
  volts <- tune(X * scale_factor, TRUE)
  expect_equal(volts$best_params, a$best_params)
  expect_equal(volts$ranking$mean_score, a$ranking$mean_score - ncol(X) * log(scale_factor),
               tolerance = 1e-10)
  expect_equal(volts$ranking$sd_score, a$ranking$sd_score, tolerance = 1e-10)
})

test_that("Gaussian likelihood needs neither labels nor a validation covariance", {
  set.seed(102)
  X <- matrix(rnorm(36), 12, 3)
  run <- function(...) {
    auto_tune_whitening(X, methods = "PCA", scoring = "gaussian_loglik",
                        lambda_grid = 0.25, cv_folds = 12, seed = 5, ...)
  }
  a <- run()
  b <- run(y = c(rep("rest", 11), "active"))
  expect_equal(a$ranking$n_success, 12L)
  expect_equal(a$ranking, b$ranking)
  expect_equal(a$fold_id, b$fold_id)
  expect_error(run(y = 1:2), "length")
  expect_error(run(n_comp_grid = 2), "full dimensions")
  expect_error(run(var_threshold_grid = 0.85), "full dimensions")
  expect_error(run(score_fn = sum), "score_fn")
})

test_that("Gaussian scoring aligns labels and rejects reductions or unmatched channels", {
  set.seed(112)
  X <- matrix(rnorm(120), 40, 3, dimnames = list(NULL, c("C3", "C4", "Cz")))
  training <- X[1:25, ]
  valid <- X[26:40, ]
  model <- whiten_model(training, method = "PCA-cor", lambda = 0.2)
  score <- eegwhiten:::.gaussian_loglik_fit
  comp <- whiten_model(training, method = "PCA", lambda = 0.2, n_comp = 2)
  expected <- reference_log_density(valid, model$center, model$cov)
  expect_equal(score(model, valid[, 3:1]), expected)
  expect_error(score(comp, valid), "full-dimensional")
  colnames(valid)[1] <- "C5"
  expect_error(score(model, valid), "channel names")
  colnames(X)[2] <- "C3"
  expect_error(auto_tune_whitening(X, scoring = "gaussian_loglik"), "channel names")
})

test_that("singular candidates fail while regularized alternatives remain comparable", {
  set.seed(15)
  X <- matrix(rnorm(80), 40, 2)
  X <- cbind(X, X[, 1])
  tune <- function(fast) {
    auto_tune_whitening(X, methods = "PCA", scoring = "gaussian_loglik",
                        lambda_grid = c(0, 0.2, 1), fast_tune = fast, seed = 10)
  }
  a <- tune(TRUE)
  b <- tune(FALSE)
  expect_equal(a$ranking, b$ranking, tolerance = 1e-10)
  expect_equal(a$failures$lambda, rep("0", 5))
  expect_equal(a$failures$fold_id, b$failures$fold_id)
  expect_true(all(a$ranking$n_success == 5))
})

test_that("regularized Tyler tuning refits each strength, including on the fast path", {
  set.seed(514)
  X <- matrix(rnorm(360), 90, 4)
  X[, 2] <- X[, 1] + 0.35 * X[, 2]
  ids <- rep(1:3, each = 30)
  run <- function(fast, grid, ...) {
    auto_tune_whitening(X, methods = "ZCA", scoring = "gaussian_loglik",
                        cov_estimator_grid = "regularized_tyler", fold_id = ids,
                        lambda_grid = grid, fast_tune = fast, ...)
  }
  a <- run(TRUE, list("auto", 0, 0.2, 0.6))
  b <- run(FALSE, c(0.2, 0.6))
  expect_equal(a$ranking, b$ranking)
  expect_setequal(a$ranking$lambda, c("0.2", "0.6"))
  for (lambda in c(0.2, 0.6)) {
    expected <- vapply(1:3, function(i) {
      fit <- whiten_model(X[ids != i, ], method = "ZCA",
                          cov_estimator = "regularized_tyler", lambda = lambda)
      reference_log_density(X[ids == i, ], fit$center, fit$cov)
    }, numeric(1))
    expect_equal(a$ranking$mean_score[as.numeric(a$ranking$lambda) == lambda],
                 mean(expected), tolerance = 1e-10)
  }
  expect_equal(a$best_model$lambda, a$best_params$lambda)
  expect_true(a$tyler_converged)
  expect_equal(a$tyler_iterations, a$best_model$tyler_iterations)
  expect_true(is.na(a$lambda_method))
  expect_match(report_whitening(a, file = NULL), "tyler_iterations")
  expect_error(run(TRUE, list("auto", 0)), "positive numeric lambda")
  expect_error(run(TRUE, 0.1, shrink_target = "diagonal"), "identity")
})

test_that("non-converging Tyler fits cannot win tuning", {
  set.seed(12)
  X <- matrix(rnorm(180), 60, 3)
  X[, 1] <- X[, 1] * 5
  for (fast in c(TRUE, FALSE)) {
    out <- suppressWarnings(auto_tune_whitening(
      X, methods = "ZCA", seed = 1, tyler_max_iter = 1, scoring = "gaussian_loglik",
      cov_estimator_grid = c("empirical", "tyler", "regularized_tyler"),
      lambda_grid = 0.2, fast_tune = fast
    ))
    expect_equal(out$ranking$cov_estimator, "empirical")
    expect_equal(nrow(out$failures), 10L)
    expect_true(all(grepl("did not converge", out$failures$error)))
  }
})
