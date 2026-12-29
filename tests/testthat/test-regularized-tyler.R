test_that("regularized Tyler matches the trace-normalized fixed point and scale", {
  set.seed(110)
  X <- matrix(rt(90, df = 4), 15, 6)
  X[, 3] <- 2 * X[, 2] + X[, 3]
  p <- ncol(X)
  rho <- 0.28
  fit <- whiten_model(X, method = "ZCA", lambda = rho,
                      cov_estimator = "regularized_tyler", tyler_tol = 1e-11)

  # Independent implementation of Chen et al. (2011), equations 8-9:
  # use unnormalized observations, explicit outer products and solve().
  Y <- scale(X, scale = FALSE)
  S <- diag(p)
  for (i in seq_len(300)) {
    A <- solve(S)
    scatter <- Reduce("+", lapply(seq_len(nrow(Y)), function(j) {
      y <- Y[j, ]
      tcrossprod(y) / drop(crossprod(y, A %*% y))
    }))
    next_S <- (1 - rho) * p / nrow(Y) * scatter + rho * diag(p)
    next_S <- next_S / mean(diag(next_S))
    delta <- max(abs(next_S - S))
    S <- next_S
    if (delta < 1e-13) break
  }
  expect_lt(delta, 1e-13)
  q <- mahalanobis(Y, rep(0, p), S)
  target <- S * median(q) / qchisq(0.5, p)
  expect_true(fit$tyler_converged)
  expect_equal(unname(fit$cov), target, tolerance = 1e-9)
  expect_identical(fit$lambda, rho)
  expect_true(is.na(fit$lambda_method))
  expect_identical(summary(fit)$tyler_iterations, fit$tyler_iterations)
  expect_output(print(fit), "within each Tyler iteration")
  expect_output(print(summary(fit)), "tyler_converged: TRUE")
})

test_that("regularized Tyler handles short windows, duplicated channels and unit changes", {
  set.seed(111)
  X <- matrix(rnorm(128), 8, 16)
  X[, 2] <- X[, 1]
  colnames(X) <- paste0("E", seq_len(ncol(X)))
  fit <- function(x) {
    whiten_model(x, method = "ZCA", lambda = 0.35, cov_estimator = "regularized_tyler")
  }
  m <- fit(X)
  expect_true(m$tyler_converged)
  expect_gt(min(eigen(m$cov, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_equal(unname(m$W %*% m$cov %*% t(m$W)), diag(ncol(X)), tolerance = 1e-10)
  expect_equal(unwhiten(m, predict(m, X)), X, tolerance = 1e-10)
  volts <- fit(X * 1e-6)
  expect_equal(volts$cov * 1e12, m$cov, tolerance = 1e-9)
  expect_equal(predict(volts, X * 1e-6), predict(m, X), tolerance = 1e-9)
  expect_identical(colnames(m$cov), colnames(X))
  expect_error(whiten_model_update(m, X), "empirical")
})

test_that("regularized Tyler respects weights and ignores zero-norm directions", {
  set.seed(112)
  X <- matrix(rnorm(180), 30, 6)
  w <- rep(c(2, 0, 1, 3, 2), 6)
  fit <- function(X, w = NULL) {
    whiten_model(X, method = "ZCA", lambda = 0.4, cov_estimator = "regularized_tyler",
                 sample_weight = w)
  }
  X[w == 0, ] <- 1e8
  model <- fit(X, w)
  replicated <- fit(X[rep(seq_len(nrow(X)), w), ])
  expect_equal(model$cov, replicated$cov, tolerance = 1e-9)
  expect_equal(model$center, replicated$center)
  expect_equal(model$cov, fit(X, 5 * w)$cov, tolerance = 1e-9)
  expect_error(fit(X, c(1, rep(0, 29))), "positive weights")
  expect_error(fit(matrix(1, 5, 4)), "total variance")
  expect_error(fit(matrix(0.1, 10, 4)), "total variance")

  Y <- rbind(diag(3), -diag(3))
  expect_warning(z <- fit(rbind(Y, rep(0, 3))), "zero-norm")
  expect_equal(z$cov, fit(Y)$cov, tolerance = 1e-10)
})

test_that("regularized Tyler handles full shrinkage and records nonconvergence", {
  set.seed(113)
  X <- matrix(rnorm(48), 6, 8)
  m <- whiten_model(X, lambda = 1, cov_estimator = "regularized_tyler")
  scale2 <- median(rowSums(scale(X, scale = FALSE)^2)) / qchisq(0.5, ncol(X))
  expect_equal(unname(m$cov), scale2 * diag(ncol(X)), tolerance = 1e-12)
  expect_identical(m$tyler_iterations, 1L)
  expect_true(m$tyler_converged)
  expect_warning(
    u <- whiten_model(X, lambda = 0.3, cov_estimator = "regularized_tyler",
                      tyler_max_iter = 1L),
    "did not converge"
  )
  expect_false(u$tyler_converged)
  expect_false(summary(u)$tyler_converged)
  expect_identical(u$tyler_iterations, 1L)
  expect_true(all(is.finite(u$W)))
})

test_that("one-shot, batch and tensor wrappers use the same regularized covariance", {
  set.seed(114)
  X <- matrix(rnorm(96), 12, 8)
  estimator <- "regularized_tyler"
  one <- whiten_matrix(X, cov_estimator = estimator, lambda = 0.3)
  batch <- whiten_batch(list(X, 2 * X), mode = "shared_model",
                        cov_estimator = estimator, lambda = 0.3)
  tensor <- whiten_model_tensor(array(X, c(12, 8, 1)), cov_estimator = estimator,
                                lambda = 0.3)
  expect_identical(one$model$cov_estimator, estimator)
  expect_equal(batch[[1]]$model$cov, one$model$cov)
  expect_equal(batch[[2]]$Z, predict(one$model, 2 * X))
  expect_equal(tensor$cov, one$model$cov)
  expect_error(whiten_batch(list(X), mode = "ea", cov_estimator = estimator,
                            lambda = 0.3), "shared_model")
  # The original estimator still applies any numeric shrinkage after fitting.
  ordinary <- whiten_model(X, cov_estimator = "tyler", lambda = 0)
  shrunk <- whiten_model(X, cov_estimator = "tyler", lambda = 0.3)
  target <- diag(mean(diag(ordinary$cov)), ncol(X))
  expect_equal(shrunk$cov, 0.7 * ordinary$cov + 0.3 * target)
})

test_that("regularized Tyler rejects unsupported options", {
  X <- rbind(diag(3), -diag(3))
  fit <- function(...) whiten_model(X, cov_estimator = "regularized_tyler", ...)
  expect_error(fit(), "numeric lambda")
  expect_error(fit(lambda = 0), "numeric lambda")
  expect_error(fit(lambda = 1.1), "lambda")
  expect_error(fit(lambda = 0.2, shrink_target = "diagonal"), "identity")
  expect_error(fit(lambda = 0.2, center = FALSE), "center")
  expect_error(fit(lambda = 0.2, tyler_tol = -1), "tyler_tol")
  expect_error(fit(lambda = 0.2, tyler_eps = 0), "tyler_eps")
  expect_error(fit(lambda = 0.2, tyler_max_iter = 1.5), "tyler_max_iter")
})
