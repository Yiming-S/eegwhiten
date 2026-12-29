test_that("EA keeps strict Cholesky and tolerant spectral decisions separate", {
  set.seed(509)
  # At numerical rank deficiency, chol and eigen can disagree. Use each
  # platform's own result rather than assuming a direction of roundoff.
  draws <- lapply(seq_len(24), function(i) crossprod(matrix(rnorm(12), 3, 4)))
  draws <- c(draws, list(diag(c(1, 1, 1, 2^-80)), diag(c(1, 1, 1, -0.1))))
  accepted <- function(model) {
    vapply(draws, function(x) {
      tryCatch({ predict(model, x); TRUE }, error = function(e) FALSE)
    }, logical(1))
  }
  strict <- euclidean_alignment(list(diag(4)), "cov", "euclid")$model
  expect_identical(accepted(strict), vapply(draws, function(x) {
    tryCatch({ chol(x); TRUE }, error = function(e) FALSE)
  }, logical(1)))
  for (eps in c(1e-20, 1e-12)) {
    fit <- euclidean_alignment(list(diag(4)), "cov", "euclid", lambda = 0.1, eps = eps)
    expect_identical(accepted(fit$model), vapply(draws, function(x) {
      ev <- eigen(x, symmetric = TRUE, only.values = TRUE)$values
      min(ev) >= -min(eps, 1e-12) * max(ev)
    }, logical(1)))
  }
})

test_that("shrinkage includes equality at the capped per-trial PSD cutoff", {
  for (eps in c(1e-6, 2^-50)) {
    model <- euclidean_alignment(list(diag(2)), "cov", "euclid",
                                 eps = eps, lambda = 1)$model
    limit <- min(eps, 1e-12)
    for (s in c(2^-300, 1, 2^300)) {
      edge <- s * diag(c(1, -limit))
      past <- s * diag(c(1, -2 * limit))
      batch <- list(good = diag(2), zero = matrix(0, 2, 2), edge = edge)
      expect_identical(predict(model, batch), batch)
      bad <- c(batch, list(past))
      expect_error(predict(model, bad), "Covariance 4 must be positive semidefinite")
      expect_error(euclidean_alignment(bad, "cov", "euclid", eps = eps, lambda = 1),
                   "Covariance 4 must be positive semidefinite")
    }
  }
})

test_that("matrix checks use the symmetrized covariance in matched channel order", {
  labs <- c("C3", "C4")
  S <- diag(2)
  dimnames(S) <- list(labs, labs)
  x <- S
  x[1, 2] <- 1e-8
  for (lambda in c(0, 0.25)) {
    model <- euclidean_alignment(list(S), "cov", "euclid", lambda = lambda,
                                 eps = 1e-20)$model
    expect_equal(predict(model, x[2:1, ]), (x + t(x)) / 2, tolerance = 1e-15)
    # The lower triangle alone looks positive. Averaging the two halves
    # makes this matrix indefinite even though its skew is admissible.
    y <- x
    y[2, 2] <- 1e-20
    expect_error(predict(model, list(S, y[2:1, ])), "positive")
    y[1, 2] <- 2e-8
    expect_error(predict(model, y[2:1, ]), "symmetric")
  }
})

test_that("one-channel batches still reject invalid and overflowing values", {
  x <- array(c(1, 0), c(2, 1, 1), dimnames = list(c("a", "b"), "Cz", "Cz"))
  for (lambda in c(0, 0.25)) {
    model <- euclidean_alignment(list(matrix(1)), "cov", "euclid", lambda = lambda)$model
    if (lambda == 0) {
      expect_error(predict(model, x), "positive-definite")
    } else {
      expect_equal(as.numeric(predict(model, x)), c(1, 0))
    }
    for (bad in c(NA_real_, NaN, Inf, -Inf, .Machine$double.xmax)) {
      y <- x
      y[2, 1, 1] <- bad
      expect_error(predict(model, y))
    }
  }
})

test_that("subspace cutoffs use each original trial's largest eigenvalue", {
  fit <- fit_cov_subspace(diag(c(4, 2, 1)), rank = 1, eps = 1 / 16)
  # The discarded block has largest eigenvalue 1.5 but largest entry 1.
  # The projection must exceed 1.5/16, even for full-rank input.
  x <- diag(c(7 / 64, 1, 1))
  x[2, 3] <- x[3, 2] <- 0.5
  batch <- list(large = 2^20 * x, small = 2^-20 * x)
  expect_equal(predict(fit, batch), lapply(batch, function(z) {
    crossprod(fit$basis, z %*% fit$basis)
  }))
  batch$small[1, 1] <- 2^-20 * 5 / 64
  expect_error(predict(fit, batch), "Projected covariance 2.*positive-definite")
})

test_that("guarded checks do not change fitted matrices or mutate inputs", {
  set.seed(83)
  S <- crossprod(matrix(rnorm(60 * 20), 60, 20)) + diag(20)
  inputs <- list(S, 2 * S, S / 4)
  saved <- serialize(inputs, NULL)
  expect_identical(eegwhiten:::.pd_prefix(inputs), length(inputs))
  for (target in c("identity", "diagonal")) {
    fit <- euclidean_alignment(inputs, "cov", "euclid", lambda = 0.1,
                               shrink_target = target)
    # A stricter tolerance takes the spectral path for these same SPD inputs.
    ref <- euclidean_alignment(inputs, "cov", "euclid", lambda = 0.1,
                               shrink_target = target, eps = 1e-16)
    expect_identical(fit$W, ref$W)
    expect_identical(fit$aligned, ref$aligned)
    expect_identical(predict(fit$model, inputs), ref$aligned)
  }
  for (method in c("ZCA", "ZCA-cor", "PCA", "PCA-cor", "SVD", "Cholesky")) {
    W <- whiten_fit(S, method, lambda = 0.1)
    regularized <- 0.9 * S + 0.1 * diag(mean(diag(S)), 20)
    expect_equal(unname(W %*% regularized %*% t(W)), diag(20), tolerance = 1e-11)
  }
  expect_identical(serialize(inputs, NULL), saved)
})

test_that("the PSD guard falls back at rank boundaries and respects the lower triangle", {
  S <- diag(20)
  S[20, 20] <- 0
  expect_identical(eegwhiten:::.pd_prefix(list(diag(20), S)), 1L)
  for (scale in c(1e-200, 1, 1e200)) {
    expect_silent(whiten_fit(scale * S, "ZCA", lambda = 0.1))
    bad <- S
    bad[20, 20] <- -1e-10
    expect_error(whiten_fit(scale * bad, "ZCA", lambda = 1), "positive semidefinite")
    expect_error(euclidean_alignment(list(diag(20), scale * bad), "cov", "euclid",
                                     lambda = 1), "Covariance 2 must be positive semidefinite")
  }
  S[19, 19] <- 0
  S[20, 19] <- 1e-9
  expect_error(whiten_fit(S, "ZCA", lambda = 1), "positive semidefinite")
  expect_silent(whiten_fit(t(S), "ZCA", lambda = 1))
})

test_that("a late spectral fallback retains trial indices and earlier results", {
  batch <- rep(list(diag(22)), 20)
  batch[[20]][22, 22] <- 0
  expect_identical(eegwhiten:::.pd_prefix(batch), 19L)
  fast <- euclidean_alignment(batch, "cov", "euclid", lambda = 0.001)
  ref <- euclidean_alignment(batch, "cov", "euclid", lambda = 0.001, eps = 1e-16)
  expect_identical(fast$W, ref$W)
  expect_identical(fast$aligned, ref$aligned)
  batch[[21]] <- -diag(22)
  expect_error(predict(fast$model, batch), "Covariance 21 must be positive semidefinite")
  expect_error(predict(fast$model, rev(batch)), "Covariance 1 must be positive semidefinite")
})
