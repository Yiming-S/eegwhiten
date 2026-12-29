test_that("explicit names follow the training order without treating V1 as metadata", {
  X <- cbind(C3 = rep(c(-1, 1, -1, 1), 25), C4 = rep(c(2, 2, -2, -2), 25))
  m <- whiten_model(X, method = "ZCA", lambda = 0)
  swapped <- X[, 2:1]
  Z <- predict(m, swapped)
  expect_equal(Z, predict(m, X))
  expect_equal(unname(diag(cov(Z))), c(1, 1))
  expect_equal(unwhiten(m, Z[, 2:1]), X, tolerance = 1e-12)
  expect_equal(predict(m, unname(X)), Z)
  positional <- whiten_model(unname(X), method = "ZCA", lambda = 0)
  expect_equal(predict(positional, X), Z)
  expect_null(positional$channel_names)
  old <- m
  old$channel_names <- positional$channel_names <- NULL
  expect_equal(predict(old, swapped), Z)
  expect_equal(predict(positional, X), Z)
  for (nm in list(c("C3", "P4"), c("C3", "C3"), c("C3", ""), c("C3", NA))) {
    colnames(swapped) <- nm
    expect_error(predict(m, swapped), "channel names")
  }
  expect_error(whiten_model(swapped), "channel names")
  expect_error(whiten_batch(list(X, swapped), mode = "shared_model"), "channel names")
})

test_that("self-centering preserves the batch mean for both inverse APIs", {
  set.seed(12)
  X <- matrix(rnorm(400), 100, 4, dimnames = list(NULL, LETTERS[1:4]))
  Y <- sweep(X, 2, c(10, 15, 0, -20), "+")
  m <- whiten_model(X, method = "ZCA", lambda = .05)
  Z <- predict(m, Y[, 4:1], self_center = TRUE)
  expect_equal(attr(Z, "whiten_center"), colMeans(Y))
  for (inv in list(unwhiten, unwhiten_fast)) {
    expect_equal(inv(m, Z), Y, tolerance = 1e-12)
    expect_equal(inv(m, Z[, 4:1], center = colMeans(Y)), Y, tolerance = 1e-12)
    expect_error(inv(m, Z, center = 0), "center")
  }
  expect_error(predict(m, Y[1, , drop = FALSE], self_center = TRUE), "at least 2")
  expect_error(check_whitening(Z[1, , drop = FALSE]), "at least 2")
  raw <- whiten_model(X, center = FALSE)
  expect_equal(predict(raw, Y, self_center = TRUE), predict(raw, Y))
})

test_that("tensor prediction preserves trial, feature and time labels", {
  set.seed(315)
  X <- array(rnorm(120), c(4, 3, 10),
             dimnames = list(trial = letters[1:4], channel = c("C3", "C4", "Cz"),
                             time = paste0("t", 1:10)))
  m <- whiten_model_tensor(X, method = "ZCA", lambda = 0)
  Z <- predict_tensor(m, X[, 3:1, ])
  expect_equal(Z, predict_tensor(m, X))
  expect_identical(dimnames(Z)[[2]], rownames(m$W))
  expect_equal(unwhiten_tensor(m, Z[, 3:1, ]), X, tolerance = 1e-12)
  dimnames(X)[[2]][1] <- "O1"
  expect_error(predict_tensor(m, X), "channel names")
})

test_that("omission keeps original row indices and rejects weights sized after filtering", {
  set.seed(42)
  X <- matrix(rnorm(60), 20, 3, dimnames = list(NULL, c("C3", "C4", "Cz")))
  X[c(2, 13), 1] <- NA
  keep <- setdiff(1:20, c(2, 13))
  w <- seq_len(20)
  for (fn in list(whiten_model, whiten_matrix)) {
    expect_error(fn(X, sample_weight = w[keep], lambda = .1, na_action = "omit"), "nrow")
  }
  expect_warning(out <- whiten_matrix(X, sample_weight = w, lambda = .1, na_action = "omit"),
                 "Dropped 2")
  expect_equal(out$kept_rows, keep)
  expect_equal(out$model$kept_rows, keep)
  ref <- whiten_matrix(X[keep, ], sample_weight = w[keep], lambda = .1)
  expect_equal(out$Z, ref$Z)
  batch <- suppressWarnings(whiten_batch(list(a = X, b = X[20:1, 3:1]), mode = "shared_model",
                                         lambda = .1, na_action = "omit", sample_weight = w))
  expect_equal(batch$a$kept_rows, keep)
  expect_equal(batch$b$kept_rows, sort(21L - keep))
  expect_equal(batch$b$Z, out$Z[18:1, ], ignore_attr = TRUE)
  expect_equal(batch$a$model$kept_rows, keep)
})

test_that("rank-deficient EEG retains only supported directions", {
  set.seed(9)
  X <- matrix(rnorm(8 * 12), 8, 12)
  X <- X - rowMeans(X)
  expect_equal(check_condition(X), Inf)
  expect_error(whiten_model(X, method = "ZCA", lambda = 0), "positive-definite")
  expect_error(whiten_fit(diag(c(1, -1)), lambda = 1), "semidefinite")
  expect_error(whiten_fit(matrix(c(1, 1, 0, 1), 2) * 1e-12), "symmetric")
  expect_error(whiten_model(X, method = "PCA", n_comp = 8, lambda = 0), "rank")
  for (method in c("PCA", "SVD", "PCA-cor")) {
    m <- whiten_model(X, method = method, var_threshold = 1, lambda = 0)
    expect_equal(m$dim_out, 7)
    expect_equal(m$explained_var, 1, tolerance = 1e-12)
    Z <- predict(m, X)
    expect_equal(unname(cov(Z)), diag(7), tolerance = 1e-10)
    expect_equal(unwhiten(m, Z), X, tolerance = 1e-10, ignore_attr = TRUE)
    W <- whiten_fit(cov(X), method = method, n_comp = 5)
    expect_equal(unname(W %*% cov(X) %*% t(W)), diag(5), tolerance = 1e-10)
  }
  S <- cov(X)
  W <- whiten_fit(S, method = "ZCA", lambda = .1)
  shrunk <- .9 * S + .1 * mean(diag(S)) * diag(12)
  expect_equal(unname(W %*% shrunk %*% t(W)), diag(12), tolerance = 1e-10)
  x_flat <- cbind(X, flat = 0)
  colnames(x_flat) <- NULL
  expect_silent(whiten_model(x_flat, method = "PCA", n_comp = 3, lambda = 0))
})

test_that("partial covariance eigensolvers handle very small amplitudes", {
  skip_if_not_installed("RSpectra")
  set.seed(123)
  x <- matrix(rnorm(384 * 16), 384, 16) %*% chol(toeplitz(.8^(0:15)))
  for (method in c("PCA", "SVD")) {
    base <- whiten_model(x, method = method, lambda = 0, n_comp = 4, eig_method = "base")
    small <- whiten_model(x * 1e-8, method = method, lambda = 0, n_comp = 4,
                          eig_method = "rspectra")
    expect_equal(base$explained_var, small$explained_var, tolerance = 1e-10)
    expect_equal(unname(cov(predict(small, x * 1e-8))), diag(4), tolerance = 1e-10)
  }
})
