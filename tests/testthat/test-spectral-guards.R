test_that("two-channel reduction and automatic solver choices are well defined", {
  S <- matrix(c(2, 0.4, 0.4, 1), 2)
  X <- rbind(chol(S), -chol(S))
  for (method in c("PCA", "PCA-cor", "SVD")) {
    W <- whiten_fit(S, method, n_comp = 1)
    expect_identical(dim(W), c(1L, 2L))
    expect_equal(W, whiten_fit(S, method, n_comp = 1, eig_method = "base"))
    expect_equal(as.numeric(W %*% S %*% t(W)), 1)
    m <- whiten_model(X, method = method, lambda = 0, n_comp = 1)
    expect_equal(as.numeric(cov(predict(m, X))), 1)
    if (requireNamespace("RSpectra", quietly = TRUE)) {
      expect_equal(whiten_fit(S, method, n_comp = 1, eig_method = "rspectra"), W)
    }
  }
  solve <- eegwhiten:::.eigen_spd
  expect_identical(solve(diag(1:22), 6)$engine, "eigen")
  expect_identical(solve(diag(1:64), 63)$engine, "eigen")
  if (requireNamespace("RSpectra", quietly = TRUE)) {
    expect_identical(solve(diag(1:64), 8)$engine, "RSpectra")
    expect_equal(solve(diag(1:64), 8)$values, 64:57, tolerance = 1e-10)
  }
})

test_that("a large positive eigenvalue cannot conceal an invalid correlation", {
  S <- diag(3)
  S[1, 2] <- S[2, 1] <- 2
  for (scale in c(1, 1e-12)) {
    expect_error(PCA_cor(S * scale, n_comp = 1), "semidefinite")
    expect_error(whiten_fit(S * scale, "PCA-cor", n_comp = 1), "positive")
  }
  S[1, 2] <- S[2, 1] <- 1
  W <- PCA_cor(S, n_comp = 2)$W
  expect_equal(unname(W %*% S %*% t(W)), diag(2), tolerance = 1e-12)
  expect_error(PCA_cor(S), "Non-positive")
  for (d in c(3L, 50L)) {
    skew <- diag(c(1, rep(1e-10, d - 1L)))
    skew[3, 2] <- 2e-10
    expect_error(PCA_cor(skew, n_comp = 1), "symmetric")
    expect_error(ZCA_cor(skew), "symmetric")
    expect_error(whiten_fit(skew, "PCA-cor", n_comp = 1), "symmetric")
  }
})

test_that("sign references use channel names only when both matrices have them", {
  set.seed(40)
  X <- matrix(rnorm(360), 120, 3, dimnames = list(NULL, c("C3", "C4", "Cz")))
  for (method in c("PCA", "SVD", "PCA-cor")) {
    m <- whiten_model(X, method = method, lambda = 0)
    expect_identical(rownames(m$U), colnames(X))
    ref <- -m$U[3:1, ]
    other <- whiten_model(X, method = method, lambda = 0, sign_reference = ref)
    expect_equal(other$W, -m$W)
    expect_equal(whiten_fit(cov(X), method, sign_reference = ref), -m$W,
                 tolerance = 1e-10)
    partial <- -m$U[, 1, drop = FALSE]
    partial_fit <- whiten_model(X, method = method, lambda = 0, sign_reference = partial)
    expect_equal(partial_fit$W[1, ], -m$W[1, ])
    expect_equal(partial_fit$W[2:3, ], m$W[2:3, ])
    expect_null(rownames(whiten_model(unname(X), method = method, lambda = 0,
                                      sign_reference = ref)$U))
    rownames(ref)[1] <- "Fz"
    expect_error(whiten_fit(cov(X), method, sign_reference = ref), "channel names")
    rownames(ref)[1] <- rownames(ref)[2]
    expect_error(whiten_model(X, method = method, sign_reference = ref), "unique")
  }
  for (bad in list(matrix(NA_real_, 3, 2), matrix(Inf, 3, 1), matrix("x", 3, 1),
                   matrix(numeric(), 3, 0))) {
    expect_error(whiten_model(X, method = "PCA", sign_reference = bad), "sign_reference")
    expect_error(whiten_fit(cov(X), "PCA-cor", sign_reference = bad), "sign_reference")
    expect_error(SVD(cov(X), sign_ref = bad), "sign_ref")
  }
})

test_that("relative whitening resolves positive ratios in a wide spectrum", {
  a <- 0.35
  U <- matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
  A <- U %*% diag(c(1, 1e-9)) %*% t(U)
  B <- U %*% diag(c(1e-9, 1)) %*% t(U)
  fit <- whiten_relative(A, B)
  expect_equal(fit$values / c(1e9, 1e-9), c(1, 1), tolerance = 1e-6)
  expect_equal(unname(fit$W %*% B %*% t(fit$W)), diag(2), tolerance = 1e-6)
  ratios <- diag(fit$W %*% A %*% t(fit$W))
  expect_equal(unname(ratios / fit$values), c(1, 1), tolerance = 1e-6)
})
