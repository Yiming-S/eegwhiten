test_that("automatic intensities preserve the result when changing EEG units", {
  set.seed(42)
  X <- matrix(rnorm(4000), 1000, 4)
  X[, 2] <- X[, 1] + 0.2 * X[, 2]
  for (method in c("oas", "lw")) {
    fit <- function(Y) whiten_model(Y, method = "ZCA", lambda_method = method)
    a <- fit(X)
    b <- fit(X * 1e-6)
    expect_lt(a$lambda, 1)
    expect_equal(a$lambda, b$lambda, tolerance = 1e-12)
    expect_equal(predict(a, X), predict(b, X * 1e-6), tolerance = 1e-10)
  }
  Xc <- scale(X, scale = FALSE)
  expect_equal(eegwhiten:::.lambda_ss(Xc), eegwhiten:::.lambda_ss(Xc * 1e-18), tolerance = 1e-12)
  # Check the simplified LW numerator against the sum of outer-product errors.
  n <- nrow(Xc)
  S <- crossprod(Xc) / n
  beta <- sum(apply(Xc, 1, function(x) sum((tcrossprod(x) - S)^2))) / n^2
  gamma <- sum((S - diag(mean(diag(S)), ncol(X)))^2)
  expect_equal(eegwhiten:::.lambda_lw(Xc), beta / gamma, tolerance = 1e-12)
})

test_that("Tyler weighting agrees with removal and integer replication", {
  set.seed(42)
  X <- matrix(rnorm(400), 100, 4)
  X[, 2] <- X[, 1] + 0.2 * X[, 2]
  fit <- function(Y, w = NULL) {
    whiten_model(Y, method = "ZCA", lambda = 0, cov_estimator = "tyler",
                 sample_weight = w)
  }
  a <- fit(X)
  b <- fit(rbind(X, 1000 * X, 2000 * X), rep(c(1, 0, 0), each = nrow(X)))
  expect_equal(a$cov, b$cov)
  expect_equal(predict(a, X), predict(fit(X * 1e-6), X * 1e-6), tolerance = 1e-9)
  w <- rep(1:4, length.out = nrow(X))
  repeated <- X[rep(seq_len(nrow(X)), w), ]
  expect_equal(fit(X, w)$cov, fit(repeated)$cov, tolerance = 1e-9)
  expect_error(fit(X, c(1, rep(0, 99))), "positive weights")
  expect_error(fit(X * 0), "total variance")
})

test_that("threshold updates reselect dimensions unless explicitly held fixed", {
  set.seed(1)
  A <- matrix(rnorm(400), 100, 4)
  A[, 1] <- 20 * A[, 1]
  B <- 20 * matrix(rnorm(4000), 1000, 4)
  fit <- function(X) whiten_model(X, method = "PCA", var_threshold = 0.9, lambda = 0)
  m <- fit(A)
  u <- whiten_model_update(m, B)
  full <- fit(rbind(A, B))
  expect_equal(m$n_comp, 1)
  expect_equal(u$n_comp, full$n_comp)
  expect_equal(u$dim_out, 4)
  expect_equal(u$explained_var, full$explained_var)
  expect_equal(unwhiten(u, predict(u, B)), B, ignore_attr = TRUE)
  expect_warning(held <- whiten_model_update(m, B, keep_n_comp = TRUE), "below var_threshold")
  expect_equal(held$n_comp, 1)
  expect_lt(held$explained_var, m$var_threshold)
  expect_equal(whiten_model_update(held, B)$n_comp, 4)
  expect_error(whiten_model_update(m, B, keep_n_comp = NA), "keep_n_comp")
  expect_error(whiten_model_update(m, B[0, ]), "at least one row")
  explicit <- whiten_model(A, method = "PCA", n_comp = 2, lambda = 0)
  expect_equal(whiten_model_update(explicit, B)$dim_out, 2)
})

test_that("cumulative OAS updates match full fits with and without centering", {
  set.seed(1)
  A <- matrix(rnorm(400), 100, 4)
  B <- matrix(rnorm(4000), 1000, 4)
  B[, 1] <- B[, 1] * 20
  for (center in c(TRUE, FALSE)) {
    fit <- function(X) whiten_model(X, method = "ZCA", center = center)
    m <- fit(A)
    u <- whiten_model_update(m, B)
    full <- fit(rbind(A, B))
    expect_equal(u$lambda_update, "recomputed")
    expect_lt(u$lambda, m$lambda)
    expect_equal(u$lambda, full$lambda, tolerance = 1e-10)
    expect_equal(u$cov, full$cov, tolerance = 1e-10)
    expect_equal(u$W, full$W, tolerance = 1e-10)
  }
})

test_that("updates match named channels before accumulating statistics", {
  set.seed(38)
  X <- matrix(rnorm(600), 200, 3, dimnames = list(NULL, c("C3", "C4", "Cz")))
  m <- whiten_model(X[1:100, ], method = "ZCA", lambda = 0.1)
  Y <- X[101:200, c(3, 1, 2)]
  u <- whiten_model_update(m, Y)
  expect_equal(u$cov, whiten_model(X, method = "ZCA", lambda = 0.1)$cov)
  colnames(Y)[1] <- "Pz"
  expect_error(whiten_model_update(m, Y), "channel names")
  m$channel_names <- NULL
  expect_silent(whiten_model_update(m, unname(Y)))
})

test_that("updates distinguish frozen automatic shrinkage from a fixed input", {
  set.seed(12)
  A <- matrix(rnorm(400), 100, 4)
  B <- matrix(rnorm(400), 100, 4)
  for (m in list(whiten_model(A, lambda_method = "lw"),
                 whiten_model(A, shrink_target = "diagonal"))) {
    expect_warning(u <- whiten_model_update(m, B), "Keeping the previous lambda")
    expect_equal(u$lambda_update, "frozen")
    expect_identical(u$lambda, m$lambda)
    expect_silent(whiten_model_update(u, B))
  }
  m <- whiten_model(A)
  expect_warning(u <- whiten_model_update(m, B, decay = 0.8), "previous lambda")
  expect_equal(u$lambda_update, "frozen")
  expect_true(u$sample_weighted)
  expect_warning(whiten_model_update(m, B, sample_weight = runif(100)), "previous lambda")
  # Simulate an older model where decay was absent from the metadata.
  u$sample_weighted <- FALSE
  u$lambda_update <- u$shrink_target <- NULL
  expect_warning(v <- whiten_model_update(u, B), "previous lambda")
  expect_identical(v$lambda, m$lambda)
  expect_true(v$sample_weighted)
  fixed <- whiten_model(A, method = "ZCA", lambda = 0.1)
  updated <- whiten_model_update(fixed, B, decay = 0.8)
  ref <- whiten_model(rbind(A, B), method = "ZCA", lambda = 0.1,
                      sample_weight = rep(c(0.8, 1), each = 100))
  expect_equal(updated$lambda_update, "fixed")
  expect_equal(updated$cov, ref$cov, tolerance = 1e-12)
})
