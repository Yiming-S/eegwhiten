test_that("component matching separates channel order, signs and component order", {
  x <- rbind(diag(c(3, 2, 1)), -diag(c(3, 2, 1)))
  colnames(x) <- c("C3", "C4", "Cz")
  a <- whiten_model(x, method = "PCA", lambda = 0)
  y <- x[, c(2, 1, 3)]
  colnames(y) <- colnames(x)
  b <- whiten_model(y[, 3:1], method = "SVD", lambda = 0,
                    sign_reference = -diag(3)[3:1, c(2, 1, 3)])
  d <- diagnose_components(a, b)
  expect_identical(d$channel_matching, "name")
  expect_equal(d$matches$candidate, c(2, 1, 3))
  expect_equal(d$matches$swapped, c(TRUE, TRUE, FALSE))
  expect_true(all(d$matches$sign_flip))
  expect_equal(d$matches$angle_deg, rep(0, 3))
  expect_equal(d$subspace_overlap, 1)
  expect_equal(d$principal_angles_deg, rep(0, 3))

  # Older models store the channel labels only on the model.
  rownames(b$U) <- NULL
  expect_equal(diagnose_components(a, b), d)
  rownames(b$U) <- b$channel_names
  b$U <- b$U[3:1, ]
  expect_equal(diagnose_components(a, b), d)
})

test_that("rotations in a nearly tied subspace leave principal angles unchanged", {
  x <- rbind(diag(c(4, 3.99, 1)), -diag(c(4, 3.99, 1)))
  theta <- pi / 6
  rot <- diag(3)
  rot[1:2, 1:2] <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), 2)
  a <- whiten_model(x, method = "PCA", lambda = 0, n_comp = 2)
  b <- whiten_model(x %*% rot, method = "PCA", lambda = 0, n_comp = 2)
  d <- diagnose_components(a, b)
  expect_identical(d$channel_matching, "position")
  expect_equal(d$matches$angle_deg, c(30, 30))
  expect_true(all(d$matches$near_tie))
  expect_false(any(diagnose_components(a, b, gap_tol = 0.001)$matches$near_tie))
  expect_equal(d$principal_angles_deg, c(0, 0))
  one <- whiten_model(x, method = "PCA", lambda = 0, n_comp = 1)
  # The nearest eigenvalue to the first PC lies outside the retained basis.
  expect_equal(diagnose_components(one, b)$matches$reference_gap, 1 - (3.99 / 4)^2)
  expect_equal(diagnose_components(a, one)$unmatched_reference, 2L)
  expect_equal(diagnose_components(one, a)$unmatched_candidate, 2L)
  expect_equal(diagnose_components(a, one)$subspace_overlap, 0.5)
  third <- whiten_model(x[, 3:1], method = "PCA", lambda = 0, n_comp = 1)
  expect_equal(diagnose_components(one, third)$principal_angles_deg, 90)
  expect_equal(diagnose_components(one, third)$subspace_overlap, 0)
})

test_that("component assignment maximizes total similarity rather than the first row", {
  assign_pairs <- eegwhiten:::.component_assignment
  similarity <- rbind(c(.7, .6, 0), c(.6, 0, .1))
  for (A in list(similarity, t(similarity))) {
    pairs <- assign_pairs(A)
    expect_equal(sum(A[pairs]), 1.2)
    expect_equal(anyDuplicated(pairs[, 1]), 0L)
    expect_equal(anyDuplicated(pairs[, 2]), 0L)
  }
  tied <- assign_pairs(matrix(1, 3, 3))
  expect_equal(sort(tied[, 2]), 1:3)
})

test_that("component diagnostics require compatible input spaces", {
  set.seed(51)
  x <- matrix(rnorm(200), 50, 4, dimnames = list(NULL, letters[1:4]))
  a <- whiten_model(x, method = "PCA-cor", lambda = 0, n_comp = 2)
  b <- whiten_model(x * rep(c(1, 2, 3, 4), each = 50),
                    method = "PCA-cor", lambda = 0, n_comp = 2)
  expect_equal(diagnose_components(a, b)$subspace_overlap, 1)
  expect_error(diagnose_components(a, whiten_model(x)), "PCA-cor")
  expect_error(diagnose_components(a, whiten_model(x, method = "ZCA")), "components")
  expect_error(diagnose_components(a, whiten_model(x[, 1:3], method = "PCA-cor")),
               "channels")
  expect_error(diagnose_components(a, b, gap_tol = Inf), "gap_tol")
  colnames(x)[1] <- "Cz"
  expect_error(diagnose_components(a, whiten_model(x, method = "PCA-cor")),
               "channel names")
})

test_that("diagnostics separate shrinkage, reconstruction error and drift", {
  x <- rbind(diag(c(3, 2, 1)), -diag(c(3, 2, 1)))
  colnames(x) <- c("C3", "C4", "Cz")
  m <- whiten_model(x, method = "PCA", n_comp = 2, lambda = 0.25)
  d <- diagnose_whitening(m, x[, 3:1])
  expect_equal(d$variance_retained, m$explained_var)
  expect_equal(d$lambda, 0.25)
  expect_lt(d$reference$cov_dev_frob, 1e-12)
  expect_gt(d$training$cov_dev_frob, 0.1)
  expect_equal(d$observed$cov_dev_frob, check_whitening(predict(m, x))$cov_dev_frob)
  expect_equal(d$training$cov_dev_frob, d$observed$cov_dev_frob)
  expect_equal(d$observed$condition_number, 9)
  expect_equal(d$observed$relative_drift, 0, tolerance = 1e-12)
  expect_gt(d$observed$reference_distance, 0)
  expect_equal(d$observed$reconstruction_rmse, 1 / 3)
  expect_equal(diagnose_whitening(m, 2 * x)$observed$relative_drift, 3)
  expect_null(diagnose_whitening(m)$observed)
  expect_error(diagnose_whitening(m, x[1, , drop = FALSE]), "two rows")
})

test_that("rank, effective rank and condition reflect input covariance", {
  x <- rbind(diag(3), -diag(3))
  x[, 3] <- 0
  m <- whiten_model(x, method = "ZCA", lambda = 1)
  d <- diagnose_whitening(m, x)
  expect_equal(d$reference$rank, 3)
  expect_equal(d$reference$effective_rank, 3)
  expect_equal(d$training$rank, 2)
  expect_equal(d$observed$effective_rank, 2)
  expect_equal(d$observed$condition_number, Inf)
  expect_equal(d$variance_retained, 1)
  expect_lt(d$observed$reconstruction_rmse, 1e-12)
  expect_equal(diagnose_whitening(m, x * 0)$observed$effective_rank, 0)
  expect_equal(diagnose_whitening(m, x[1:2, ])$observed$rank, 1)
})

test_that("uncentered, robust, updated and legacy diagnostics respect the fit", {
  set.seed(11)
  x <- matrix(rnorm(180), 60, 3) + 2
  raw <- whiten_model(x, method = "Cholesky", center = FALSE, lambda = 0)
  d <- diagnose_whitening(raw, x)
  expect_lt(d$observed$cov_dev_frob, 1e-12)
  expect_equal(d$observed$relative_drift, 0, tolerance = 1e-12)
  expect_equal(diagnose_whitening(raw, x[1:2, ])$observed$rank, 2)
  m <- whiten_model(x, lambda = 0.2, cov_estimator = "regularized_tyler")
  robust <- diagnose_whitening(m, x)
  expect_null(robust$training)
  expect_true(is.na(robust$observed$relative_drift))
  expect_lt(robust$reference$cov_dev_frob, 1e-10)

  u <- whiten_model_update(whiten_model(x[1:30, ], lambda = 0.1),
                            x[31:60, ], decay = 0.5)
  weighted <- stats::cov.wt(x, wt = rep(c(0.5, 1), each = 30))$cov
  expect_equal(diagnose_whitening(u, x)$observed$relative_drift,
               norm(cov(x) - weighted, "F") / norm(weighted, "F"))
  attr(u, "eegwhiten_schema") <- NULL
  u$stat_scatter <- NULL
  expect_null(diagnose_whitening(u)$training)
  attr(u, "eegwhiten_schema") <- 99L
  expect_error(diagnose_whitening(u), "Unsupported")
  expect_error(diagnose_components(u, u), "Unsupported")
  expect_error(diagnose_whitening(x), "whiten_model")
})
