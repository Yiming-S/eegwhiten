test_that("changing units preserves relative whitening and SPD geometry", {
  X <- cbind(C3 = c(-1, 1, -1, 1), C4 = c(2, 2, -2, -2))
  A <- diag(c(1, 2)) * 1e-13
  B <- diag(c(3, 4)) * 1e-13
  expect_equal(whiten_relative(A, A)$values, c(1, 1))
  expect_equal(recenter(X * 1e-6)$Z, recenter(X)$Z)
  for (metric in c("logeuclid", "riemann")) {
    expect_equal(riemann_distance(A, A, metric), 0, tolerance = 1e-12)
    expect_equal(riemann_distance(A, B, metric), riemann_distance(B, A, metric))
    expect_equal(riemann_distance(A, B, metric), riemann_distance(A * 1e12, B * 1e12, metric))
    expect_equal(spd_mean(list(A), metric) * 1e13, A * 1e13)
  }
})

test_that("per-epoch automatic shrinkage tracks squared signal units", {
  set.seed(53)
  X <- array(rnorm(4 * 3 * 80), c(4, 3, 80))
  X[, 2, ] <- X[, 1, ] + 0.1 * X[, 2, ]
  large <- epoch_covariances(X, lambda = "auto")
  small <- epoch_covariances(X * 1e-6, lambda = "auto")
  expect_equal(lapply(small, function(S) S * 1e12), large, tolerance = 1e-10)
})

test_that("explicit spectral tolerance propagates through both maps and EA", {
  A <- diag(c(1e-13, 1))
  expect_error(spd_mean(list(A), "logeuclid"), "positive-definite")
  V <- tangent_space(list(A), mean_method = "logeuclid", eps = 1e-15)
  expect_equal(diag(untangent_space(V)[[1]]) / diag(A), c(1, 1))
  ea <- euclidean_alignment(list(A), input = "cov", eps = 1e-15)
  expect_equal(ea$aligned[[1]], diag(2))
  expect_equal(diag(inverse_ea(ea$model, ea$aligned)[[1]]) / diag(A), c(1, 1))
  expect_error(riemann_distance(A, A, eps = -1), "eps")
  expect_error(spd_mean(list(A), max_iter = 1.5), "max_iter")
  expect_error(tangent_space(list(diag(c(-1, 2)))), "positive-definite")
  expect_error(riemann_distance(A, matrix(1:4, 2) * 1e-13), "symmetric")
  expect_error(untangent_space(c(1, NA, 2), ref = diag(2)), "finite")
})

test_that("Riemannian mean damps oscillation and reports unfinished iteration", {
  covs <- list(diag(c(400, 1)), diag(c(1, 400)), matrix(c(401, 399, 399, 401), 2) / 2)
  expect_warning(spd_mean(covs, max_iter = 1), "did not converge.*residual")
  expect_silent(M <- spd_mean(covs))
  expect_lt(sqrt(sum(colMeans(tangent_space(covs, ref = M))^2)), 1e-6)
})

test_that("alignment matches channel labels and inverts each session's own mean", {
  X <- cbind(C3 = c(1, 3, 1, 3), C4 = c(5, 5, 1, 1))
  Y <- X[, 2:1] + 10
  ea <- euclidean_alignment(list(X, Y), input = "raw")
  expect_equal(ea$aligned[[1]], ea$aligned[[2]])
  expect_equal(predict(ea$model, Y), ea$aligned[[2]])
  expect_equal(inverse_ea(ea$model, ea$aligned, center = ea$centers), list(X, X + 10))
  expect_equal(inverse_ea(ea$model, ea$aligned[[2]], center = colMeans(Y)), X + 10)
  expect_error(inverse_ea(ea$model, ea$aligned, center = list(colMeans(Y))), "one center")
  expect_equal(euclidean_alignment(list(X), center = FALSE)$covariances[[1]], crossprod(X) / 3)
  expect_equal(recenter(X, center = FALSE)$reference_cov, crossprod(X) / 3)
  rc <- recenter(X, reference = cov(Y))
  expect_equal(predict(rc, X[, 2:1]), rc$Z)
  ged <- whiten_relative(cov(X), cov(Y))
  expect_equal(ged$values, c(1, 1))
  expect_equal(predict(ged, X[, 2:1]), predict(ged, X))
  colnames(Y) <- c("C3", "Cz")
  for (model in list(ea$model, rc, ged)) expect_error(predict(model, Y), "channel names")
  expect_error(euclidean_alignment(list(X, Y)), "channel names")
})

test_that("named covariance inputs are aligned on both axes", {
  X <- cbind(C3 = c(1, 3, 1, 3), C4 = c(5, 5, 1, 1))
  C <- cov(X)
  D <- C[2:1, 2:1]
  ea <- euclidean_alignment(list(C, D), input = "cov")
  expect_equal(predict(ea$model, D), ea$aligned[[1]])
  expect_equal(riemann_distance(C, D), 0, tolerance = 1e-12)
  expect_equal(spd_mean(list(C, D)), C)
  V <- tangent_space(list(D), ref = C)
  expect_equal(untangent_space(V)[[1]], C)
  a <- array(D, c(1, 2, 2), dimnames = c(list(NULL), dimnames(D)))
  expect_equal(tangent_space(a, ref = C), V)
  T <- array(t(X), c(1, 2, 4), dimnames = list(NULL, colnames(X), NULL))
  expect_equal(epoch_covariances(T)[[1]], C)
  colnames(D) <- rownames(D) <- c("Cz", "C3")
  expect_error(tangent_space(list(D), ref = C), "channel names")
})
