test_that("EA uses each covariance's scale and symmetrizes within tolerance", {
  large <- diag(2) * 1e6
  small <- diag(2) * 1e-6
  small[1, 2] <- 1e-8 * max(small)
  symmetric <- (small + t(small)) / 2
  inputs <- list(a = large, b = small)
  fit <- euclidean_alignment(inputs, input = "cov", mean_method = "euclid")
  expect_identical(fit$covariances$b, symmetric)
  expect_identical(names(fit$aligned), names(inputs))
  expect_equal(predict(fit$model, inputs), fit$aligned, tolerance = 1e-13)
  expect_equal(predict(fit$model, small), t(fit$W) %*% symmetric %*% fit$W,
               tolerance = 1e-13)

  inputs$b[1, 2] <- 2 * small[1, 2]
  expect_error(euclidean_alignment(inputs, input = "cov"), "symmetric")
  expect_error(predict(fit$model, inputs), "symmetric")
})

test_that("EA still checks each trial before averaging or shrinkage", {
  I <- diag(2)
  model <- euclidean_alignment(list(I), input = "cov")$model
  for (bad in list(matrix("a", 2, 2), matrix(1, 2, 3), diag(3), 1:4,
                   diag(c(NA, 1)), diag(c(1, Inf)), diag(c(NaN, 1)))) {
    expect_error(euclidean_alignment(list(I, bad), input = "cov"))
    expect_error(predict(model, list(I, bad)))
  }
  singular <- diag(c(1, 0))
  expect_error(euclidean_alignment(list(I, singular), "cov", "euclid"), "positive-definite")
  expect_error(predict(model, list(I, singular)), "positive-definite")
  near <- diag(c(1, -5e-13))
  fit <- euclidean_alignment(list(I, singular, near), "cov", "euclid", lambda = 0.25)
  expect_equal(predict(fit$model, list(I, singular, near)), fit$aligned, tolerance = 1e-13)
  expect_equal(fit$aligned[[2]], t(fit$W) %*% singular %*% fit$W, tolerance = 1e-13)
  bad <- list(I, diag(c(1, -2e-12)))
  expect_error(euclidean_alignment(bad, "cov", lambda = 1), "positive semidefinite")
  expect_error(predict(fit$model, bad), "positive semidefinite")
  expect_error(euclidean_alignment(list(I, near), "cov", lambda = 1, eps = 1e-14),
               "positive semidefinite")
})

test_that("unnamed EA models match the two axes independently for each trial", {
  A <- matrix(c(4L, 1L, 1L, 2L), 2)
  B <- C <- A
  dimnames(B) <- list(c("C3", "C4"), c("C3", "C4"))
  dimnames(C) <- list(c("Fz", "Pz"), c("Fz", "Pz"))
  trials <- list(first = B[2:1, ], second = A, third = C[, 2:1])
  for (lambda in c(0, 0.1)) {
    fit <- euclidean_alignment(list(A), "cov", lambda = lambda)
    expected <- lapply(list(first = A, second = A, third = A[2:1, 2:1]),
                       function(S) t(fit$W) %*% S %*% fit$W)
    expect_equal(predict(fit$model, trials), expected, tolerance = 1e-12)
    expect_error(euclidean_alignment(trials, "cov", lambda = lambda), "channel names")
  }
})

test_that("raw EA batches center each trial after restoring its channel order", {
  X <- cbind(C3 = 1:4, C4 = c(0, 1, 3, 2))
  Y <- X[1:3, ] + 12
  inputs <- list(x = X, y = Y[, 2:1])
  fit <- euclidean_alignment(inputs, "raw")
  expected <- lapply(list(x = X, y = Y), function(z) {
    sweep(z, 2, colMeans(z)) %*% fit$W
  })
  expect_equal(predict(fit$model, inputs), expected, tolerance = 1e-12)
  expect_equal(inverse_ea(fit$model, expected, fit$centers), list(x = X, y = Y))
})

test_that("covariance arrays match direct matrix products and list fits", {
  x <- array(0, c(3, 2, 2))
  x[1, , ] <- matrix(c(4, 1, 1, 2), 2)
  x[2, , ] <- matrix(c(2, -0.5, -0.5, 3), 2)
  x[3, , ] <- diag(c(7, 1))
  inputs <- lapply(1:3, function(i) x[i, , ])
  for (method in c("euclid", "logeuclid", "riemann")) {
    for (lambda in c(0, 0.2)) {
      fit <- euclidean_alignment(x, "cov", method, lambda = lambda)
      ref <- euclidean_alignment(inputs, "cov", method, lambda = lambda)
      expect_equal(fit$W, ref$W, tolerance = 1e-12)
      expect_equal(fit$covariances, ref$covariances, tolerance = 1e-12)
      expected <- x
      for (i in 1:3) expected[i, , ] <- t(ref$W) %*% inputs[[i]] %*% ref$W
      expect_equal(fit$aligned, expected, tolerance = 1e-12)
      expect_equal(predict(ref$model, x), expected, tolerance = 1e-12)
      expect_equal(inverse_ea(fit$model, fit$aligned), x, tolerance = 1e-12)
    }
  }
})

test_that("EA arrays preserve trial IDs, channel names and singleton dimensions", {
  labels <- c("C3", "C4")
  x <- array(c(3, 1, 1, 2), c(1, 2, 2), dimnames = list("T1", labels, labels))
  fit <- euclidean_alignment(x[, 2:1, , drop = FALSE])
  expect_identical(fit$input_type, "cov")
  expect_identical(dimnames(fit$aligned), dimnames(x))
  expect_equal(predict(fit$model, x[, , 2:1, drop = FALSE]), fit$aligned)
  expect_equal(inverse_ea(fit$model, fit$aligned), x)
  dimnames(x)[[3]] <- c("C3", "C3")
  expect_error(predict(fit$model, x), "channel names")
  single <- array(c(1, 3), c(2, 1, 1))
  fit <- euclidean_alignment(single, "cov", "euclid")
  expect_equal(fit$aligned, single / 2)
  expect_equal(predict(fit$model, single), single / 2)
  expect_equal(inverse_ea(fit$model, fit$aligned), single)
})

test_that("EA arrays reject malformed inputs and invalid later trials", {
  x <- array(rep(diag(2), each = 2), c(2, 2, 2))
  model <- euclidean_alignment(x, "cov")$model
  for (bad in list(array(1, c(2, 2, 3)), array(1, c(0, 2, 2)),
                   array(1, c(2, 0, 0)), array("a", dim(x)))) {
    expect_error(euclidean_alignment(bad, "cov"))
    expect_error(predict(model, bad))
  }
  for (bad in list(diag(c(1, Inf)), diag(c(0, 1)), matrix(1:4, 2))) {
    x[2, , ] <- bad
    expect_error(euclidean_alignment(x, "cov", "euclid"))
    expect_error(predict(model, x))
  }
  expect_error(inverse_ea(model, array(Inf, dim(x))), "finite")
})

test_that("EA retains legacy prediction formats and finite-value diagnostics", {
  S <- diag(2)
  model <- euclidean_alignment(list(S))$model
  expect_identical(predict(model, array(list(S, S), c(1, 2))), list(S, S))
  expect_identical(predict(model, list()), list())
  bad <- diag(c(1, Inf))
  expect_error(recenter(matrix(1:12, 6), reference = bad), "Each covariance must be")
  expect_error(euclidean_alignment(list(bad), "cov"), "All elements in X_list")
  expect_error(predict(model, bad), "newdata must contain")
  expect_error(predict(model, diag(c(1, .Machine$double.xmax))), "finite")
  expect_error(euclidean_alignment(array(1, c(2, 1, 1)), "raw"), "list")
})

test_that("EA shrinkage preserves the intended diagonal and original input", {
  x <- array(0, c(2, 2, 2))
  x[1, , ] <- matrix(c(4, 1, 1, 2), 2)
  x[2, , ] <- diag(c(2, 0))
  for (target in c("identity", "diagonal")) {
    fit <- euclidean_alignment(x, "cov", "euclid", lambda = 0.25, shrink_target = target)
    for (i in 1:2) {
      S <- x[i, , ]
      D <- if (target == "diagonal") diag(diag(S)) else diag(mean(diag(S)), 2)
      expect_equal(fit$covariances[[i]], 0.75 * S + 0.25 * D, tolerance = 1e-14)
      expect_equal(fit$aligned[i, , ], t(fit$W) %*% S %*% fit$W, tolerance = 1e-14)
    }
  }
})
