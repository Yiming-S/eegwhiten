test_that("test trials cannot define the coordinates of an unnamed fit", {
  ref <- diag(c(9, 1))
  A <- ref
  dimnames(A) <- rep(list(c("C3", "C4")), 2L)
  B <- A[2:1, 2:1]
  batch <- list(B, A, A[2:1, ])
  space <- fit_cov_subspace(ref, rank = 1)
  projected <- predict(space, batch)
  expect_equal(projected[[2L]], predict(space, A)[[1L]])
  expect_equal(vapply(projected, as.numeric, numeric(1)), c(1, 9, 9))
  fixed <- tangent_space(batch, ref = ref)
  expect_null(dimnames(attr(fixed, "reference")))
  expect_equal(fixed[2L, ], tangent_space(A, ref = ref)[1L, ])
  expect_equal(fixed[3L, ], rep(0, 3), tolerance = 1e-12)
  map <- fit_tangent_space(ref, mean_method = "euclid")
  expect_equal(predict(map, batch)[2L, ], predict(map, A)[1L, ])
  expect_equal(as.numeric(predict(map, batch)), as.numeric(fixed))
  named <- fit_tangent_space(A, mean_method = "euclid")
  expect_equal(as.numeric(predict(named, batch)), rep(0, 9), tolerance = 1e-12)
  expect_equal(as.numeric(tangent_space(batch, ref = A)), rep(0, 9), tolerance = 1e-12)
})

test_that("EA inverse matches trial IDs independently from channel names", {
  X <- cbind(C3 = 1:4, C4 = c(0, 1, 3, 2))
  raw <- list(A = X, B = X + 100)
  fit <- euclidean_alignment(raw, input = "raw")
  Z <- rev(fit$aligned)
  mu <- lapply(fit$centers, rev)
  expect_equal(inverse_ea(fit$model, Z, mu), rev(raw))
  expect_equal(inverse_ea(fit$model, Z, unname(rev(mu))), rev(raw))
  expect_equal(inverse_ea(fit$model, unname(Z), rev(mu)), unname(rev(raw)))
  for (bad in list(c("A", "C"), c("A", "A"), c("A", " "), c(NA, "B"))) {
    expect_error(inverse_ea(fit$model, Z, setNames(mu, bad)), "trial IDs")
    expect_error(inverse_ea(fit$model, setNames(Z, bad), mu), "trial IDs")
  }
})

test_that("a tangent model reuses the fitted reference and survives slicing", {
  A <- diag(c(2, 4, 8))
  A[1, 3] <- A[3, 1] <- 1
  dimnames(A) <- rep(list(c("Fz", "C3", "C4")), 2L)
  train <- list(A, 2 * A, 3 * A, 100 * A)
  test <- list(t1 = A[3:1, 3:1], t2 = A * 4)
  for (method in c("riemann", "euclid", "logeuclid")) {
    for (order in c("R", "pyriemann")) {
      fit <- fit_tangent_space(train, method, trim = 0.25, convention = order)
      expect_s3_class(fit, "tangent_model")
      expect_output(print(fit), "<tangent_model>")
      direct <- tangent_space(train, mean_method = method, trim = 0.25, convention = order)
      expect_equal(fit$reference, attr(direct, "reference"))
      expect_equal(fit$trimming, attr(direct, "trimming"))
      expect_equal(unname(fit$ref_half %*% fit$ref_inv_half), diag(3), tolerance = 1e-12)
      V <- predict(fit, test)
      expect_equal(V, tangent_space(test, ref = fit$reference, mean_method = method,
                                    convention = order))
      expect_equal(inverse_tangent(fit, V), list(t1 = A, t2 = 4 * A))
      one <- V[2, , drop = FALSE]
      expect_null(attr(one, "convention"))
      expect_equal(inverse_tangent(fit, one), list(t2 = 4 * A))
      expect_equal(inverse_tangent(fit, V[1, ]), list(A))
      expect_equal(predict(unserialize(serialize(fit, NULL)), test), V)
    }
  }
})

test_that("tangent models retain singleton dimensions, IDs and fitted tolerance", {
  X <- array(c(1, 2), c(2, 1, 1), dimnames = list(c("A", "B"), "Cz", "Cz"))
  model <- fit_tangent_space(X)
  V <- predict(model, X)
  expect_identical(dim(V), c(2L, 1L))
  expect_identical(rownames(V), c("A", "B"))
  reconstructed <- inverse_tangent(model, V)
  expect_identical(names(reconstructed), c("A", "B"))
  expect_equal(reconstructed$B, matrix(2, 1, 1, dimnames = list("Cz", "Cz")))
  small <- diag(c(1, 1e-13))
  expect_error(fit_tangent_space(small), "positive-definite")
  map <- fit_tangent_space(small, eps = 1e-15, mean_method = "euclid")
  expect_equal(diag(inverse_tangent(map, predict(map, small))[[1]]) / diag(small),
               c(1, 1), tolerance = 1e-12)
})

test_that("a fitted tangent map rejects incompatible inputs and metadata", {
  A <- diag(3)
  dimnames(A) <- rep(list(c("C3", "C4", "Pz")), 2L)
  model <- fit_tangent_space(A)
  other <- fit_tangent_space(2 * A)
  py <- fit_tangent_space(A, convention = "pyriemann")
  V <- predict(model, A)
  expect_error(inverse_tangent(other, V), "reference")
  expect_error(inverse_tangent(py, V), "convention")
  expect_error(inverse_tangent(model, c(1, 2, 3)), "6 columns")
  expect_error(inverse_tangent(model, rep(Inf, 6)), "finite")
  expect_error(inverse_tangent(NULL, V), "tangent_model")
  expect_error(predict(model, diag(2)), "3 x 3")
  expect_error(predict(model, diag(c(1, 2, -1))), "positive-definite")
  dimnames(A) <- rep(list(c("C3", "C4", "Fz")), 2L)
  expect_error(predict(model, A), "channel names")
  attr(model, "eegwhiten_schema") <- 999L
  expect_error(predict(model, A), "model format")
  expect_error(inverse_tangent(model, V), "model format")
})
