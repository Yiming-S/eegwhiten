test_that("one training subspace supports held-out average-referenced EEG", {
  set.seed(20261228)
  X <- array(rnorm(30 * 8 * 128), c(30, 8, 128))
  X <- sweep(X, c(1, 3), apply(X, c(1, 3), mean), "-")
  dimnames(X) <- list(NULL, paste0("Ch", 1:8), NULL)
  C <- epoch_covariances(X)
  fit <- fit_cov_subspace(C[1:20])
  expect_s3_class(fit, "cov_subspace")
  expect_output(print(fit), "<cov_subspace>")
  expect_identical(fit$rank, 7L)
  expect_identical(fit$channel_names, dimnames(X)[[2L]])
  expect_equal(unname(crossprod(fit$basis)), diag(7), tolerance = 1e-12)
  expect_lt(max(abs(colSums(fit$basis))), 1e-12)
  expect_length(fit$min_eigenvalues, 20)
  expect_true(all(fit$min_eigenvalues > 0))

  train <- tangent_space(predict(fit, C[1:20]))
  held <- predict(fit, C[21:30])
  V <- tangent_space(held, ref = attr(train, "reference"))
  expect_equal(dim(V), c(10, 28))
  expect_true(all(is.finite(V)))
  restored <- lift_cov_subspace(fit, untangent_space(V))
  expect_identical(dimnames(restored[[1]]), dimnames(C[[21]]))
  errors <- mapply(function(a, b) norm(a - b, "F") / norm(a, "F"), C[21:30], restored)
  expect_lt(max(errors), 1e-10)
})

test_that("projection uses the leading eigenvectors of the arithmetic training mean", {
  # Opposite cross terms cancel only in the mean. A per-trial PCA would
  # diagonalize each trial, losing these off-diagonal entries.
  A <- matrix(c(4, 1, 0, 1, 2, 0, 0, 0, 0), 3)
  B <- matrix(c(2, -1, 0, -1, 1, 0, 0, 0, 0), 3)
  fit <- fit_cov_subspace(list(a = A, b = B))
  expect_equal(fit$eigenvalues, c(3, 1.5, 0))
  expect_equal(fit$threshold / fit$eps, 3)
  expect_equal(unname(fit$basis), diag(3)[, 1:2])
  expect_equal(fit$min_eigenvalues,
               vapply(list(a = A, b = B), function(M) min(eigen(M[1:2, 1:2])$values), numeric(1)))
  projected <- predict(fit, list(a = A, b = B))
  expect_identical(names(projected), c("a", "b"))
  expect_equal(unname(projected$a), A[1:2, 1:2])
  expect_equal(unname(projected$b), B[1:2, 1:2])

  # Unseen high variance in the third channel must not change the basis.
  C <- diag(c(3, 2, 1000))
  expect_equal(unname(predict(fit, C)[[1]]), diag(c(3, 2)))
  expect_equal(predict(fit, list(C, A))[[2]], projected$a)
  one <- fit_cov_subspace(list(A, B), rank = 1)
  expect_equal(dim(one$basis), c(3, 1))
  expect_equal(lift_cov_subspace(one, predict(one, A))[[1]], diag(c(4, 0, 0)))
})

test_that("named axes are aligned for training, projection, and lifting", {
  A <- diag(c(5, 3, 0))
  dimnames(A) <- list(c("Fz", "Cz", "Pz"), c("Fz", "Cz", "Pz"))
  B <- A[c(3, 2, 1), c(2, 3, 1)]
  fit <- fit_cov_subspace(list(A, B))
  expect_identical(rownames(fit$basis), colnames(A))
  expect_equal(fit$eigenvalues, c(5, 3, 0))
  expect_equal(predict(fit, B), predict(fit, A))
  expect_equal(predict(fit, unname(A)), predict(fit, A))
  D <- predict(fit, A)[[1]]
  expect_equal(lift_cov_subspace(fit, D[2:1, 2:1]), list(A))
  array_in <- array(rep(as.vector(B), each = 2), c(2, 3, 3),
                    dimnames = c(list(c("t1", "t2")), dimnames(B)))
  expect_equal(predict(fit, array_in), list(t1 = D, t2 = D))
  expect_equal(fit_cov_subspace(array_in)$rank, 2)
  array_out <- array(rep(as.vector(D), each = 2), c(2, 2, 2),
                     dimnames = c(list(c("t1", "t2")), dimnames(D)))
  expect_equal(lift_cov_subspace(fit, array_out), list(t1 = A, t2 = A))
  expect_error(predict(fit, diag(2)), "dimension")
  colnames(B)[1] <- "X"
  expect_error(predict(fit, B), "channel names")
  expect_error(fit_cov_subspace(list(A, B)), "channel names")
  rownames(A)[2] <- rownames(A)[1]
  expect_error(fit_cov_subspace(A), "unique")
  colnames(D)[1] <- "invalid"
  expect_error(lift_cov_subspace(fit, D), "channel names")
})

test_that("every projected covariance must be positive-definite", {
  A <- diag(c(4, 2, 1))
  B <- diag(c(4, 0, 1))
  # The mean has full rank even though the second observation does not.
  expect_error(fit_cov_subspace(list(A, B)), "Projected covariance 2.*positive-definite")
  fit <- fit_cov_subspace(A, rank = 2)
  expect_error(predict(fit, list(A, B)), "Projected covariance 2.*rank 2")
  expect_error(predict(fit, diag(c(4, 2, -1))), "positive semidefinite")
  expect_error(fit_cov_subspace(diag(c(4, 2, -1)), 2), "positive semidefinite")
  expect_error(fit_cov_subspace(matrix(0, 2, 2)), "rank zero")
  expect_error(predict(fit, matrix(0, 3, 3)), "positive-definite")
  # Suppressing an almost-null direction must also work for rank one.
  one <- fit_cov_subspace(A, rank = 1)
  expect_error(predict(one, diag(c(1e-15, 1, 1))), "positive-definite")
})

test_that("rank and input checks are relative to each covariance scale", {
  for (s in c(1e-12, 1, 1e12)) {
    A <- s * diag(c(2, 1e-10, -1e-14))
    fit <- fit_cov_subspace(A)
    expect_identical(fit$rank, 2L)
    expect_equal(fit$threshold / (s * 1e-12), 2)
    expect_equal(fit$min_eigenvalues / (s * 1e-10), 1)
    expect_equal(fit_cov_subspace(A, eps = 1e-8)$rank, 1)
    expect_error(fit_cov_subspace(A, rank = 3), "numerical rank")
    expect_error(fit_cov_subspace(A, eps = 1e-15), "positive semidefinite")
    expect_error(predict(fit, s * diag(c(2, 1e-14, 0))), "positive-definite")
  }
})

test_that("single-channel arrays and invalid arguments are handled explicitly", {
  covs <- array(c(1, 2, 3), c(3, 1, 1))
  fit <- fit_cov_subspace(covs)
  expect_equal(fit$rank, 1)
  expect_equal(lift_cov_subspace(fit, predict(fit, covs)), lapply(1:3, matrix))
  for (bad in list(TRUE, -1, 0, 1.1, 2, NA_real_, Inf, c(1, 1), "1")) {
    expect_error(fit_cov_subspace(covs, rank = bad), "rank")
  }
  for (bad in list(NA_real_, 0, 1, Inf, -1, c(1e-8, 1e-6))) {
    expect_error(fit_cov_subspace(covs, eps = bad), "eps")
  }
  expect_error(fit_cov_subspace(list()), "No covariance")
  expect_error(fit_cov_subspace(matrix(c(1, 2, 3, 1), 2)), "symmetric")
  expect_error(fit_cov_subspace(array(0, c(2, 3, 4))), "shape")
  expect_error(fit_cov_subspace(list(diag(2), diag(3))), "dimension")
  expect_error(predict(fit, matrix(NA_real_)), "finite")
  expect_error(predict(fit, diag(2)), "dimension")
  expect_error(lift_cov_subspace(fit, diag(2)), "dimension")
  expect_error(lift_cov_subspace(fit, matrix(-1)), "positive-definite")
  expect_error(lift_cov_subspace(NULL, covs), "cov_subspace")
})
