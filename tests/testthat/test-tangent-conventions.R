test_that("inverse tangent maps use the feature channel order", {
  ch <- c("C3", "C4")
  A <- B <- diag(2)
  dimnames(A) <- dimnames(B) <- list(ch, ch)
  diag(A) <- c(4, 1)
  diag(B) <- c(1, 9)
  V <- tangent_space(A, ref = B)
  expect_equal(untangent_space(V, ref = B[2:1, 2:1])[[1]], A)
  expect_equal(untangent_space(V, ref = unname(B))[[1]], A)
  wrong <- B
  dimnames(wrong) <- list(c("C3", "Pz"), c("C3", "Pz"))
  expect_error(untangent_space(V, ref = wrong), "channel names")
})

test_that("pyRiemann SCM uses the number of samples as divisor", {
  X <- array(seq_len(30), c(2, 3, 5))
  for (center in c(TRUE, FALSE)) {
    C <- epoch_covariances(X, center = center, convention = "pyriemann")
    expected <- X[1, , ]
    if (center) expected <- expected - rowMeans(expected)
    expect_equal(C[[1]], tcrossprod(expected) / 5)
    expect_equal(epoch_covariances(X, center = center)[[1]], C[[1]] * 5/4)
  }
  expect_error(epoch_covariances(X, lambda = 0.3, cov_estimator = "regularized_tyler",
                                 convention = "pyriemann"), "empirical")
})

test_that("tangent coordinates use the requested upper triangle convention", {
  L <- matrix(c(1, 0.1, 0.2, 0.1, 2, 0.3, 0.2, 0.3, 3), 3)
  e <- eigen(L, symmetric = TRUE)
  C <- e$vectors %*% diag(exp(e$values)) %*% t(e$vectors)
  py <- tangent_space(C, ref = diag(3), convention = "pyriemann")
  native <- tangent_space(C, ref = diag(3))
  expect_equal(as.vector(py), c(1, sqrt(2)*0.1, sqrt(2)*0.2, 2, sqrt(2)*0.3, 3))
  expect_equal(as.vector(native), as.vector(py)[c(1, 2, 4, 3, 5, 6)])
  expect_equal(untangent_space(py)[[1]], C)
  v <- structure(as.numeric(py), reference = diag(3), convention = "pyriemann")
  expect_equal(untangent_space(v)[[1]], C)
  expect_equal(untangent_space(py[1, ], ref = diag(3), convention = "pyriemann")[[1]], C)
  expect_equal(untangent_space(native)[[1]], C)
  expect_error(untangent_space(py, convention = "R"), "convention")
  expect_error(tangent_space(C, convention = "other"), "arg")
  x <- tangent_space(list(matrix(2), matrix(3)), convention = "pyriemann")
  expect_equal(untangent_space(x), list(matrix(2), matrix(3)))
})

test_that("Riemannian distance applies relative tolerance to both inputs", {
  A <- diag(c(1, 0.1))
  B <- diag(c(1, 0.001))
  expect_error(riemann_distance(A, B, eps = 0.005), "positive-definite")
  expect_error(riemann_distance(B, A, eps = 0.005), "positive-definite")
  expect_error(tangent_space(B, ref = A, eps = 0.005), "positive-definite")
  expect_error(tangent_space(B, eps = 0.005), "positive-definite")
  expect_equal(riemann_distance(A, B), riemann_distance(B, A))
})

test_that("extreme external features cannot silently return a non-SPD matrix", {
  expect_error(untangent_space(c(800, 0, 0), ref = diag(2)), "finite")
  expect_error(untangent_space(c(-800, 0, 0), ref = diag(2)), "positive-definite")
})
