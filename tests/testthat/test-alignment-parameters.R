test_that("EA detects symmetric inputs independently of channel label placement", {
  labels <- c("C3", "C4")
  A <- diag(c(4, 1))
  B <- diag(c(1, 9))
  colnames(A) <- rownames(B) <- labels
  fit <- euclidean_alignment(list(A, B), mean_method = "euclid")
  expect_identical(fit$input_type, "cov")
  expect_equal(unname(fit$reference_cov), diag(c(2.5, 5)))
  expect_identical(dimnames(fit$W), list(labels, labels))

  rownames(A) <- labels
  C <- A[2:1, ]
  expect_equal(euclidean_alignment(list(C))$reference_cov, A)
  expect_equal(euclidean_alignment(list(A, C[, 2:1]))$reference_cov, A)
  raw <- euclidean_alignment(list(1e-12 * unname(C)), center = FALSE)
  expect_identical(raw$input_type, "raw")
  colnames(B) <- c("C3", "Fz")
  expect_error(euclidean_alignment(list(A, B)), "channel names")
})

test_that("EA and recenter distinguish omission, explicit zero and invalid lambda", {
  X <- cbind(C3 = 1:6, C4 = c(2, 3, 1, 7, 4, 8))
  for (mode in c("ea", "recenter")) {
    unshrunk <- whiten_batch(list(X), mode = mode)[[1]]
    expect_equal(unshrunk$lambda, 0)
    expect_equal(unshrunk$Z, whiten_batch(list(X), mode = mode, lambda = 0)[[1]]$Z)
    for (bad in list("unknown", "AUTO", NA_character_, NA_real_, NaN, Inf,
                     -0.01, 1.1, NULL, c(0, 1), matrix(0.5))) {
      expect_error(whiten_batch(list(X), mode = mode, lambda = bad), "lambda")
    }
    out <- whiten_batch(list(X), mode = mode, lambda = 1, shrink_target = "diagonal")[[1]]
    expect_equal(unname(out$W), diag(1 / sqrt(diag(cov(X)))))
    expect_equal(out$lambda, 1)
    expect_identical(out$shrink_target, "diagonal")
    expect_identical(out$lambda_method, NA_character_)
  }
})

test_that("automatic alignment shrinkage is estimated separately on raw samples", {
  X <- cbind(C3 = 1:8, C4 = c(1, 7, 9, 12, 14, 20, 24, 25))
  Y <- cbind(C3 = c(-2, 1, -1, 0, 2), C4 = c(1, 2, 2, 1, 3))
  for (center in c(TRUE, FALSE)) {
    for (method in c("oas", "lw", "ss")) {
      target <- if (method == "ss") "diagonal" else "identity"
      opts <- list(center = center, lambda = "auto", shrink_target = target,
                   lambda_method = if (method == "ss") "oas" else method)
      expected <- lapply(list(X, Y), function(x) {
        do.call(whiten_model, c(list(X = x, method = "ZCA"), opts))
      })
      inputs <- list(X, Y[, 2:1])
      rec <- do.call(whiten_batch, c(list(inputs, mode = "recenter"), opts))
      ea <- do.call(whiten_batch, c(list(inputs, mode = "ea", ea_mean = "euclid"), opts))
      expect_equal(attr(ea, "model")$reference_cov,
                   (expected[[1]]$cov + expected[[2]]$cov) / 2)
      for (i in 1:2) {
        for (fit in list(rec[[i]], ea[[i]])) {
          expect_equal(fit$lambda, expected[[i]]$lambda)
          expect_identical(fit$lambda_method, method)
          expect_identical(fit$shrink_target, target)
        }
        expect_equal(predict(ea[[i]]$model, inputs[[i]]), ea[[i]]$Z)
        expect_equal(inverse_ea(ea[[i]]$model, ea[[i]]$Z, ea[[i]]$center),
                     list(X, Y)[[i]])
      }
      scaled <- do.call(whiten_batch, c(list(list(X * 1e-6), mode = "recenter"), opts))
      expect_equal(scaled[[1]]$Z, rec[[1]]$Z)
    }
  }
})

test_that("numeric shrinkage regularizes the EA reference and preserves the original input", {
  X <- cbind(C3 = 1:6, C4 = 2 * (1:6))
  C <- cov(X)
  expected <- 0.75 * C + 0.25 * diag(mean(diag(C)), 2)
  ea <- whiten_batch(list(C), mode = "ea", lambda = 0.25)[[1]]
  expect_equal(ea$model$reference_cov, expected)
  expect_equal(ea$lambda, 0.25)
  expect_equal(ea$Z, t(ea$W) %*% C %*% ea$W)
  expect_equal(predict(ea$model, C[2:1, 2:1]), ea$Z)
  expect_equal(inverse_ea(ea$model, ea$Z), C)
  raw <- euclidean_alignment(list(X), input = "raw", lambda = 0.25)
  expect_equal(raw$covariances[[1]], expected)
  expect_equal(cov(raw$aligned[[1]]), ea$Z)
  expect_equal(recenter(X, reference = C, lambda = 0.25)$reference_cov, expected)
  for (method in c("oas", "lw")) {
    expect_error(whiten_batch(list(C), mode = "ea", lambda = "auto",
                              lambda_method = method), "raw")
  }
  expect_error(recenter(X, reference = C, lambda = "auto"), "reference")
  invalid <- diag(c(-1, 3))
  expect_error(euclidean_alignment(list(invalid), lambda = 1), "positive semidefinite")
  expect_error(predict(ea$model, invalid), "positive semidefinite")
  expect_error(recenter(X, reference = invalid, lambda = 1), "positive semidefinite")
})

test_that("EA raw prediction never silently centers a single row to zero", {
  X <- cbind(C3 = 1:5, C4 = c(4, 3, 2, 5, 1))
  x <- X[1, , drop = FALSE]
  centered <- euclidean_alignment(list(X))
  expect_error(predict(centered$model, x), "at least 2 rows")
  expect_error(predict(centered$model, list(X, x)), "at least 2 rows")
  raw <- euclidean_alignment(list(X), center = FALSE)
  expect_equal(predict(raw$model, x), x %*% raw$W)
  expect_equal(predict(barycenter_whitener(list(cov(X))), x), x %*% centered$W)
})

test_that("automatic alignment handles short epochs, single channels and zero variance", {
  short <- matrix(1:4, 2, 2)
  for (mode in c("ea", "recenter")) {
    fit <- whiten_batch(list(short), mode = mode, lambda = "auto", lambda_method = "oas")
    expect_equal(fit[[1]]$lambda, 1)
    expect_true(all(is.finite(fit[[1]]$Z)))
    # The two centered rows differ only in sign. Their outer products
    # coincide, so LW returns zero and the covariance stays singular.
    expect_error(whiten_batch(list(short), mode = mode, lambda = "auto",
                              lambda_method = "lw"), "positive-definite")
    for (method in c("oas", "lw")) {
      fit <- whiten_batch(list(matrix(1:4)), mode = mode,
                          lambda = "auto", lambda_method = method)
      expect_equal(fit[[1]]$lambda, 0)
      expect_equal(var(fit[[1]]$Z[, 1]), 1)
      expect_error(whiten_batch(list(matrix(1, 4, 2)), mode = mode, lambda = "auto",
                                lambda_method = method), "positive-definite")
    }
  }
})

test_that("EA retains named intensities and reads legacy models without shrinkage fields", {
  inputs <- list(first = diag(c(1, 3)), second = diag(c(2, 4)))
  fit <- euclidean_alignment(inputs, input = "cov", lambda = 0.4)
  expect_equal(fit$model$lambda, c(first = 0.4, second = 0.4))
  expect_equal(predict(fit$model, inputs), fit$aligned)
  expect_equal(inverse_ea(fit$model, fit$aligned), inputs)
  old <- euclidean_alignment(inputs, input = "cov")
  old$model[c("lambda", "lambda_method", "shrink_target")] <- NULL
  expect_equal(predict(old$model, inputs), old$aligned)
  expect_equal(inverse_ea(old$model, old$aligned), inputs)
})
