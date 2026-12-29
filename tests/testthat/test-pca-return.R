test_that("PCA output flags independently select list elements", {
  S <- diag(c(4, 2, 1))
  expect_identical(names(PCA(S)), c("W", "Phi", "Psi"))
  for (w in c(FALSE, TRUE)) {
    for (loadings in c(FALSE, TRUE)) {
      for (decomp in c(FALSE, TRUE)) {
        out <- PCA(S, returnW = w, PhiPsi = loadings, return_decomp = decomp)
        expected <- c(if (w) "W", if (loadings) c("Phi", "Psi"), if (decomp) "decomp")
        if (length(expected)) {
          expect_identical(names(out), expected)
        } else {
          expect_identical(out, list())
        }
      }
    }
  }
})

test_that("one-component PCA preserves axes, loadings and the inverse projection", {
  S <- matrix(c(4, 1, 0, 1, 2, 0.3, 0, 0.3, 1), 3, 3)
  channels <- c("C3", "C4", "Cz")
  dimnames(S) <- list(channels, channels)
  out <- PCA(S, n_comp = 1, return_decomp = TRUE)
  expect_identical(dimnames(out$W), list("PC1", channels))
  for (M in list(out$Phi, out$Psi)) {
    expect_identical(dimnames(M), list(channels, "PC1"))
  }
  for (M in list(out$W, out$Phi, out$Psi)) {
    expect_identical(attr(M, "method"), "PCA")
  }

  dec <- out$decomp
  expect_identical(names(dec), c("U", "D", "inv_tW"))
  expect_identical(dim(dec$U), c(3L, 1L))
  expect_identical(dim(dec$inv_tW), c(1L, 3L))
  expect_equal(dec$D, eigen(S, symmetric = TRUE, only.values = TRUE)$values[1])
  expect_equal(out$Phi, dec$U * sqrt(dec$D), ignore_attr = TRUE)
  expect_equal(out$Psi, out$Phi / sqrt(diag(S)))
  expect_equal(t(out$W) %*% dec$inv_tW, tcrossprod(dec$U), ignore_attr = TRUE)
})
