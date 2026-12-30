test_that("centered empirical fits and updates resist large channel offsets", {
  set.seed(31)
  X <- matrix(rnorm(3000), 1000, 3) + 2e7
  colnames(X) <- c("C3", "C4", "Cz")
  fit <- function(X) whiten_model(X, method = "ZCA", lambda = 0)
  batch <- fit(X)
  online <- whiten_model_update(fit(X[1:500, ]), X[501:1000, 3:1])
  for (m in list(batch, online)) {
    expect_lt(max(abs(m$cov - cov(X))), 1e-8)
    expect_lt(max(abs(cov(predict(m, X)) - diag(3))), 1e-8)
    expect_equal(m$stat_scatter, m$cov * (nrow(X) - 1L), tolerance = 1e-12)
  }
})

test_that("weighted block merges agree with explicit per-row forgetting", {
  set.seed(909)
  X <- matrix(rnorm(240), 80, 3)
  X[, 1] <- X[, 1] + 1e7
  X[, 2] <- X[, 2] - 2e7
  X[40:80, 3] <- X[40:80, 3] + 5
  w <- runif(80)
  w[c(4, 50)] <- 0
  effective <- w * c(rep(0.8 * 0.6, 39), 0.6, rep(1, 40))
  fit <- function(rows, weights) {
    whiten_model(X[rows, ], method = "ZCA", lambda = 0, sample_weight = weights)
  }
  m <- fit(1:39, w[1:39])
  m <- whiten_model_update(m, X[40, , drop = FALSE], w[40], decay = 0.8)
  m <- whiten_model_update(m, X[41:80, ], w[41:80], decay = 0.6)
  ref <- stats::cov.wt(X, wt = effective)
  for (result in list(m, fit(1:80, effective))) {
    expect_lt(max(abs(result$cov - ref$cov)), 1e-7)
    expect_lt(max(abs(result$center - ref$center)), 1e-7)
    expect_equal(result$stat_sum_w2, sum(effective^2))
  }
})

test_that("legacy raw moments migrate once and uncentered fits keep their definition", {
  set.seed(33)
  X <- matrix(rnorm(300), 100, 3) + 2
  w <- runif(100)
  for (center in c(TRUE, FALSE)) {
    m <- whiten_model(X[1:50, ], center = center, method = "PCA", n_comp = 2,
                      sample_weight = w[1:50], lambda = 0.2)
    m$stat_scatter <- NULL
    attr(m, "eegwhiten_schema") <- NULL
    m$stat_sum_xx <- crossprod(X[1:50, ], X[1:50, ] * w[1:50])
    m <- whiten_model_update(m, X[51:100, ], sample_weight = w[51:100])
    ref <- stats::cov.wt(X, wt = w, center = center)$cov
    expect_equal(unname(m$cov), 0.8 * ref + diag(0.2 * mean(diag(ref)), 3),
                 tolerance = 1e-12)
    expect_equal(unname(m$stat_sum_xx), crossprod(X, X * w), tolerance = 1e-12)
    expect_identical(is.null(m$stat_scatter), !center)
    expect_null(rownames(m$sign_basis))
  }
})
