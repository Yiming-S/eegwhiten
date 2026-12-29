test_that("analytic tuning agrees with refits and is invariant to units", {
  set.seed(42)
  X <- matrix(rnorm(120 * 8), 120, 8)
  X[, 2] <- 0.95 * X[, 1] + 0.1 * X[, 2]
  tune <- function(x, fast) {
    out <- auto_tune_whitening(x, methods = c("PCA", "ZCA", "SVD"), seed = 1,
                               lambda_grid = list(0, 0.1, "auto", 1),
                               n_comp_grid = 3, fast_tune = fast, top_n = 100)
    expect_equal(nrow(out$failures), 0L)
    r <- out$ranking
    expect_equal(nrow(r), 20L)
    expect_true(all(r$n_success == 5L))
    r$mean_score[order(r$method, r$lambda, r$n_comp)]
  }
  expected <- tune(X, FALSE)
  expect_equal(tune(1e-6 * X, TRUE), expected, tolerance = 1e-8)
  expect_equal(tune(1e-6 * X, FALSE), expected, tolerance = 1e-8)
})

test_that("stratification covers each row once and rejects undersized classes", {
  make_folds <- eegwhiten:::.make_cv_folds
  y <- factor(rep(1:3, c(8, 9, 10)), levels = 1:4)
  folds <- make_folds(length(y), 5L, y, seed = 1)
  expect_identical(sort(unlist(folds, use.names = FALSE)), seq_along(y))
  expect_lte(diff(range(lengths(folds))), 1L)
  expect_true(all(vapply(folds, function(f) length(unique(y[f])) == 3L, logical(1))))
  expect_error(make_folds(10, 5, c(rep(0, 9), 1)), "class")
  expect_error(make_folds(10, 5, c(rep(0, 8), 1, 1)), "class")
  expect_error(make_folds(10, 5, c(rep(0, 9), NA)), "non-missing")
  expect_error(make_folds(10, 2.5), "integer")
})

test_that("explicit fold labels hold out whole sessions and use train-only fits", {
  set.seed(231)
  sessions <- rep(c("s3", "s1", "s2"), c(12, 8, 10))
  X <- matrix(rnorm(90), 30, 3) + rep(c(0, 3, -3), c(12, 8, 10))
  expected <- vapply(unique(sessions), function(id) {
    fit <- whiten_model(X[sessions != id, ], method = "ZCA", lambda = 0.1)
    mean(predict(fit, X[sessions == id, ])^2)
  }, numeric(1))
  for (fast in c(TRUE, FALSE)) {
    t <- auto_tune_whitening(X, fold_id = sessions, methods = "ZCA", lambda_grid = 0.1,
                             fast_tune = fast, score_fn = function(z) mean(z^2))
    expect_equal(t$cv_folds, 3L)
    expect_identical(t$fold_id, sessions)
    expect_equal(t$ranking$mean_score, mean(expected), tolerance = 1e-10)
  }
  expect_error(auto_tune_whitening(X, fold_id = 1:2), "fold_id")
  expect_error(auto_tune_whitening(X, fold_id = rep(1, 30)), "two folds")
  expect_error(auto_tune_whitening(X, fold_id = c(NA, sessions[-1])), "fold_id")
  expect_error(auto_tune_whitening(X, fold_id = c(rep(1, 29), 2)), "training set")
  expect_error(auto_tune_whitening(X, fold_id = 1:30), "two validation rows")
  expect_error(auto_tune_whitening(X, y = sessions, fold_id = sessions), "every class")
})

test_that("partial results never outrank complete candidates and errors are visible", {
  set.seed(19)
  X <- matrix(rnorm(90), 30, 3)
  sessions <- rep(c("A", "B", "C"), c(12, 8, 10))
  score <- function(z) {
    if (ncol(z) == 3L) return(0)
    if (nrow(z) == 8L) stop("missing score")
    100
  }
  for (fast in c(TRUE, FALSE)) {
    out <- auto_tune_whitening(X, fold_id = sessions, methods = "PCA", n_comp_grid = 1,
                               lambda_grid = 0.1, fast_tune = fast, score_fn = score)
    expect_equal(out$ranking$mean_score, 0)
    expect_equal(out$best_model$dim_out, 3L)
    expect_equal(out$failures$fold_id, "B")
    expect_equal(out$failures$n_success, 2L)
    expect_equal(out$failures$error, "missing score")
  }
  expect_error(auto_tune_whitening(X, methods = "PCA", lambda_grid = 0.1,
                                   score_fn = function(z) NA_real_), "finite numeric")
})

test_that("the top ranked model wins a mean accuracy tie", {
  set.seed(20)
  X <- matrix(rnorm(160), 40, 4)
  out <- auto_tune_whitening(X, rep(1:2, 20), methods = "ZCA",
                             lambda_grid = list(0, 0.5), cv_folds = 4, seed = 1)
  expect_equal(out$ranking$mean_score, c(0.6, 0.6))
  expect_lt(out$ranking$sd_score[1], out$ranking$sd_score[2])
  expect_equal(out$best_params$lambda, as.numeric(out$ranking$lambda[1]))
  expect_equal(out$best_model$lambda, 0.5)
})

test_that("roundoff in mean fold accuracy does not override the tie breaker", {
  set.seed(15)
  X <- matrix(rnorm(160), 40, 4)
  for (fast in c(TRUE, FALSE)) {
    out <- auto_tune_whitening(X, rep(1:2, 20), methods = "ZCA",
                               lambda_grid = list(0.5, 0), cv_folds = 4, seed = 1,
                               fast_tune = fast)
    expect_equal(out$ranking$mean_score, c(0.45, 0.45), tolerance = 1e-14)
    expect_lt(out$ranking$sd_score[1], out$ranking$sd_score[2])
    expect_equal(out$best_model$lambda, 0)
  }
})

test_that("covariance scoring penalizes cancelling variance errors and supports legacy", {
  Z <- cbind(c(-1, 1, 0, 0) * sqrt(0.15), c(0, 0, -1, 1) * sqrt(2.85))
  expect_equal(eegwhiten:::.default_whitening_score(Z), -0.9)
  legacy <- eegwhiten:::.tune_score(NULL, Z, NULL, NULL, "legacy", NULL)
  expect_equal(legacy, 0, tolerance = 1e-12)
})

test_that("supervised scoring matches explicit nearest-centroid distances", {
  set.seed(11)
  X <- matrix(rnorm(120), 30, 4)
  V <- matrix(rnorm(80), 20, 4)
  y <- factor(rep(letters[1:3], 10), levels = letters[1:4])
  truth <- rep(c("a", "c"), 10)
  centers <- do.call(rbind, lapply(split(seq_len(30), y, drop = TRUE),
                                   function(i) colMeans(X[i, ])))
  D <- as.matrix(stats::dist(rbind(centers, V)))[4:23, 1:3]
  expected <- mean(rownames(centers)[max.col(-D, ties.method = "first")] == truth)
  expect_equal(eegwhiten:::.default_supervised_score(X, y, V, truth), expected)
})

test_that("large common shifts preserve nearest-center decisions and first-class ties", {
  X <- rbind(c(0, 0), c(0, 2), c(4, 0), c(4, 2))
  V <- rbind(c(3, 1), c(2, 1), c(1, 1))
  y <- c("a", "a", "b", "b")
  truth <- c("b", "a", "a")
  for (shift in c(0, 1e12)) {
    expect_equal(eegwhiten:::.default_supervised_score(X + shift, y, V + shift, truth), 1)
  }
})

test_that("equivalent full-dimensional rotations keep grid order", {
  set.seed(1)
  X <- matrix(rnorm(120 * 8), 120, 8)
  methods <- c("PCA", "ZCA", "SVD")
  for (fast in c(TRUE, FALSE)) {
    out <- auto_tune_whitening(X, methods = methods, lambda_grid = 0.5,
                               seed = 1, fast_tune = fast)
    expect_identical(out$ranking$method, methods)
    expect_identical(out$best_params$method, methods[1])
  }
})

test_that("a singular covariance can be tuned on its positive subspace", {
  set.seed(25)
  X <- matrix(rnorm(120), 40, 3)
  X <- cbind(X, X[, 1])
  for (fast in c(TRUE, FALSE)) {
    out <- auto_tune_whitening(X, methods = "PCA", lambda_grid = 0, n_comp_grid = 2,
                               seed = 2, fast_tune = fast, eig_method = "base")
    expect_equal(out$best_params$n_comp, 2L)
    expect_equal(nrow(out$failures), 5L)
  }
})

test_that("retained variance is measured on each training fold and reported", {
  set.seed(6)
  X <- matrix(rnorm(240), 60, 4)
  ids <- rep(1:3, each = 20)
  expected <- mean(vapply(1:3, function(i) {
    whiten_model(X[ids != i, ], method = "PCA", lambda = 0.1, n_comp = 2)$explained_var
  }, numeric(1)))
  for (fast in c(TRUE, FALSE)) {
    t <- auto_tune_whitening(X, methods = c("PCA", "ZCA"), n_comp_grid = 2,
                             lambda_grid = 0.1, fold_id = ids, fast_tune = fast)
    r <- t$ranking
    expect_equal(r$mean_explained_var[!is.na(r$n_comp)], expected, tolerance = 1e-10)
    expect_equal(r$mean_explained_var[is.na(r$n_comp)], c(1, 1))
    expect_match(report_whitening(t, file = NULL), "mean_explained_var")
  }
})

test_that("custom scorers see distinct component labels and honor fixed-fold seeds", {
  set.seed(74)
  X <- matrix(rnorm(120), 40, 3)
  tune <- function(fast) auto_tune_whitening(
    X, methods = c("PCA", "SVD"), lambda_grid = 0.1, fold_id = rep(1:4, 10),
    fast_tune = fast, seed = 26,
    score_fn = function(z) as.numeric(colnames(z)[1] == "SV1") + runif(1)
  )
  a <- tune(TRUE)
  expect_equal(a$best_params$method, "SVD")
  expect_equal(a$ranking, tune(FALSE)$ranking)
  expect_equal(a$ranking, tune(TRUE)$ranking)
})
