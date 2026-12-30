test_that("a tuning seed covers folds and scoring, then restores the caller's stream", {
  withr::local_preserve_seed()
  set.seed(81)
  X <- matrix(rnorm(90), 30, 3)
  tune <- function(fold_id = NULL, seed = 21) {
    auto_tune_whitening(X, methods = "PCA", lambda_grid = 0.1, cv_folds = 3,
                        seed = seed, fold_id = fold_id, score_fn = function(z) runif(1))
  }
  before <- .Random.seed
  random <- tune()
  expect_identical(.Random.seed, before)
  expected <- withr::with_seed(21, {
    ids <- integer(nrow(X))
    ids[sample.int(nrow(X))] <- rep(1:3, length.out = nrow(X))
    list(fold_id = ids, score = mean(runif(3)))
  })
  expect_identical(random$fold_id, expected$fold_id)
  expect_equal(random$ranking$mean_score, expected$score)

  # A fixed split consumes no draws before the stochastic scorer runs.
  fixed <- tune(random$fold_id)
  expect_identical(.Random.seed, before)
  expect_equal(fixed$ranking$mean_score, withr::with_seed(21, mean(runif(3))))
  next_score <- withr::with_preserve_seed(mean(runif(3)))
  unseeded <- tune(random$fold_id, seed = NULL)
  expect_false(identical(.Random.seed, before))
  expect_equal(unseeded$ranking$mean_score, next_score)

  before <- .Random.seed
  invisible(eegwhiten:::.make_cv_folds(nrow(X), k = 3, seed = 5))
  expect_identical(.Random.seed, before)
  invisible(auto_tune_whitening(X, methods = "PCA", lambda_grid = 0.1, cv_folds = 3))
  expect_false(identical(.Random.seed, before))
})

test_that("seeded tuning restores the RNG after errors and leaves no new seed", {
  withr::local_preserve_seed()
  set.seed(12)
  X <- matrix(rnorm(90), 30, 3)
  tune <- function(score = NULL) {
    auto_tune_whitening(X, methods = "ZCA", cv_folds = 3, lambda_grid = 0.1,
                        seed = 8, score_fn = score)
  }
  fail <- function(z) {
    runif(1)
    stop("failed scorer")
  }
  before <- .Random.seed
  expect_error(tune(fail), "failed scorer")
  expect_identical(.Random.seed, before)

  # Simulate a fresh session. The test restores the outer state on exit.
  rm(".Random.seed", envir = globalenv())
  invisible(tune())
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  expect_error(tune(fail), "failed scorer")
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("base and full automatic decompositions never probe RSpectra", {
  # Use private function copies so the checks also work when RSpectra is
  # installed and already loaded by another test.
  checks <- 0L
  without_rspectra <- function(fun) {
    env <- new.env(parent = environment(fun))
    env$requireNamespace <- function(package, quietly) {
      if (package != "RSpectra") stop("Unexpected package check")
      checks <<- checks + 1L
      FALSE
    }
    environment(fun) <- env
    fun
  }
  solve_spd <- without_rspectra(eegwhiten:::.eigen_spd)
  tune <- without_rspectra(eegwhiten::auto_tune_whitening)
  S <- diag(1:4)
  expect_equal(solve_spd(S, method = "base", k = 2)$values, 4:3)
  expect_equal(solve_spd(S, method = "auto")$values, 4:1)
  X <- withr::with_seed(18, matrix(rnorm(90), 30, 3))
  for (method in c("base", "auto")) {
    invisible(tune(X, methods = "PCA", lambda_grid = 0.1, cv_folds = 3,
                   seed = 12, eig_method = method))
  }
  expect_identical(checks, 0L)
  expect_equal(solve_spd(S, method = "auto", k = 2)$values, 4:3)
  expect_identical(checks, 0L)
  expect_equal(solve_spd(diag(1:64), method = "auto", k = 4)$values, 64:61)
  expect_identical(checks, 1L)
  expect_error(solve_spd(S, method = "rspectra"), "requires package 'RSpectra'")
  expect_error(solve_spd(S, method = "rspectra", k = 2), "requires package 'RSpectra'")
})
