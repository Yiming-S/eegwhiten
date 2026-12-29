batch_example <- function() {
  cbind(C3 = 1:6, C4 = c(2, 3, 1, 7, 4, 8))
}

test_that("batch worker counts must be positive representable integers", {
  X <- batch_example()
  for (cores in list(0, -1, 1.5, Inf, NaN, NA_integer_, TRUE, "2", NULL,
                     c(1, 2), matrix(2), .Machine$integer.max + 1)) {
    expect_error(whiten_batch(list(X), n_cores = cores), "n_cores")
  }
  expect_silent(whiten_batch(list(X), n_cores = 1))
})

test_that("batch errors identify the failing input and preserve its message", {
  X <- batch_example()
  bad <- X
  bad[2, 2] <- NA_real_
  inputs <- list(a = X, b = X, c = bad, d = X, e = X)
  for (mode in c("independent", "shared_model", "recenter")) {
    expect_error(suppressWarnings(whiten_batch(inputs, mode = mode)),
                 "X_list[[3]]: X must contain only finite values.", fixed = TRUE)
  }
  expect_error(whiten_batch(inputs, mode = "ea"),
               "X_list[[3]]: All elements in X_list must be finite numeric matrices.",
               fixed = TRUE)
  expect_error(whiten_batch(list(bad, X), mode = "shared_model"),
               "X_list[[1]]: X must contain only finite values.", fixed = TRUE)
  expect_error(whiten_batch(list(X, X), mode = "shared_model",
                            sample_weight = list(NULL, c(-1, rep(1, 5)))),
               "X_list[[2]]: sample_weight must be non-negative.", fixed = TRUE)
})

test_that("a bad input does not implicate other jobs on the same worker", {
  skip_if(.Platform$OS.type != "unix")
  X <- batch_example()
  wrong <- X
  colnames(wrong)[1L] <- "Cz"
  singular <- cbind(C3 = 1:6, C4 = 1:6)
  # With two workers, inputs 1, 3 and 5 share a process. Failing input 3
  # must not turn inputs 1 and 5 into try-error objects.
  for (mode in c("independent", "shared_model", "recenter")) {
    bad <- if (mode == "shared_model") wrong else singular
    inputs <- list(X, X, bad, X, X)
    run <- function(parallel) {
      tryCatch(suppressWarnings(whiten_batch(inputs, mode = mode, method = "ZCA",
                                              lambda = 0, parallel = parallel, n_cores = 2)),
               error = conditionMessage)
    }
    serial <- run(FALSE)
    expect_match(serial, "X_list[[3]]", fixed = TRUE)
    expect_match(serial, if (mode == "shared_model") "channel names" else "positive-definite")
    expect_identical(run(TRUE), serial)
  }
})

test_that("parallel batches select the first error in input order", {
  skip_if(.Platform$OS.type != "unix")
  X <- batch_example()
  bad <- X
  bad[1, 1] <- Inf
  expect_error(whiten_batch(list(X, bad, "not a matrix", X), mode = "recenter",
                            parallel = TRUE, n_cores = 2),
               "X_list[[2]]: X must contain only finite values.", fixed = TRUE)
})

test_that("successful batches retain list names, order and mode-specific models", {
  X <- batch_example()
  inputs <- list(train = X, later = X + 1)
  for (mode in c("independent", "shared_model", "recenter", "ea")) {
    out <- suppressWarnings(whiten_batch(inputs, mode = mode, lambda = 0.1))
    expect_identical(names(out), names(inputs))
    expect_length(out, 2L)
    if (mode == "recenter") {
      expect_null(out[[1]]$model)
    } else {
      expect_s3_class(out[[1]]$model, if (mode == "ea") "ea_model" else "whiten_model")
    }
    if (mode %in% c("shared_model", "ea")) {
      expect_identical(attr(out, "model"), out[[2]]$model)
      expect_equal(out[[2]]$Z, predict(attr(out, "model"), inputs[[2]]))
    }
  }
})
