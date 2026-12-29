test_that("a single trimming pass agrees with scalar closed forms", {
  values <- c(a = 1, b = 2, c = 4, d = 256)
  covs <- lapply(values, function(x) x * diag(2))
  for (metric in c("riemann", "logeuclid", "euclid")) {
    fit <- spd_mean(covs, metric, trim = 0.25, return_info = TRUE)
    initial <- if (metric == "euclid") mean(values) else exp(mean(log(values)))
    expected <- if (metric == "euclid") abs(values - initial) else abs(log(values / initial))
    expect_equal(fit$distances, sqrt(2) * expected, tolerance = 1e-10)
    expect_equal(fit$mean, diag(2) * if (metric == "euclid") 7 / 3 else 2)
    expect_identical(fit$kept, 1:3)
    expect_identical(fit$dropped, 4L)
    expect_equal(fit$trim, 0.25)
    expect_equal(spd_mean(covs, metric, trim = 0.25), fit$mean)
    expect_equal(spd_mean(covs, metric), initial * diag(2))
  }
})

test_that("trimming counts whole trials and resolves ties by input position", {
  x <- list(matrix(1), matrix(4))
  for (metric in c("euclid", "logeuclid", "riemann")) {
    tied <- spd_mean(x, metric, trim = 0.5, return_info = TRUE)
    expect_identical(tied$kept, 1L)
    expect_equal(tied$mean, x[[1]])
    expect_equal(spd_mean(rev(x), metric, trim = 0.99), x[[2]])
    small <- spd_mean(x, metric, trim = 0.49, return_info = TRUE)
    expect_identical(small$dropped, integer())
    expect_equal(small$mean, spd_mean(x, metric))
  }
  expect_identical(spd_mean(x, return_info = TRUE)$kept, 1:2)
  expect_identical(tangent_space(x), tangent_space(x, trim = 0))
  expect_null(attr(tangent_space(x), "trimming"))
  expect_null(barycenter_whitener(x)$trimming)
  expect_null(euclidean_alignment(x, input = "cov")$model$trimming)
  for (s in c(1, 1e-12)) {
    pair <- list(s * diag(2), s * 1.01 * diag(2))
    expect_identical(spd_mean(pair, trim = 0.5, return_info = TRUE)$kept, 1L)
  }
  # Multiplication by n can round a whole-trial fraction down.
  x49 <- c(rep(list(diag(2)), 48), list(100 * diag(2)))
  expect_identical(spd_mean(x49, trim = 1 / 49, return_info = TRUE)$dropped, 49L)
  expect_equal(spd_mean(x49, trim = 1 / 49 - 1e-12), spd_mean(x49))
})

test_that("trimmed Riemannian references respect channel order and scale", {
  set.seed(175)
  x <- array(rnorm(8 * 4 * 64), c(8, 4, 64), dimnames = list(NULL, letters[1:4], NULL))
  x[3, 1, ] <- 15 * x[3, 1, ]
  covs <- epoch_covariances(x)
  fit <- spd_mean(covs, trim = 0.125, return_info = TRUE)
  expect_identical(fit$dropped, 3L)
  expect_equal(fit$mean, spd_mean(covs[-3]))
  raw_mean <- spd_mean(covs)
  direct <- vapply(covs, function(C) riemann_distance(raw_mean, C), numeric(1))
  expect_equal(fit$distances, direct)
  covs[[4]] <- covs[[4]][4:1, 4:1]
  volts <- spd_mean(lapply(covs, function(C) 1e-12 * C), trim = 0.125, return_info = TRUE)
  expect_identical(volts$kept, fit$kept)
  expect_equal(volts$distances, direct, tolerance = 1e-8)
  expect_equal(volts$mean * 1e12, fit$mean, tolerance = 1e-8)
})

test_that("alignment and tangent transforms keep excluded trials in the output", {
  base <- rbind(diag(2), -diag(2)) * sqrt(3 / 2)
  raw <- lapply(c(1, 2, 4, 256), function(x) sqrt(x) * base)
  covs <- lapply(raw, stats::cov)
  fit <- spd_mean(covs, trim = 0.25, return_info = TRUE)
  info <- fit[-1]
  train <- tangent_space(covs, trim = 0.25)
  expect_equal(attr(train, "trimming"), info)
  expect_equal(attr(train, "reference"), fit$mean)
  expect_equal(dim(train), c(4L, 3L))
  expect_equal(untangent_space(train), covs)
  held <- tangent_space(covs[4], ref = attr(train, "reference"))
  expect_equal(as.vector(held), train[4, ])
  expect_null(attr(held, "trimming"))

  model <- barycenter_whitener(covs, trim = 0.25)
  expect_equal(model$trimming, info)
  expect_equal(model$W %*% fit$mean %*% t(model$W), diag(2))
  a <- euclidean_alignment(raw, input = "raw", mean_method = "riemann", trim = 0.25)
  b <- euclidean_alignment(covs, input = "cov", mean_method = "riemann", trim = 0.25)
  expect_equal(a$model$trimming, info)
  expect_equal(b$model$trimming, info)
  expect_length(a$aligned, 4)
  expect_equal(lapply(a$aligned, stats::cov), b$aligned)
  expect_equal(b$aligned[[4]], 128 * diag(2))
  expect_equal(predict(b$model, covs[4]), b$aligned[4])
  batch <- whiten_batch(covs, mode = "ea", ea_input = "cov", ea_mean = "riemann",
                        ea_trim = 0.25)
  expect_equal(attr(batch, "model")$trimming, info)
  expect_equal(lapply(batch, function(x) x$Z), b$aligned)
})

test_that("invalid trimming requests fail explicitly", {
  x <- list(diag(2), 2 * diag(2))
  for (bad in list(-0.01, 1, Inf, NA_real_, NULL, c(0, 0.1), "0.2", matrix(0.2))) {
    expect_error(spd_mean(x, trim = bad), "trim")
  }
  expect_error(spd_mean(x, return_info = 1), "return_info")
  expect_error(tangent_space(x, ref = x[[1]], trim = 0.5), "ref")
  expect_error(euclidean_alignment(x, trim = 1), "trim")
  expect_error(barycenter_whitener(x, trim = -1), "trim")
  expect_error(whiten_batch(x, mode = "independent", ea_trim = 0.5), "ea_trim")
})

test_that("short epochs use one regularized Tyler fit per trial", {
  set.seed(176)
  x <- array(rnorm(4 * 8 * 6), c(4, 8, 6), dimnames = list(NULL, letters[1:8], NULL))
  est <- "regularized_tyler"
  covs <- epoch_covariances(x, lambda = 0.4, cov_estimator = est)
  scaled <- epoch_covariances(1e-6 * x, lambda = 0.4, cov_estimator = est)
  for (i in seq_along(covs)) {
    fit <- whiten_model(t(x[i, , ]), cov_estimator = est, lambda = 0.4)
    expect_equal(covs[[i]], fit$cov)
    expect_equal(dimnames(covs[[i]]), list(letters[1:8], letters[1:8]))
    expect_equal(1e12 * scaled[[i]], fit$cov, tolerance = 1e-9)
    expect_true(min(eigen(covs[[i]], symmetric = TRUE)$values) > 0)
  }
  expect_equal(dim(tangent_space(covs, trim = 0.25)), c(4L, 36L))
  expect_error(epoch_covariances(x, cov_estimator = est), "lambda")
  expect_error(epoch_covariances(x, "auto", cov_estimator = est), "lambda")
  expect_error(epoch_covariances(x, 0.4, center = FALSE, cov_estimator = est), "center")
  expect_error(epoch_covariances(x, 0.4, cov_estimator = est, tyler_tol = 0), "tyler_tol")
  expect_error(epoch_covariances(0 * x, 0.4, cov_estimator = est), "total variance")
})
