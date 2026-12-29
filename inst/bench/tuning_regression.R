#!/usr/bin/env Rscript
# Benchmark the installed package. Use R_LIBS to select a checkout installed
# in a separate library. The reference compares each sample to each centroid.
suppressPackageStartupMessages(library(eegwhiten))
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1L]] else "tuning-metrics.csv"
set.seed(19)
X <- rbind(matrix(rnorm(8000 * 16), 8000, 16), matrix(rnorm(2000 * 16), 2000, 16))
y <- rep(1:2, 5000)
tune <- function(score = NULL) {
  auto_tune_whitening(X, y, methods = c("PCA", "ZCA"),
                      lambda_grid = list(.05, .1), cv_folds = 5,
                      seed = 17, score_fn = score)
}
reference <- function(train, yt, valid, yv) {
  labels <- sort(unique(yt))
  D <- vapply(labels, function(label) {
    center <- colMeans(train[yt == label, , drop = FALSE])
    rowSums(sweep(valid, 2, center, "-")^2)
  }, numeric(nrow(valid)))
  mean(labels[max.col(-D, ties.method = "first")] == yv)
}
warm <- tune()
expected <- tune(reference)
stopifnot(identical(warm$ranking, expected$ranking),
          identical(warm$best_params, expected$best_params))
times <- replicate(5, {
  elapsed <- system.time(result <- tune())[["elapsed"]]
  stopifnot(identical(result$ranking, expected$ranking))
  elapsed
})
metrics <- data.frame(run = seq_along(times), elapsed_ms = times * 1000,
                      n = nrow(X), p = ncol(X), folds = 5, candidates = 4,
                      method = warm$best_params$method, lambda = warm$best_params$lambda,
                      accuracy = warm$ranking$mean_score[1])
if (!dir.exists(dirname(output))) dir.create(dirname(output), recursive = TRUE)
write.csv(metrics, output, row.names = FALSE)
print(warm$ranking)
cat("Median elapsed (ms)", median(metrics$elapsed_ms), "\n")

# Compare the default six-method grid to independent per-method refits.
# Check the scores before timing. Timings are observations, not CI thresholds.
set.seed(42)
grid_x <- matrix(rnorm(300 * 16), 300, 16) %*% chol(toeplitz(.65^(0:15)))
grid <- function(fast = TRUE) auto_tune_whitening(grid_x, seed = 11, fast_tune = fast)
fast <- grid()
full <- grid(FALSE)
stopifnot(identical(fast$best_params, full$best_params),
          isTRUE(all.equal(fast$ranking, full$ranking, tolerance = 1e-9)),
          isTRUE(all.equal(fast$distinct_ranking, full$distinct_ranking, tolerance = 1e-9)),
          nrow(fast$distinct_ranking) == 4L)
time_grid <- function(fast, reps) {
  gc()
  start <- proc.time()[["elapsed"]]
  for (i in seq_len(reps)) grid(fast)
  1000 * (proc.time()[["elapsed"]] - start) / reps
}
grid_times <- data.frame(run = 1:9, fast_ms = replicate(9, time_grid(TRUE, 10L)),
                         refit_ms = replicate(9, time_grid(FALSE, 2L)))
print(vapply(grid_times[-1L], median, numeric(1)))
write.csv(grid_times, file.path(dirname(output), "grid-metrics.csv"), row.names = FALSE)

# White noise has no preferred direction. Record the distribution of retained
# widths under the two dimension policies on the same simulated datasets.
width <- function(i, policy) {
  set.seed(i)
  x <- matrix(rnorm(240 * 16), 240, 16)
  auto_tune_whitening(x, methods = "PCA", n_comp_grid = c(1, 2, 4, 8),
                      seed = 1000 + i, dimension_policy = policy)$best_model$dim_out
}
widths <- data.frame(seed = 1:100, full = vapply(1:100, width, numeric(1), "full"),
                     retained = vapply(1:100, width, numeric(1), "retained"))
print(table(widths$full, widths$retained))
write.csv(widths, file.path(dirname(output), "width-metrics.csv"), row.names = FALSE)
