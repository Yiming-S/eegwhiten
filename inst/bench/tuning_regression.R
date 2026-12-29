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
