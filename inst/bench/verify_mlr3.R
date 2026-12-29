# Run from the repository root with Rscript --vanilla inst/bench/verify_mlr3.R
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("inst/examples/mlr3_whiten.R")

set.seed(117)
channels <- c("C3", "Cz", "C4")
dat <- data.frame(y = factor(rep(0:1, 50)), trial = 1:100,
                  site = factor(rep(c("a", "b"), 50)),
                  C3 = rnorm(100), Cz = rnorm(100), C4 = rnorm(100))
dat[81:100, channels] <- dat[81:100, channels] + 50
task <- mlr3::TaskClassif$new("eeg", backend = dat, target = "y")
train <- task$clone(deep = TRUE)$filter(1:80)
test <- task$clone(deep = TRUE)$filter(81:100)
op <- PipeOpEEGWhiten$new(channels, method = "PCA", n_comp = 2, lambda = 0.1)
trained <- op$train(list(train))[[1]]
scores <- op$predict(list(test))[[1]]
ref <- eegwhiten::whiten_model(as.matrix(dat[1:80, channels]), method = "PCA",
                               n_comp = 2, lambda = 0.1)
expected <- predict(ref, as.matrix(dat[81:100, channels]))
out <- c("EEGW1", "EEGW2")
stopifnot(identical(op$state$model$center, ref$center),
          setequal(scores$feature_names, c(out, "trial", "site")),
          identical(trained$truth(), train$truth()),
          identical(scores$truth(), test$truth()),
          identical(scores$row_ids, test$row_ids),
          identical(scores$data()$site, test$data()$site),
          identical(scores$data()$trial, test$data()$trial),
          max(abs(as.matrix(scores$data(cols = out)) - expected)) < 1e-9)

# The same row must score identically when it is the only test observation.
single <- op$predict(list(test$clone(deep = TRUE)$filter(81L)))[[1]]
stopifnot(max(abs(as.matrix(single$data(cols = out)) - expected[1, ])) < 1e-9)
bad <- PipeOpEEGWhiten$new(c("C3", "Cz", "y"))
stopifnot(inherits(try(bad$train(list(train)), silent = TRUE), "try-error"))
collision <- PipeOpEEGWhiten$new(channels, prefix = "C")
stopifnot(inherits(try(collision$train(list(train)), silent = TRUE), "try-error"))
message("mlr3pipelines whitening checks passed")
