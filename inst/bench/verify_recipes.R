# Run from the repository root with Rscript --vanilla inst/bench/verify_recipes.R
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("inst/examples/recipes_whiten.R")

set.seed(117)
channels <- c("C3", "Cz", "C4")
dat <- data.frame(y = rep(0:1, 50), trial = 1:100, site = factor(rep(c("a", "b"), 50)),
                  C3 = rnorm(100), Cz = rnorm(100), C4 = rnorm(100))
train <- dat[1:80, ]
test <- dat[81:100, ]
test[channels] <- test[channels] + 50

rec <- recipes::recipe(y ~ ., data = train)
step <- step_eegwhiten(rec, tidyselect::all_of(channels), method = "PCA",
                       n_comp = 2, lambda = 0.1)
fitted <- recipes::prep(step, training = train)
scores <- recipes::bake(fitted, new_data = test)
ref <- eegwhiten::whiten_model(as.matrix(train[channels]), method = "PCA",
                               n_comp = 2, lambda = 0.1)
expected <- predict(ref, as.matrix(test[channels]))
out <- c("EEGW1", "EEGW2")
stopifnot(identical(fitted$steps[[1]]$model$center, ref$center),
          !any(channels %in% names(scores)),
          identical(test$y, scores$y), identical(test$trial, scores$trial),
          identical(test$site, scores$site),
          max(abs(as.matrix(scores[out]) - expected)) < 1e-9)

# Other test observations and outcomes cannot influence a single prediction.
single <- recipes::bake(fitted, new_data = test[1, c("site", "C4", "Cz", "C3", "trial")])
stopifnot(max(abs(as.matrix(single[out]) - expected[1, ])) < 1e-9)
empty <- recipes::bake(fitted, new_data = test[0, ])
stopifnot(nrow(empty) == 0L, identical(names(empty), names(scores)))
bad <- step_eegwhiten(rec, C3, Cz, y)
stopifnot(inherits(try(recipes::prep(bad, training = train), silent = TRUE), "try-error"))
collision <- step_eegwhiten(rec, C3, Cz, C4, prefix = "C")
stopifnot(inherits(try(recipes::prep(collision, training = train), silent = TRUE), "try-error"))
message("recipes whitening checks passed")
