read_adapter <- function(name, env = new.env(parent = baseenv())) {
  path <- system.file("examples", paste0(name, "_whiten.R"),
                      package = "eegwhiten", mustWork = TRUE)
  sys.source(path, envir = env)
  env
}

test_that("adapter scripts explain missing optional dependencies", {
  env <- new.env(parent = baseenv())
  env$requireNamespace <- function(...) FALSE
  expect_error(read_adapter("recipes", env), "requires recipes")
  expect_error(read_adapter("mlr3", env), "requires mlr3pipelines")
})

adapter_data <- function() {
  dat <- withr::with_seed(117, data.frame(
    y = factor(rep(0:1, 10)), trial = 1:20, site = factor(rep(c("a", "b"), 10)),
    C3 = rnorm(20), Cz = rnorm(20), C4 = rnorm(20)
  ))
  # Make accidental refitting or centering on held-out rows detectable.
  dat[17:20, c("C3", "Cz", "C4")] <- dat[17:20, c("C3", "Cz", "C4")] + 50
  dat
}

expect_adapter_scores <- function(scores, dat, rows) {
  channels <- c("C3", "Cz", "C4")
  model <- whiten_model(as.matrix(dat[1:16, channels]), method = "PCA",
                        n_comp = 2, lambda = 0.1)
  expected <- predict(model, as.matrix(dat[rows, channels]))
  expect_setequal(names(scores), c("y", "trial", "site", "EEGW1", "EEGW2"))
  for (col in c("y", "trial", "site")) expect_identical(scores[[col]], dat[[col]][rows])
  expect_equal(scores$EEGW1, unname(expected[, 1]), tolerance = 1e-9)
  expect_equal(scores$EEGW2, unname(expected[, 2]), tolerance = 1e-9)
}

test_that("recipes fits on training predictors and bakes without outcomes", {
  skip_if_not_installed("recipes", "1.1.0")
  step <- read_adapter("recipes")
  # recipes dispatches inside its own namespace. Mirror source() for this
  # test only, restoring any pre-existing methods on exit.
  rlang::local_bindings(prep.step_eegwhiten = step$prep.step_eegwhiten,
                        bake.step_eegwhiten = step$bake.step_eegwhiten,
                        .env = globalenv())
  dat <- adapter_data()
  train <- dat[1:16, ]
  rec <- recipes::recipe(y ~ ., data = train)
  spec <- step$step_eegwhiten(rec, C3, Cz, C4, method = "PCA", n_comp = 2, lambda = 0.1)
  fit <- recipes::prep(spec, training = train)
  scores <- recipes::bake(fit, new_data = dat[17:20, ])
  expect_adapter_scores(scores, dat, 17:20)
  single <- recipes::bake(fit, new_data = dat[17, c("C4", "Cz", "C3", "trial", "site")])
  expect_equal(single$EEGW1, scores$EEGW1[1])
  expect_identical(names(recipes::bake(fit, new_data = dat[0, ])), names(scores))
  bad <- step$step_eegwhiten(rec, C3, Cz, y)
  expect_error(recipes::prep(bad, training = train), "no outcomes")
  clash <- step$step_eegwhiten(rec, C3, Cz, C4, prefix = "C")
  expect_error(recipes::prep(clash, training = train), "Output name collision")
})

test_that("mlr3 trains on the task's active rows and preserves held-out row IDs", {
  skip_if_not_installed("mlr3pipelines", "0.12.0")
  op <- read_adapter("mlr3")$PipeOpEEGWhiten
  dat <- adapter_data()
  task <- mlr3::TaskClassif$new("eeg", backend = dat, target = "y")
  train <- task$clone(deep = TRUE)$filter(1:16)
  test <- task$clone(deep = TRUE)$filter(17:20)
  channels <- c("C3", "Cz", "C4")
  fit <- op$new(channels, method = "PCA", n_comp = 2, lambda = 0.1)
  trained <- fit$train(list(train))[[1]]
  scores <- fit$predict(list(test))[[1]]
  expect_adapter_scores(trained$data(), dat, 1:16)
  expect_adapter_scores(scores$data(), dat, 17:20)
  expect_identical(scores$row_ids, test$row_ids)
  expect_error(op$new(c("C3", "Cz", "y"))$train(list(train)), "no targets")
  expect_error(op$new(channels, prefix = "C")$train(list(train)), "Output name collision")
})
