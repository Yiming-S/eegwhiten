# Optional recipes step. Source this file in each R session using the recipe.
# rec <- recipes::recipe(y ~ ., data = train)
# rec <- step_eegwhiten(rec, C3, Cz, C4, method = "PCA", n_comp = 2)
# fitted <- recipes::prep(rec, training = train)
# scores <- recipes::bake(fitted, new_data = test)

if (!requireNamespace("recipes", quietly = TRUE) ||
    utils::packageVersion("recipes") < "1.1.0") {
  stop("The EEG whitening step requires recipes >= 1.1.0 and its dependency rlang.",
       call. = FALSE)
}

step_eegwhiten <- function(recipe, ..., method = "ZCA", lambda = "auto",
                           n_comp = NULL, prefix = "EEGW",
                           id = recipes::rand_id("eegwhiten")) {
  stopifnot(is.character(prefix), length(prefix) == 1L, !is.na(prefix))
  recipes::add_step(recipe, recipes::step(
    subclass = "eegwhiten", terms = rlang::enquos(...), role = "predictor",
    trained = FALSE, method = method, lambda = lambda, n_comp = n_comp,
    prefix = prefix, columns = NULL, model = NULL, skip = FALSE, id = id
  ))
}

prep.step_eegwhiten <- function(x, training, info = NULL, ...) {
  cols <- unname(recipes::recipes_eval_select(x$terms, training, info))
  predictors <- info$variable[info$role == "predictor"]
  if (length(cols) < 2L || !all(cols %in% predictors) ||
      any(cols %in% info$variable[info$role == "outcome"]) ||
      !all(vapply(training[cols], is.numeric, logical(1)))) {
    stop("Select at least two numeric predictors and no outcomes.")
  }
  x$columns <- cols
  x$model <- eegwhiten::whiten_model(as.matrix(training[cols]), method = x$method,
                                     lambda = x$lambda, n_comp = x$n_comp)
  x$trained <- TRUE
  x
}

bake.step_eegwhiten <- function(object, new_data, ...) {
  recipes::check_new_data(object$columns, object, new_data)
  X <- as.matrix(new_data[object$columns])
  # A zero-row tibble can yield a logical matrix when probing the output schema.
  if (!nrow(X)) storage.mode(X) <- "double"
  z <- stats::predict(object$model, X)
  out <- paste0(object$prefix, seq_len(ncol(z)))
  if (any(out %in% names(new_data))) stop("Output name collision. Change prefix.")
  new_data[object$columns] <- NULL
  new_data[out] <- as.data.frame(z)
  new_data
}

print.step_eegwhiten <- function(x, ...) {
  recipes::print_step(x$columns, x$terms, x$trained, "EEG whitening")
  invisible(x)
}
