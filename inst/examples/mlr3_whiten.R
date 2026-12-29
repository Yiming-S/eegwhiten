# Optional mlr3pipelines operator. Source before constructing a graph.
# op <- PipeOpEEGWhiten$new(columns = c("C3", "Cz", "C4"))
# transformed_train <- op$train(list(train_task))[[1]]
# transformed_test <- op$predict(list(test_task))[[1]]

if (!requireNamespace("mlr3pipelines", quietly = TRUE) ||
    utils::packageVersion("mlr3pipelines") < "0.12.0") {
  stop("The EEG whitening operator requires mlr3pipelines >= 0.12.0 and its dependencies (mlr3, paradox and R6).",
       call. = FALSE)
}

PipeOpEEGWhiten <- R6::R6Class(
  "PipeOpEEGWhiten", inherit = mlr3pipelines::PipeOpTaskPreprocSimple,
  public = list(
    initialize = function(columns, method = "ZCA", lambda = "auto", n_comp = NULL,
                          prefix = "EEGW", id = "eegwhiten") {
      params <- paradox::ps(
        columns = paradox::p_uty(tags = "train"),
        method = paradox::p_fct(c("ZCA", "ZCA-cor", "PCA", "PCA-cor", "SVD", "Cholesky"),
                                tags = "train"),
        lambda = paradox::p_dbl(0, 1, special_vals = list("auto"), tags = "train"),
        n_comp = paradox::p_int(lower = 1L, tags = "train"),
        prefix = paradox::p_uty(tags = "train")
      )
      values <- list(columns = columns, method = method, lambda = lambda, prefix = prefix)
      if (!is.null(n_comp)) values$n_comp <- n_comp
      super$initialize(id = id, param_set = params, param_vals = values,
                       can_subset_cols = FALSE, packages = "eegwhiten")
    }
  ),
  private = list(
    # PipeOpTaskPreprocSimple calls this only during training.
    .get_state = function(task) {
      p <- self$param_set$values
      cols <- p$columns
      if (!is.character(cols) || length(cols) < 2L || anyDuplicated(cols) ||
          !all(cols %in% task$feature_names)) {
        stop("Select at least two distinct numeric features and no targets.")
      }
      stopifnot(is.character(p$prefix), length(p$prefix) == 1L, !is.na(p$prefix))
      X <- as.matrix(task$data(cols = cols))
      model <- eegwhiten::whiten_model(X, method = p$method, lambda = p$lambda,
                                        n_comp = p$n_comp)
      list(model = model, output = paste0(p$prefix, seq_len(model$dim_out)))
    },
    .transform = function(task) {
      if (any(self$state$output %in% task$backend$colnames)) {
        stop("Output name collision. Change prefix.")
      }
      cols <- self$state$model$channel_names
      z <- stats::predict(self$state$model, as.matrix(task$data(cols = cols)))
      colnames(z) <- self$state$output
      task$select(setdiff(task$feature_names, cols))$cbind(as.data.frame(z))
    }
  )
)
