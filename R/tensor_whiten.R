############################################################
# Tensor wrappers for EEG whitening
############################################################

# Convert [n_trials, n_channels, n_time] -> [n_trials * n_time, n_channels]
.tensor_to_matrix <- function(X_tensor) {
  if (!is.array(X_tensor) || length(dim(X_tensor)) != 3L) {
    stop("X_tensor must be a 3D numeric array with shape [n_trials, n_channels, n_time].")
  }
  if (!is.numeric(X_tensor) || any(!is.finite(X_tensor))) {
    stop("X_tensor must contain only finite numeric values.")
  }

  dims <- dim(X_tensor)
  n_trials <- dims[1]
  n_channels <- dims[2]
  n_time <- dims[3]

  X_perm <- aperm(X_tensor, c(1, 3, 2))
  X_mat <- array(X_perm, dim = c(n_trials * n_time, n_channels))
  colnames(X_mat) <- dimnames(X_tensor)[[2L]]

  list(
    X_mat = X_mat,
    n_trials = n_trials,
    n_channels = n_channels,
    n_time = n_time
  )
}

# Replace only the feature axis. Preserve trial/time labels and axis names.
.restore_tensor <- function(x, template, features) {
  dims <- dim(template)
  out <- aperm(array(x, c(dims[1L], dims[3L], ncol(x))), c(1, 3, 2))
  labels <- dimnames(template)
  if (!is.null(labels) || !is.null(features)) {
    if (is.null(labels)) labels <- vector("list", 3L)
    labels[2L] <- list(features)
    dimnames(out) <- labels
  }
  out
}

#' Fit a whitening model from a 3D EEG tensor
#'
#' Flattens \code{[n_trials, n_channels, n_time]} into
#' \code{[n_trials * n_time, n_channels]} and fits \code{whiten_model()}.
#'
#' @param X_tensor Numeric 3D array \code{[n_trials, n_channels, n_time]}.
#' @param ... Passed to \code{whiten_model()}.
#'
#' @return A \code{whiten_model} object.
#'
#' @seealso \code{\link{predict_tensor}}, \code{\link{unwhiten_tensor}},
#'   \code{\link{whiten_model}}
#'
#' @examples
#' set.seed(1)
#' X_t <- array(rnorm(20 * 6 * 40), dim = c(20, 6, 40))
#' m <- whiten_model_tensor(X_t, method = "ZCA", lambda = 0)
#'
#' @export
whiten_model_tensor <- function(X_tensor, ...) {
  tm <- .tensor_to_matrix(X_tensor)
  whiten_model(tm$X_mat, ...)
}

#' Apply a whitening model to a 3D EEG tensor
#'
#' Named channels on the second axis are matched to the fitted channel
#' order when training names are available. Trial and time names are preserved.
#'
#' @param model A \code{whiten_model} object.
#' @param X_tensor Numeric 3D array \code{[n_trials, n_channels, n_time]}.
#'
#' @return Whitened 3D array \code{[n_trials, n_components, n_time]}.
#'
#' @seealso \code{\link{whiten_model_tensor}}, \code{\link{unwhiten_tensor}}
#'
#' @examples
#' set.seed(1)
#' X_t <- array(rnorm(20 * 6 * 40), dim = c(20, 6, 40))
#' m <- whiten_model_tensor(X_t, method = "ZCA", lambda = 0)
#' Z_t <- predict_tensor(m, X_t)
#' dim(Z_t)
#'
#' @export
predict_tensor <- function(model, X_tensor) {
  if (!inherits(model, "whiten_model")) {
    stop("model must be a 'whiten_model' object.")
  }

  tm <- .tensor_to_matrix(X_tensor)
  if (tm$n_channels != model$dim_in) {
    stop(sprintf("Channel mismatch: model expects %d channels, tensor has %d.", model$dim_in, tm$n_channels))
  }

  Z_mat <- stats::predict(model, tm$X_mat)
  .restore_tensor(Z_mat, X_tensor, colnames(Z_mat))
}

#' Inverse transform a whitened 3D EEG tensor
#'
#' @param model A \code{whiten_model} object.
#' @param Z_tensor Numeric 3D array \code{[n_trials, n_components, n_time]}.
#'
#' @return Reconstructed 3D array \code{[n_trials, n_channels, n_time]}.
#'
#' @details The deprecated argument order \code{unwhiten_tensor(Z_tensor, model)}
#'   is still accepted (with a warning) for backward compatibility.
#'
#' @family inverse transforms
#' @seealso \code{\link{whiten_model_tensor}}, \code{\link{predict_tensor}},
#'   \code{\link{unwhiten}}
#'
#' @examples
#' set.seed(1)
#' X_t <- array(rnorm(20 * 6 * 40), dim = c(20, 6, 40))
#' m <- whiten_model_tensor(X_t, method = "ZCA", lambda = 0)
#' Z_t <- predict_tensor(m, X_t)
#' X_rec <- unwhiten_tensor(m, Z_t)
#'
#' @export
unwhiten_tensor <- function(model, Z_tensor) {
  io <- .order_model_first(model, Z_tensor, "whiten_model", "unwhiten_tensor")
  model <- io$model
  Z_tensor <- io$data
  if (!is.array(Z_tensor) || length(dim(Z_tensor)) != 3L) {
    stop("Z_tensor must be a 3D numeric array with shape [n_trials, n_components, n_time].")
  }
  if (!is.numeric(Z_tensor) || any(!is.finite(Z_tensor))) {
    stop("Z_tensor must contain only finite numeric values.")
  }

  dims <- dim(Z_tensor)
  n_comp <- dims[2]
  if (n_comp != model$dim_out) {
    stop(sprintf("Component mismatch: model expects %d components, tensor has %d.", model$dim_out, n_comp))
  }

  X_mat <- unwhiten_fast(model, .tensor_to_matrix(Z_tensor)$X_mat)
  .restore_tensor(X_mat, Z_tensor, .model_channel_names(model))
}
