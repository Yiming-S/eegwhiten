#' Fit a reusable tangent-space map for covariance matrices
#'
#' Estimate the reference on training covariances and keep its square root,
#' inverse square root and feature order. Reuse the same coordinates for
#' held-out trials and for reconstruction after subsetting feature rows.
#'
#' @inheritParams tangent_space
#' @param mean_method Geometry for the training mean. See \code{\link{spd_mean}}.
#' @param trim Fraction of training covariances excluded when estimating
#'   the reference. See \code{\link{spd_mean}} for the trimming rule.
#' @param object,model,x A fitted \code{tangent_model}.
#' @param newdata One positive-definite covariance matrix, a list of such
#'   matrices or an array \code{[n, p, p]}. Named axes are matched to the
#'   training channels. When either side lacks names, supply every matrix
#'   in training order.
#' @param V A matrix of tangent features or a single feature vector. Keep
#'   columns in their original order. An attached reference or convention
#'   must match the fitted model.
#' @param ... Unused.
#'
#' @details Fit a separate map inside each training fold. To use an existing
#'   reference, pass it as a single matrix with \code{mean_method = "euclid"}.
#'   The model stores the upper-triangle convention, so
#'   \code{inverse_tangent()} also works when row selection removes the
#'   attributes ordinarily used by \code{\link{untangent_space}}. If no
#'   metadata remains, the caller must use the model that produced the rows.
#'
#' @return \code{fit_tangent_space()} returns a \code{tangent_model} with
#'   \code{reference}, the factors \code{ref_half} and \code{ref_inv_half},
#'   \code{channel_names}, \code{convention}, the upper-triangle
#'   \code{index}, \code{mean_method}, \code{eps}, and training
#'   \code{trimming} diagnostics when requested.
#'   \code{predict()} returns a numeric matrix of size \code{[n, p(p+1)/2]}
#'   with the metadata described in \code{\link{tangent_space}}. Trimming
#'   diagnostics remain on the fitted model. \code{inverse_tangent()} returns
#'   a list of covariance matrices in fitted channel order. \code{print()}
#'   returns the model invisibly.
#'
#' @family riemannian
#' @seealso \code{\link{tangent_space}}, \code{\link{fit_cov_subspace}}
#' @examples
#' set.seed(1)
#' X <- array(rnorm(12 * 3 * 64), c(12, 3, 64))
#' C <- epoch_covariances(X)
#' fit <- fit_tangent_space(C[1:8], convention = "pyriemann")
#' V <- predict(fit, C[9:12])
#' restored <- inverse_tangent(fit, V[1, , drop = FALSE])
#' max(abs(restored[[1]] - C[[9]]))
#' @export
fit_tangent_space <- function(covs,
                              mean_method = c("riemann", "logeuclid", "euclid"),
                              tol = 1e-6, max_iter = 50, eps = 1e-12, trim = 0,
                              convention = c("R", "pyriemann")) {
  mean_method <- match.arg(mean_method)
  convention <- match.arg(convention)
  .check_mean_controls(tol, max_iter, eps)
  fit <- .fit_cov_reference(.prepare_covs(covs, eps = eps), mean_method,
                            tol, max_iter, eps, trim)
  ref <- fit$mean
  ed <- .spd_eigen(ref, eps)
  model <- structure(list(
    reference = ref,
    ref_half = .spectral_matrix(ed, sqrt, dimnames(ref)),
    ref_inv_half = .spectral_matrix(ed, function(x) 1 / sqrt(x), dimnames(ref)),
    channel_names = colnames(ref),
    convention = convention,
    index = .upper_tri_index(ncol(ref), convention),
    mean_method = mean_method,
    eps = eps,
    trimming = fit$trimming
  ), class = "tangent_model")
  .ew_stamp(model)
}

#' @rdname fit_tangent_space
#' @method predict tangent_model
#' @export
predict.tangent_model <- function(object, newdata, ...) {
  if (!inherits(object, "tangent_model")) stop("object must be a 'tangent_model'.")
  .ew_check(object)
  covs <- .prepare_covs(newdata, object$channel_names, eps = object$eps,
                        predict_p = ncol(object$reference))
  V <- .map_tangent(covs, object$reference, object$ref_inv_half, object$convention,
                    object$index, object$eps, object$mean_method)
  rownames(V) <- if (length(dim(newdata)) == 3L) dimnames(newdata)[[1L]] else names(covs)
  V
}

#' @rdname fit_tangent_space
#' @export
inverse_tangent <- function(model, V) {
  if (!inherits(model, "tangent_model")) stop("model must be a 'tangent_model'.")
  .ew_check(model)
  convention <- attr(V, "convention", exact = TRUE)
  ref <- attr(V, "reference", exact = TRUE)
  if (!is.null(convention) && !identical(convention, model$convention)) {
    stop("The convention stored on V differs from the fitted model.")
  }
  if (!is.null(ref) && !identical(ref, model$reference)) {
    stop("The reference stored on V differs from the fitted model.")
  }
  covs <- .unmap_tangent(V, model$ref_half, model$index)
  names(covs) <- rownames(V)
  covs
}

#' @rdname fit_tangent_space
#' @method print tangent_model
#' @export
print.tangent_model <- function(x, ...) {
  cat("<tangent_model>\n")
  cat("  channels    :", ncol(x$reference), "\n")
  cat("  features    :", length(x$index), "\n")
  cat("  reference   :", x$mean_method, "\n")
  cat("  convention  :", x$convention, "\n")
  invisible(x)
}
