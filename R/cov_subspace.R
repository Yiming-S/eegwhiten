# Validate the entire input spectrum, including directions the projection drops.
.subspace_inputs <- function(covs, eps, basis = NULL) {
  inputs <- .prepare_covs(covs, expected = rownames(basis), require_pd = FALSE,
                          infer_names = is.null(basis))
  if (!is.null(basis) && ncol(inputs[[1L]]) != nrow(basis)) {
    stop(sprintf("Expected covariance dimension %d, got %d.",
                 nrow(basis), ncol(inputs[[1L]])))
  }
  if (is.array(covs) && length(dim(covs)) == 3L) names(inputs) <- dimnames(covs)[[1L]]
  list(covs = inputs, thresholds = .psd_thresholds(inputs, eps))
}

# Use the same per-matrix tolerance for projection and for EA shrinkage.
.psd_thresholds <- function(inputs, eps, indices = seq_along(inputs)) {
  vapply(indices, function(i) {
    eig <- eigen(inputs[[i]], symmetric = TRUE, only.values = TRUE)$values
    cutoff <- eps * max(eig)
    if (min(eig) < -cutoff) {
      stop(sprintf("Covariance %d must be positive semidefinite (minimum eigenvalue %g).",
                   i, min(eig)), call. = FALSE)
    }
    cutoff
  }, numeric(1))
}

# Measure the retained signal against the original matrix, even at rank one.
# A projection onto a null direction can otherwise pass on roundoff alone.
.subspace_project <- function(inputs, basis, diagnostics = FALSE) {
  out <- if (diagnostics) numeric(length(inputs$covs)) else vector("list", length(inputs$covs))
  names(out) <- names(inputs$covs)
  for (i in seq_along(inputs$covs)) {
    reduced <- .symmetrize(crossprod(basis, inputs$covs[[i]] %*% basis))
    smallest <- min(eigen(reduced, symmetric = TRUE, only.values = TRUE)$values)
    if (smallest <= inputs$thresholds[i]) {
      stop(sprintf(paste0("Projected covariance %d is not positive-definite at rank %d ",
                          "(minimum eigenvalue %g, threshold %g). ",
                          "Check the shared directions or choose a lower rank on training data."),
                   i, ncol(basis), smallest, inputs$thresholds[i]), call. = FALSE)
    }
    out[[i]] <- if (diagnostics) smallest else reduced
  }
  out
}

#' Fit and apply a shared covariance subspace
#'
#' Estimate a single orthonormal basis from training covariances and reuse it
#' for every trial. This removes shared null directions, such as the one
#' introduced by common average referencing, before applying SPD methods.
#'
#' @param covs For fitting, a positive semidefinite covariance matrix, a list
#'   of such matrices, or an array of shape \code{[n, p, p]}. For lifting,
#'   supply positive-definite covariances in the reduced coordinates.
#' @param rank Number of leading eigenvectors to retain. The default uses the
#'   numerical rank of the arithmetic mean of the training covariances.
#' @param eps Relative tolerance strictly between zero and one. Each matrix's
#'   cutoff is \code{eps} times its largest eigenvalue. Negative eigenvalues
#'   within this tolerance are treated as numerical noise.
#' @param object,model,x A fitted \code{cov_subspace} object.
#' @param newdata Covariances to project, in the same formats as for fitting.
#'   Named rows and columns are matched to the training channels. When
#'   either side lacks channel names, supply each trial in training order.
#'   Other prediction trials never determine that order.
#' @param ... Unused.
#'
#' @details
#' Let \code{U} contain the leading eigenvectors of the training mean. Each
#' trial is projected to \code{t(U) \%*\% C \%*\% U}. The minimum eigenvalue
#' of each projection must exceed the cutoff for its original covariance.
#' The rank of the mean alone cannot guarantee this when trials have different
#' null directions. Fitting and prediction both stop at a failed projection.
#' Select the rank within the training fold and keep the basis fixed at
#' prediction time.
#'
#' Lifting computes \code{U \%*\% D \%*\% t(U)} for a reduced covariance
#' \code{D}. It recovers the original covariance only when all its signal
#' directions lie in the fitted subspace.
#'
#' @return \code{fit_cov_subspace()} returns a \code{cov_subspace} object with
#'   the \code{basis} (channels by components), retained \code{rank},
#'   \code{channel_names}, training mean \code{eigenvalues} and rank cutoff
#'   \code{threshold}, relative tolerance \code{eps}, and the
#'   \code{min_eigenvalues} of all projected training matrices.
#'   \code{predict()} returns a list of positive-definite matrices, even for
#'   one input. \code{lift_cov_subspace()} returns a list of positive
#'   semidefinite matrices in channel coordinates. \code{print()} returns
#'   the fitted object invisibly.
#'
#' @references
#' Sabbagh, D., Ablin, P., Varoquaux, G., Gramfort, A., and Engemann, D. A.
#' (2020). Predictive regression modeling with MEG/EEG: from source power to
#' signals and cognitive states. NeuroImage, 222, 116893, Section 2.5.
#' \doi{10.1016/j.neuroimage.2020.116893}
#'
#' @family riemannian
#' @seealso \code{\link{epoch_covariances}}, \code{\link{tangent_space}}
#'
#' @examples
#' set.seed(1)
#' X <- array(rnorm(12 * 4 * 64), c(12, 4, 64))
#' X <- sweep(X, c(1, 3), apply(X, c(1, 3), mean), "-")
#' covs <- epoch_covariances(X)
#' fit <- fit_cov_subspace(covs[1:8])
#' train <- tangent_space(predict(fit, covs[1:8]))
#' test <- tangent_space(predict(fit, covs[9:12]), ref = attr(train, "reference"))
#' restored <- lift_cov_subspace(fit, untangent_space(test))
#' max(abs(restored[[1]] - covs[[9]]))
#'
#' @export
fit_cov_subspace <- function(covs, rank = NULL, eps = 1e-12) {
  .check_spd_eps(eps)
  inputs <- .subspace_inputs(covs, eps)
  average <- Reduce("+", inputs$covs) / length(inputs$covs)
  ed <- eigen(average, symmetric = TRUE)
  threshold <- eps * max(ed$values)
  available <- sum(ed$values > threshold)
  if (!available) stop("The mean training covariance has numerical rank zero.")
  if (is.null(rank)) rank <- available
  if (!is.numeric(rank) || length(rank) != 1L || !is.finite(rank) ||
      rank < 1 || rank != floor(rank) || rank > available) {
    stop(sprintf("rank must be an integer from 1 to the numerical rank of the training mean (%d).",
                 available))
  }
  rank <- as.integer(rank)
  basis <- .fix_component_sign(ed$vectors[, seq_len(rank), drop = FALSE])
  dimnames(basis) <- list(colnames(average), paste0("PC", seq_len(rank)))
  minima <- .subspace_project(inputs, basis, diagnostics = TRUE)
  model <- structure(list(basis = basis, rank = rank, channel_names = colnames(average),
                          eigenvalues = ed$values, threshold = threshold, eps = eps,
                          min_eigenvalues = minima), class = "cov_subspace")
  .ew_stamp(model)
}

#' @rdname fit_cov_subspace
#' @export
#' @method predict cov_subspace
predict.cov_subspace <- function(object, newdata, ...) {
  if (!inherits(object, "cov_subspace")) stop("object must be a 'cov_subspace' model.")
  .ew_check(object)
  inputs <- .subspace_inputs(newdata, object$eps, object$basis)
  .subspace_project(inputs, object$basis)
}

#' @rdname fit_cov_subspace
#' @export
lift_cov_subspace <- function(model, covs) {
  if (!inherits(model, "cov_subspace")) stop("model must be a 'cov_subspace' model.")
  .ew_check(model)
  U <- model$basis
  reduced <- .prepare_covs(covs, expected = colnames(U))
  if (ncol(reduced[[1L]]) != model$rank) {
    stop(sprintf("Expected reduced covariances of dimension %d.", model$rank))
  }
  if (is.array(covs) && length(dim(covs)) == 3L) names(reduced) <- dimnames(covs)[[1L]]
  lapply(reduced, function(D) .symmetrize(tcrossprod(U %*% D, U)))
}

#' @rdname fit_cov_subspace
#' @export
#' @method print cov_subspace
print.cov_subspace <- function(x, ...) {
  cat("<cov_subspace>\n")
  cat("  channels    :", nrow(x$basis), "\n")
  cat("  rank        :", x$rank, "\n")
  cat("  covariances :", length(x$min_eigenvalues), "\n")
  invisible(x)
}
