############################################################
# Tangent space mapping for SPD covariance matrices
############################################################

# Coerce supported inputs into a list of square symmetric matrices.
# Accepts a list of [p x p] matrices or a 3D array [n, p, p].
.as_cov_list <- function(covs) {
  if (is.array(covs) && !is.matrix(covs) && length(dim(covs)) == 3L) {
    dims <- dim(covs)
    if (dims[2] != dims[3]) {
      stop("A 3D covariance array must have shape [n, p, p].")
    }
    # Force a matrix so a [n, 1, 1] array (p = 1) does not collapse to a vector.
    return(lapply(seq_len(dims[1]),
                  function(i) matrix(covs[i, , ], nrow = dims[2], ncol = dims[3],
                                     dimnames = dimnames(covs)[2:3])))
  }
  if (is.matrix(covs)) {
    return(list(covs))
  }
  if (is.list(covs)) {
    return(covs)
  }
  stop("covs must be a list of matrices or a 3D array [n, p, p].")
}

# Keep one error handler for the batch. On failure, report the minimum
# eigenvalue of the offending matrix using the usual diagnostic.
.check_cov_cholesky <- function(covs) {
  tryCatch({
    for (C in covs) {
      if (is.object(C)) chol(C) else chol.default(C)
    }
  }, error = function(e) {
    .check_symmetric_pd(C, require_pd = TRUE, return_eigen = FALSE)
    stop(e)
  })
  invisible(NULL)
}

# Learn the first named channel order only when fitting. With a fixed basis
# or reference, match each trial independently even if the fit has no labels.
.prepare_covs <- function(covs, expected = NULL, require_pd = TRUE, eps = NULL,
                          predict_p = NULL, auto_checked = FALSE,
                          finite_error = "Each covariance must be a finite numeric matrix.",
                          infer_names = is.null(predict_p)) {
  cov_list <- .as_cov_list(covs)
  if (!length(cov_list)) stop("No covariance matrices provided.")
  p <- ncol(cov_list[[1L]])
  matched <- NULL
  for (i in seq_along(cov_list)) {
    C <- cov_list[[i]]
    if (!auto_checked && (!is.matrix(C) || !is.numeric(C))) stop(finite_error)
    # The per-trial scale also detects NA, NaN and either infinity.
    scale <- if (length(C)) max(abs(C)) else 0
    if (!is.finite(scale)) stop(finite_error)
    d <- dim(C)
    if (!is.null(predict_p) && (d[1L] != predict_p || d[2L] != predict_p)) {
      stop(sprintf("Covariance matrix must be %d x %d.", predict_p, predict_p))
    }
    if (!d[2L] || d[1L] != d[2L]) stop("Each covariance must be nonempty and square.")
    if (d[2L] != p) stop("All covariances must share the same dimension.")
    if (!is.null(expected) && p != length(expected)) {
      stop(sprintf("Expected covariance dimension %d, got %d.", length(expected), p))
    }
    # Reuse a validated pair of axes only when both match exactly.
    if (!is.null(dimnames(C)) && !identical(dimnames(C), matched)) {
      C <- .align_cov_channels(C, expected)
      if (is.null(expected) && infer_names) expected <- colnames(C)
      matched <- dimnames(C)
    }
    Ct <- if (is.object(C)) t(C) else t.default(C)
    # Automatic EA detection has already checked symmetry, but the
    # skew within tolerance still needs to be averaged out.
    skew <- if (auto_checked) NULL else max(abs(C - Ct))
    if (!auto_checked && skew > 1e-8 * scale) stop("Each covariance must be symmetric.")
    overflow_risk <- is.integer(C) || scale > .Machine$double.xmax / 2
    if (auto_checked || skew != 0 || overflow_risk || is.object(C)) {
      C <- (C + Ct) / 2
      if ((overflow_risk || is.object(C)) && require_pd && is.null(eps) && !all(is.finite(C))) {
        stop("Sigma must contain only finite values.")
      }
    }
    if (require_pd && !is.null(eps)) .spd_eigen(C, eps, only.values = TRUE)
    cov_list[[i]] <- C
  }
  if (require_pd && is.null(eps)) .check_cov_cholesky(cov_list)
  if (!is.null(expected)) {
    for (i in seq_along(cov_list)) {
      if (is.null(colnames(cov_list[[i]]))) dimnames(cov_list[[i]]) <- list(expected, expected)
    }
  }
  cov_list
}

#' Per-epoch channel covariance matrices from an EEG tensor
#'
#' Computes one channel-by-channel covariance matrix per trial/epoch from a
#' 3D EEG tensor. These covariances are the natural input for Riemannian
#' pipelines such as \code{\link{tangent_space}} and Euclidean / Riemannian
#' recentering.
#'
#' @param X_tensor Numeric 3D array \code{[n_trials, n_channels, n_time]}.
#' @param lambda For empirical covariances, a number in \code{[0, 1]} or
#'   \code{"auto"} controls shrinkage toward a scaled identity
#'   (\code{(1 - lambda) C + lambda (tr(C)/p) I}). \code{"auto"} selects a
#'   per-epoch Ledoit-Wolf intensity from that epoch's time samples. Useful when
#'   the number of time samples is small relative to the number of channels.
#'   Defaults to 0 (no shrinkage). When \code{center = TRUE} and
#'   \code{n_time <= n_channels}, empirical covariances
#'   are rank-deficient (not positive-definite) unless \code{lambda > 0}; a
#'   warning is emitted in that case.
#' @param center Logical; whether to subtract each channel's mean over time
#'   before computing the covariance.
#' @param shrinkage Deprecated; use \code{lambda}.
#' @param cov_estimator Use empirical covariance (default) or
#'   \code{"regularized_tyler"} for the trace-normalized shrinkage iteration
#'   described in \code{\link{whiten_model}}. The latter requires
#'   \code{center = TRUE} and a numeric \code{lambda} in \code{(0, 1]}.
#'   The iteration incorporates this intensity once per step.
#' @param convention For empirical covariance, \code{"R"} divides the cross
#'   product by \code{n_time - 1}. Use \code{"pyriemann"} to divide by
#'   \code{n_time}, as in pyRiemann's sample covariance estimator (SCM).
#'   Use \code{center = TRUE, lambda = 0} for centered SCM.
#' @inheritParams whiten_model
#'
#' @return A list of \code{[n_channels x n_channels]} covariance matrices,
#'   one per trial. They are suitable as
#'   \code{\link{tangent_space}} input when positive-definite. An epoch with
#'   zero total variance after centering gives a zero empirical covariance
#'   and an error with regularized Tyler estimation.
#'
#' @family riemannian
#' @seealso \code{\link{tangent_space}}, \code{\link{recenter}}
#'
#' @examples
#' set.seed(1)
#' X <- array(rnorm(20 * 8 * 64), dim = c(20, 8, 64))
#' covs <- epoch_covariances(X, lambda = 0.05)
#' length(covs)
#' short <- epoch_covariances(X[, , 1:6], lambda = 0.4,
#'                            cov_estimator = "regularized_tyler")
#'
#' @export
epoch_covariances <- function(X_tensor, lambda = 0, center = TRUE, shrinkage = NULL,
                              cov_estimator = c("empirical", "regularized_tyler"),
                              tyler_tol = 1e-6, tyler_max_iter = 200, tyler_eps = 1e-6,
                              convention = c("R", "pyriemann")) {
  cov_estimator <- match.arg(cov_estimator)
  convention <- match.arg(convention)
  if (!is.null(shrinkage)) {
    warning("'shrinkage' is deprecated; use 'lambda'.", call. = FALSE)
    lambda <- shrinkage
  }
  if (!is.array(X_tensor) || length(dim(X_tensor)) != 3L) {
    stop("X_tensor must be a 3D numeric array with shape [n_trials, n_channels, n_time].")
  }
  if (!is.numeric(X_tensor) || any(!is.finite(X_tensor))) {
    stop("X_tensor must contain only finite numeric values.")
  }
  .check_unit_interval(lambda, "lambda", allow_char_auto = TRUE)
  lambda_auto <- is.character(lambda)
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("center must be TRUE or FALSE.")
  }
  robust <- cov_estimator == "regularized_tyler"
  if (robust && convention == "pyriemann") {
    stop("The pyriemann normalization applies only to empirical covariance.")
  }
  if (robust && (!center || lambda_auto || lambda <= 0)) {
    stop("regularized_tyler requires center = TRUE and numeric lambda in (0, 1].")
  }

  dims <- dim(X_tensor)
  n_trials <- dims[1]
  n_channels <- dims[2]
  n_time <- dims[3]
  divisor <- if (convention == "pyriemann") n_time else n_time - 1L
  if (!n_trials || !n_channels) stop("At least one trial and one channel are required.")
  channels <- dimnames(X_tensor)[[2]]
  if (n_time < 2L) stop("Each trial must have at least 2 time samples.")
  if (!lambda_auto && lambda == 0 && n_time - as.integer(center) < n_channels) {
    warning("n_time <= n_channels with lambda = 0: per-epoch covariances are rank-deficient (not positive-definite). Set lambda > 0 (or \"auto\") for a stable tangent-space mapping.")
  }

  lapply(seq_len(n_trials), function(i) {
    # Trial slice is [n_channels x n_time].
    Xi <- matrix(X_tensor[i, , ], nrow = n_channels, ncol = n_time)
    if (!is.null(channels)) rownames(Xi) <- channels
    if (robust) {
      fit <- .estimate_covariance(t(Xi), center = TRUE, cov_estimator = cov_estimator,
                                  lambda = lambda, tyler_tol = tyler_tol,
                                  tyler_max_iter = tyler_max_iter, tyler_eps = tyler_eps)
      return(.align_cov_channels(fit$cov, channels))
    }
    if (center) Xi <- Xi - rowMeans(Xi)
    C <- .symmetrize(tcrossprod(Xi) / divisor)
    # "auto" picks a per-epoch Ledoit-Wolf intensity from the time samples
    # (observations) of this epoch (channels as features).
    lam <- if (lambda_auto) .lambda_lw(t(Xi)) else lambda
    if (lam > 0) C <- .shrink_cov(C, lam, target = "identity")
    .align_cov_channels(C)
  })
}

#' Map SPD covariance matrices to the tangent space
#'
#' Projects a set of symmetric positive-definite (SPD) covariance matrices to
#' the tangent space at a reference point and vectorizes them. This linearizes
#' the curved SPD manifold so that ordinary Euclidean classifiers and
#' regressors can be applied to the resulting feature vectors -- the standard
#' Riemannian pipeline for EEG/BCI.
#'
#' For each covariance \code{C}, the map computes
#' \code{L = logm(ref^{-1/2} C ref^{-1/2})} and returns the upper triangle of
#' \code{L} with off-diagonal entries scaled by \code{sqrt(2)}, so that the
#' Euclidean norm of the feature vector equals the Riemannian distance from the
#' reference.
#'
#' @param convention Order of upper-triangular entries. The default
#'   \code{"R"} reads down columns. \code{"pyriemann"} reads across rows,
#'   as in pyRiemann's Riemannian tangent map. Both scale off-diagonal
#'   entries by \code{sqrt(2)}. Use the same reference and channel order
#'   on both sides when exchanging features.
#'
#' @param covs A single \code{[p x p]} SPD matrix, a list of such matrices,
#'   or a 3D array \code{[n, p, p]}.
#' @param ref Optional reference SPD matrix \code{[p x p]}. If \code{NULL}, the
#'   reference is the mean covariance computed with \code{mean_method}.
#'   Named axes are matched to a named reference. With an unnamed reference,
#'   each covariance must already be in reference order. Supplying another
#'   trial in the batch cannot change that order.
#' @param mean_method Method for the reference mean when \code{ref = NULL}; one
#'   of \code{"riemann"} (affine-invariant), \code{"logeuclid"}, or
#'   \code{"euclid"}.
#' @param tol Tolerance for \code{"riemann"} mean convergence.
#' @param max_iter Maximum iterations for \code{"riemann"} mean.
#' @param trim Fraction of training covariances excluded when estimating the
#'   reference. See \code{\link{spd_mean}}. Use zero with an explicit \code{ref}.
#' @param eps Relative tolerance in \code{(0, 1)}. The smallest eigenvalue must
#'   exceed \code{eps} times the largest for spectral transforms.
#'
#' @return A numeric matrix \code{[n x p(p+1)/2]} of tangent-space features.
#'   The reference and metadata are attached as attributes \code{"reference"},
#'   \code{"p"}, \code{"eps"}, \code{"convention"} and \code{"mean_method"}. With positive
#'   \code{trim}, the \code{"trimming"} attribute records the fraction,
#'   kept and dropped indices, and distances to the initial mean. All
#'   input covariances are mapped, including those excluded from the fit.
#'
#' @references
#' Barachant, A., Bonnet, S., Congedo, M., and Jutten, C. (2012). Multiclass
#' brain-computer interface classification by Riemannian geometry. IEEE
#' Transactions on Biomedical Engineering.
#'
#' @family riemannian
#' @seealso \code{\link{fit_tangent_space}}, \code{\link{untangent_space}},
#'   \code{\link{epoch_covariances}}
#'
#' @examples
#' set.seed(1)
#' X <- array(rnorm(30 * 6 * 64), dim = c(30, 6, 64))
#' covs <- epoch_covariances(X, lambda = 0.05)
#' V <- tangent_space(covs, mean_method = "logeuclid")
#' dim(V)
#'
#' @export
tangent_space <- function(covs,
                          ref = NULL,
                          mean_method = c("riemann", "logeuclid", "euclid"),
                          tol = 1e-6,
                          max_iter = 50,
                          eps = 1e-12,
                          trim = 0,
                          convention = c("R", "pyriemann")) {
  convention <- match.arg(convention)
  mean_method <- match.arg(mean_method)
  .check_mean_controls(tol, max_iter, eps)
  trimming <- NULL
  if (is.null(ref)) {
    cov_list <- .prepare_covs(covs, eps = eps)
    fit <- .fit_cov_reference(cov_list, mean_method, tol, max_iter, eps, trim)
    ref <- fit$mean
    trimming <- fit$trimming
  } else {
    .check_trim(trim)
    if (trim > 0) stop("trim must be zero when ref is supplied.")
    ref <- .prepare_covs(list(ref))[[1L]]
    cov_list <- .prepare_covs(covs, colnames(ref), eps = eps, infer_names = FALSE)
    if (ncol(ref) != ncol(cov_list[[1]])) stop("ref and covariances must have the same dimensions.")
  }
  .map_tangent(cov_list, ref, .invsqrtm_spd(ref, eps), convention,
               .upper_tri_index(ncol(ref), convention), eps, mean_method, trimming)
}

.map_tangent <- function(cov_list, ref, ref_inv_half, convention, idx, eps,
                         mean_method, trimming = NULL) {
  p <- ncol(ref)
  len_out <- p * (p + 1) / 2
  # Resolve the reference and index once before mapping individual trials.
  force(ref_inv_half)
  force(idx)
  mapped <- vapply(cov_list, function(C) {
    M <- ref_inv_half %*% C %*% ref_inv_half
    .spd_tangent_vec(.logm_spd(.symmetrize(M), eps = eps), idx)
  }, numeric(len_out))
  # vapply returns a plain vector when len_out == 1 (p == 1); force [n x len_out].
  V <- if (len_out == 1L) matrix(mapped, ncol = 1L) else t(mapped)

  attr(V, "reference") <- ref
  attr(V, "convention") <- convention
  attr(V, "eps") <- eps
  attr(V, "p") <- p
  attr(V, "mean_method") <- mean_method
  if (!is.null(trimming)) attr(V, "trimming") <- trimming
  V
}

#' Map tangent-space vectors back to SPD covariance matrices
#'
#' Inverse of \code{\link{tangent_space}}: reconstructs SPD matrices from their
#' tangent-space feature vectors and a reference point.
#'
#' @param V A numeric matrix \code{[n x p(p+1)/2]} of tangent-space features, or
#'   a single numeric vector. If \code{ref} is \code{NULL}, the reference stored
#'   in \code{attr(V, "reference")} (as returned by \code{tangent_space}) is
#'   used.
#' @param ref Optional reference SPD matrix \code{[p x p]}. Named channels
#'   are matched to the reference stored on \code{V}. If that metadata is
#'   absent, supply the reference in the original feature channel order.
#' @param eps Relative tolerance for the reference spectrum. By default,
#'   reuse the tolerance of \code{V}, falling back to \code{1e-12}.
#' @param convention Upper-triangle order as in \code{\link{tangent_space}}.
#'   Defaults to the stored order or \code{"R"} for an unmarked input.
#'   When subsetting drops attributes or importing vectors from Python,
#'   explicitly supply both the reference and the original convention.
#'   A fitted \code{\link{fit_tangent_space}} model keeps both for
#'   \code{\link{inverse_tangent}}.
#'
#' @return A list of \code{[p x p]} SPD matrices.
#'
#' @family riemannian
#' @seealso \code{\link{tangent_space}}
#'
#' @examples
#' set.seed(1)
#' X <- array(rnorm(10 * 5 * 64), dim = c(10, 5, 64))
#' covs <- epoch_covariances(X)
#' V <- tangent_space(covs, mean_method = "logeuclid")
#' covs_rec <- untangent_space(V)
#' max(abs(covs_rec[[1]] - covs[[1]]))
#'
#' @export
untangent_space <- function(V, ref = NULL, eps = NULL, convention = NULL) {
  stored <- attr(V, "reference", exact = TRUE)
  order_used <- attr(V, "convention", exact = TRUE)
  if (is.null(convention)) convention <- if (is.null(order_used)) "R" else order_used
  convention <- match.arg(convention, c("R", "pyriemann"))
  if (!is.null(order_used) && !identical(convention, order_used)) {
    stop("The requested convention differs from the order stored on V.")
  }
  if (is.null(eps)) eps <- attr(V, "eps")
  if (is.null(eps)) eps <- 1e-12
  if (is.null(ref)) {
    ref <- stored
    if (is.null(ref)) {
      stop("ref is NULL and V has no 'reference' attribute. Provide ref.")
    }
  }
  if (!is.matrix(ref) || !is.numeric(ref) || nrow(ref) != ncol(ref)) {
    stop("ref must be a square numeric matrix.")
  }
  ref <- .prepare_covs(list(ref), expected = colnames(stored))[[1L]]
  .unmap_tangent(V, .sqrtm_spd(ref, eps), .upper_tri_index(ncol(ref), convention))
}

.unmap_tangent <- function(V, ref_half, idx) {
  p <- ncol(ref_half)
  expected_len <- p * (p + 1) / 2

  if (is.numeric(V) && is.null(dim(V))) {
    V <- matrix(V, nrow = 1L)
  }
  if (!is.matrix(V) || !is.numeric(V)) {
    stop("V must be a numeric matrix or vector.")
  }
  if (ncol(V) != expected_len) {
    stop(sprintf("V must have %d columns for a %d x %d reference.", expected_len, p, p))
  }

  if (any(!is.finite(V))) stop("V must contain only finite values.")
  force(idx)

  lapply(seq_len(nrow(V)), function(i) {
    L <- .spd_tangent_unvec(V[i, ], p, idx)
    C <- .symmetrize(ref_half %*% .expm_sym(L) %*% ref_half)
    # Extreme externally supplied coordinates can overflow or underflow.
    .check_symmetric_pd(C, return_eigen = FALSE)
    C
  })
}
