############################################################
# Riemannian geometry primitives for SPD covariance matrices
############################################################

#' Distance between two SPD covariance matrices
#'
#' Computes the distance between two symmetric positive-definite (SPD)
#' covariance matrices under one of three geometries. The affine-invariant
#' Riemannian metric is the natural distance on the SPD manifold and underlies
#' covariance-based alignment and classification.
#'
#' @param A,B Symmetric positive-definite matrices of the same dimension.
#' @param metric One of \code{"riemann"} (affine-invariant Riemannian / AIRM),
#'   \code{"logeuclid"} (log-Euclidean), or \code{"euclid"} (Frobenius).
#' @param eps Relative tolerance in \code{(0, 1)}. The smallest eigenvalue must
#'   exceed \code{eps} times the largest for spectral transforms.
#'
#' @return A non-negative scalar distance.
#'
#' @details For the Riemannian metric the distance is
#'   \code{sqrt(sum(log(eigvals(A^{-1} B))^2))}; for log-Euclidean it is
#'   \code{||logm(A) - logm(B)||_F}; for Euclidean it is \code{||A - B||_F}.
#'
#' @references
#' Pennec, X., Fillard, P., and Ayache, N. (2006). A Riemannian framework for
#' tensor computing. International Journal of Computer Vision.
#'
#' @family riemannian
#' @seealso \code{\link{spd_mean}}, \code{\link{tangent_space}}
#'
#' @examples
#' set.seed(1)
#' A <- cov(matrix(rnorm(200 * 5), 200, 5))
#' B <- cov(matrix(rnorm(200 * 5), 200, 5))
#' riemann_distance(A, B)
#'
#' @export
riemann_distance <- function(A, B,
                             metric = c("riemann", "logeuclid", "euclid"),
                             eps = 1e-12) {
  metric <- match.arg(metric)
  if (!is.matrix(A) || !is.matrix(B) || !is.numeric(A) || !is.numeric(B)) {
    stop("A and B must be numeric matrices.")
  }
  if (nrow(A) != ncol(A) || nrow(B) != ncol(B) || nrow(A) != nrow(B)) {
    stop("A and B must be square and of the same dimension.")
  }
  if (any(!is.finite(A)) || any(!is.finite(B))) {
    stop("A and B must contain only finite values.")
  }
  .check_spd_eps(eps)
  pair <- .prepare_covs(list(A, B))
  # The relative spectrum alone can hide a nearly singular second matrix.
  # The inverse square root below already checks the first matrix.
  if (metric == "riemann") .spd_eigen(pair[[2L]], eps, only.values = TRUE)
  .distances_from(pair[[1L]], pair[2L], metric, eps)[[1L]]
}

# Compute the reference transform once, even when ranking many epochs.
.distances_from <- function(A, covs, metric, eps) {
  if (metric == "euclid") {
    return(vapply(covs, function(B) norm(A - B, type = "F"), numeric(1)))
  }
  if (metric == "logeuclid") {
    log_A <- .logm_spd(A, eps)
    return(vapply(covs, function(B) norm(log_A - .logm_spd(B, eps), type = "F"),
                  numeric(1)))
  }
  Ai2 <- .invsqrtm_spd(A, eps)
  vapply(covs, function(B) {
    ev <- .spd_eigen(Ai2 %*% B %*% Ai2, eps, only.values = TRUE)$values
    sqrt(sum(log(ev)^2))
  }, numeric(1))
}

#' Mean of a set of SPD covariance matrices
#'
#' Computes the average of several symmetric positive-definite covariance
#' matrices under one of three geometries: the affine-invariant Riemannian
#' (geometric / Karcher) mean, the log-Euclidean mean, or the arithmetic
#' (Euclidean) mean.
#'
#' @param covs A list of \code{[p x p]} SPD matrices, or a 3D array
#'   \code{[n, p, p]}.
#' @param metric One of \code{"riemann"}, \code{"logeuclid"}, or
#'   \code{"euclid"}.
#' @param tol Convergence tolerance for the Riemannian mean.
#' @param max_iter Maximum iterations for the Riemannian mean.
#' @param eps Relative tolerance in \code{(0, 1)}. The smallest eigenvalue must
#'   exceed \code{eps} times the largest for spectral transforms.
#' @param trim Fraction in \code{[0, 1)} excluded from reference estimation.
#'   The default of zero uses all matrices.
#' @param return_info If \code{TRUE}, return the mean and trimming diagnostics.
#'
#' @details First compute the mean of all training covariances. Rank them by
#'   distance to this mean using the same metric. Exclude the farthest
#'   \code{floor(trim * n)} matrices and recompute the mean once. At the
#'   cutoff, relative ties within \code{1e-11} favor earlier input positions.
#'   With just two matrices the mean is their midpoint, so they always tie.
#'   Choose the fraction using training data only. A distant observation may
#'   be a valid member of a minority class.
#'
#' @return A \code{[p x p]} SPD matrix. Named inputs are matched to the first
#'   named covariance. The Riemannian solver shortens steps when the tangent
#'   residual stalls and warns if the requested tolerance is not reached.
#'   With \code{return_info = TRUE}, the result is a list containing
#'   \code{mean}, \code{trim}, the original integer indices \code{kept} and
#'   \code{dropped}, and \code{distances} from the initial mean in input order.
#'
#' @references Uehara, T., Sartori, M., Tanaka, T., and Fiori, S. (2017).
#'   Robust averaging of covariances for EEG recordings classification in
#'   motor imagery brain-computer interfaces. Neural Computation, 29, 1631-1666.
#'   \doi{10.1162/NECO_a_00963}
#'
#' @family riemannian
#' @seealso \code{\link{riemann_distance}}, \code{\link{barycenter_whitener}},
#'   \code{\link{tangent_space}}
#'
#' @examples
#' set.seed(1)
#' covs <- lapply(1:5, function(i) cov(matrix(rnorm(200 * 4), 200, 4)))
#' M <- spd_mean(covs, metric = "riemann")
#' dim(M)
#' training <- c(covs, list(100 * diag(4)))
#' robust <- spd_mean(training, trim = 0.2, return_info = TRUE)
#' robust$dropped
#' tangent_space(covs[1:2], ref = robust$mean)
#'
#' @export
spd_mean <- function(covs,
                     metric = c("riemann", "logeuclid", "euclid"),
                     tol = 1e-6, max_iter = 50, eps = 1e-12,
                     trim = 0, return_info = FALSE) {
  metric <- match.arg(metric)
  .check_mean_controls(tol, max_iter, eps)
  if (!is.logical(return_info) || length(return_info) != 1L || is.na(return_info)) {
    stop("return_info must be TRUE or FALSE.")
  }
  fit <- .fit_cov_reference(.prepare_covs(covs), metric, tol, max_iter, eps,
                            trim, diagnostics = return_info)
  if (return_info) c(list(mean = fit$mean), fit$trimming) else fit$mean
}

.check_trim <- function(trim) {
  if (!is.numeric(trim) || length(trim) != 1L || !is.null(dim(trim)) ||
      !is.finite(trim) || trim < 0 || trim >= 1) {
    stop("trim must be a finite fraction in [0, 1).")
  }
}

.fit_cov_reference <- function(covs, metric, tol, max_iter, eps, trim, diagnostics = FALSE) {
  .check_trim(trim)
  M <- .mean_covs(covs, metric, tol, max_iter, eps)
  if (trim == 0 && !diagnostics) return(list(mean = M))

  n <- length(covs)
  distances <- .distances_from(M, covs, metric, eps)
  if (any(!is.finite(distances))) stop("Non-finite distance to the initial mean.")
  keep <- seq_len(n)
  # Compare fractions at the boundary: 49 * (1 / 49) can round below 1.
  n_drop <- floor(n * trim)
  if (n_drop / n > trim) n_drop <- n_drop - 1
  if ((n_drop + 1) / n <= trim) n_drop <- n_drop + 1
  if (n_drop > 0) {
    count <- n - n_drop
    d <- unname(distances)
    cutoff <- sort.int(d, partial = count)[count]
    tied <- if (n == 2L) rep(TRUE, n) else abs(d - cutoff) <= 1e-11 * cutoff
    nearer <- which(!tied & d < cutoff)
    keep <- sort(c(nearer, which(tied)[seq_len(count - length(nearer))]))
    M <- .mean_covs(covs[keep], metric, tol, max_iter, eps)
  }
  list(mean = M, trimming = list(trim = trim, kept = keep,
                                dropped = setdiff(seq_len(n), keep),
                                distances = distances))
}

.mean_covs <- function(cov_list, metric, tol, max_iter, eps) {
  n <- length(cov_list)

  M <- switch(
    metric,
    euclid = Reduce("+", cov_list) / n,
    logeuclid = .expm_sym(Reduce("+", lapply(cov_list, .logm_spd, eps = eps)) / n),
    riemann = .riemann_mean_spd(cov_list, tol = tol, max_iter = max_iter, eps = eps)
  )
  .symmetrize(M)
}

#' Fit a whitener that maps the barycenter of a set of covariances to identity
#'
#' Builds a single linear whitener \code{W = M^{-1/2}}, where \code{M} is the
#' mean covariance (\code{\link{spd_mean}}) of the supplied covariance matrices
#' under the chosen geometry. Applying \code{W} maps data whose covariance is
#' the barycenter \code{M} to the identity -- a covariance-space alternative to
#' \code{\link{euclidean_alignment}} that lets you align to the Riemannian
#' (geometric) mean of a set of session/epoch covariances.
#'
#' @param covs A list of \code{[p x p]} SPD matrices, or a 3D array
#'   \code{[n, p, p]} (e.g. from \code{\link{epoch_covariances}}).
#' @param metric Geometry of the barycenter; one of \code{"riemann"},
#'   \code{"logeuclid"}, or \code{"euclid"}.
#' @param tol,max_iter Convergence controls for the Riemannian mean.
#' @param eps Relative tolerance in \code{(0, 1)}. The smallest eigenvalue must
#'   exceed \code{eps} times the largest for spectral transforms.
#' @inheritParams spd_mean
#'
#' @return An \code{ea_model} object (see \code{\link{euclidean_alignment}})
#'   with the whitening matrix \code{W} and reference covariance \code{M}; apply
#'   it with \code{predict()} and invert with \code{\link{inverse_ea}}.
#'   For positive \code{trim}, \code{trimming} records the fraction, indices
#'   kept and dropped, and distances to the initial mean.
#'
#' @family alignment
#' @seealso \code{\link{spd_mean}}, \code{\link{euclidean_alignment}},
#'   \code{\link{recenter}}
#'
#' @examples
#' set.seed(1)
#' X <- array(rnorm(20 * 6 * 128), dim = c(20, 6, 128))
#' covs <- epoch_covariances(X, lambda = 0.05)
#' bw <- barycenter_whitener(covs, metric = "riemann")
#' Z <- predict(bw, matrix(rnorm(100 * 6), 100, 6))
#'
#' @export
barycenter_whitener <- function(covs,
                                metric = c("riemann", "logeuclid", "euclid"),
                                tol = 1e-6, max_iter = 50, eps = 1e-12,
                                trim = 0) {
  metric <- match.arg(metric)
  .check_mean_controls(tol, max_iter, eps)
  fit <- .fit_cov_reference(.prepare_covs(covs), metric, tol, max_iter, eps, trim)
  M <- fit$mean
  W <- .invsqrtm_spd(M, eps = eps)

  model <- structure(
    list(
      W = W,
      reference_cov = M,
      input_type = "raw",
      mean_method = metric,
      center = FALSE,
      tol = tol,
      max_iter = max_iter,
      eps = eps
    ),
    class = "ea_model"
  )
  model$trimming <- fit$trimming
  .ew_stamp(model)
}
