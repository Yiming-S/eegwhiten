#' Check a fitted whitening transform and a batch of observations
#'
#' Separate the numerical accuracy of a transform from how closely it
#' whitens the data. Shrinkage and robust estimation change the covariance
#' that the transform whitens. Even the training data can then have a
#' nonzero deviation from identity.
#'
#' @param model A fitted \code{\link{whiten_model}}.
#' @param newdata Optional finite numeric matrix with at least two rows.
#'   Pass the original observations to check reconstruction on training
#'   data. Named channels follow the matching rules of
#'   \code{\link{predict.whiten_model}}.
#'
#' @details All three sets of diagnostics give the numerical \code{rank},
#'   \code{effective_rank} (exponential entropy of the positive spectrum
#'   above the numerical rank cutoff, zero for a zero matrix) and
#'   \code{condition_number} of the input covariance. The rank criterion
#'   follows \code{\link{check_condition}}. The output metric
#'   \code{cov_dev_frob} is the Frobenius norm of the difference between
#'   the transformed covariance and identity in the retained dimension.
#'
#'   Observations in \code{newdata} have equal weight. For an uncentered
#'   fit, the empirical matrix is the uncentered cross-product divided by
#'   the number of rows minus one. For a centered fit it is the usual
#'   sample covariance. Covariance distances omit changes in the mean for
#'   a centered fit.
#'
#' @return A list containing \code{method}, \code{cov_estimator},
#'   \code{lambda}, \code{shrink_target}, the model's \code{variance_retained}
#'   (on the correlation scale for PCA-cor, one at full dimension) and
#'   the following lists.
#'   \item{reference}{Diagnostics for the fitted covariance, including
#'     any regularization. Its transformed covariance should be close to
#'     identity.}
#'   \item{training}{Diagnostics before shrinkage for empirical fits,
#'     including any training weights or forgetting. \code{NULL} for robust
#'     fits or models without the required moments.}
#'   \item{observed}{Diagnostics on \code{newdata}, or \code{NULL} when
#'     omitted. Also includes \code{reconstruction_rmse} in input units,
#'     \code{relative_drift} from the empirical training matrix (\code{NA}
#'     when unavailable) and \code{reference_distance} from the fitted
#'     covariance. Each distance divides the Frobenius norm of the change
#'     by that of the comparison matrix.}
#'
#' @seealso \code{\link{check_whitening}}, \code{\link{diagnose_components}}
#' @examples
#' set.seed(8)
#' x <- matrix(rnorm(400), 100, 4)
#' fit <- whiten_model(x, method = "PCA", n_comp = 3, lambda = 0.2)
#' d <- diagnose_whitening(fit, 2 * x)
#' d$reference$cov_dev_frob
#' d$training$cov_dev_frob
#' d$observed$relative_drift
#' @export
diagnose_whitening <- function(model, newdata = NULL) {
  .check_diagnostic_model(model)
  W <- model$W
  S <- model$cov
  centered <- isTRUE(model$center_enabled)
  measures <- function(A, output = tcrossprod(W %*% A, W), n = ncol(A) + 1L) {
    spectrum <- .diagnostic_spectrum(A, n)
    r <- spectrum$rank
    ev <- spectrum$values[seq_len(r)]
    p <- ev / ev[1L]
    p <- p / sum(p)
    list(rank = r, effective_rank = if (r) exp(-sum(p * log(p))) else 0,
         condition_number = if (r < ncol(A)) Inf else ev[1L] / ev[r],
         cov_dev_frob = norm(output - diag(nrow(W)), "F"))
  }
  reference <- measures(S)
  training <- observed <- NULL
  if (identical(model$cov_estimator, "empirical")) {
    scatter <- if (centered) model$stat_scatter else model$stat_sum_xx
    if (model$lambda == 0) {
      empirical <- S
      training <- reference
    } else if (!is.null(scatter)) {
      sw <- model$stat_sum_w
      empirical <- scatter / (sw - model$stat_sum_w2 / sw)
      training <- measures(empirical)
    }
  }
  if (!is.null(newdata)) {
    Z <- stats::predict(model, newdata)
    if (nrow(Z) < 2L) stop("newdata must have at least two rows.")
    X <- .align_channels(newdata, .model_channel_names(model))
    moment <- if (centered) stats::cov else function(x) crossprod(x) / (nrow(x) - 1L)
    A <- moment(X)
    observed <- measures(A, moment(Z), nrow(X) + as.integer(!centered))
    observed$reconstruction_rmse <- norm(X - unwhiten(model, Z), "F") / sqrt(length(X))
    observed$relative_drift <- if (is.null(training)) NA_real_ else
      norm(A - empirical, "F") / norm(empirical, "F")
    observed$reference_distance <- norm(A - S, "F") / norm(S, "F")
  }
  list(method = model$method, cov_estimator = model$cov_estimator,
       lambda = model$lambda, shrink_target = model$shrink_target,
       variance_retained = if (nrow(W) == ncol(W)) 1 else model$explained_var,
       reference = reference, training = training, observed = observed)
}

.check_diagnostic_model <- function(model) {
  if (!inherits(model, "whiten_model")) stop("Expected a fitted 'whiten_model'.")
  .ew_check(model)
  if (!is.matrix(model$cov) || !is.matrix(model$W) ||
      !all(dim(model$cov) == ncol(model$W))) {
    stop("Diagnostics require the fitted covariance and whitening matrix.")
  }
}

#' Compare principal components and retained subspaces across sessions
#'
#' Match components one to one by maximizing the sum of absolute cosines
#' between basis vectors. The comparison leaves both models unchanged.
#'
#' @param reference,candidate Fitted \code{\link{whiten_model}} objects
#'   using PCA or SVD on both sides, or PCA-cor on both sides. PCA-cor
#'   compares directions in standardized coordinates. Both models must
#'   use the same channels. If either model lacks channel names, the
#'   comparison uses channel positions.
#' @param gap_tol Relative eigenvalue gap in \code{[0, 1]} at or below
#'   which to flag a near tie. The default flags gaps of at most one percent.
#'
#' @details Divide each gap between adjacent eigenvalues by the larger
#'   eigenvalue of the pair and take the smaller relative gap for each
#'   component with two neighbors. This includes the first
#'   discarded component at a truncation boundary. Near ties can rotate
#'   individual axes within a stable subspace. A matching need not be unique.
#'   Principal angles describe the subspaces independently of sign and order.
#'   At full dimension both subspaces fill the input space, so inspect the
#'   component matches for changes in orientation.
#'
#' @return A list with the following elements.
#'   \item{matches}{Data frame of matched \code{reference} and
#'     \code{candidate} indices, \code{swapped} (different indices),
#'     \code{sign_flip} (negative dot product), signed \code{cosine},
#'     unsigned axis angle \code{angle_deg}, \code{reference_gap},
#'     \code{candidate_gap} and \code{near_tie} in either model.}
#'   \item{principal_angles_deg}{Principal angles in degrees, from smallest
#'     to largest, one per dimension of the smaller subspace.}
#'   \item{subspace_overlap}{Sum of squared principal cosines divided by
#'     the larger dimension. Identical subspaces score one.}
#'   \item{unmatched_reference, unmatched_candidate}{Unmatched indices when
#'     the retained dimensions differ.}
#'   \item{channel_matching}{Either \code{"name"} or \code{"position"}.}
#'
#' @seealso \code{\link{diagnose_whitening}}, \code{\link{whitening_patterns}}
#' @examples
#' set.seed(12)
#' x <- matrix(rnorm(600), 100, 6)
#' a <- whiten_model(x, method = "PCA", n_comp = 3, lambda = 0)
#' b <- whiten_model(x + 0.1 * matrix(rnorm(600), 100, 6),
#'                   method = "PCA", n_comp = 3, lambda = 0)
#' comparison <- diagnose_components(a, b)
#' comparison$matches
#' comparison$principal_angles_deg
#' @export
diagnose_components <- function(reference, candidate, gap_tol = 0.01) {
  .check_unit_interval(gap_tol, "gap_tol")
  basis <- function(model) {
    .check_diagnostic_model(model)
    U <- model$U
    if (!.is_reduction_method(model$method) || !is.matrix(U) ||
        !identical(dim(U), rev(dim(model$W))) || any(!is.finite(U))) {
      stop("Both models must have fitted PCA, SVD or PCA-cor components.")
    }
    labels <- .model_channel_names(model)
    idx <- .channel_order(.validate_channel_names(rownames(U), "U"), labels, "U")
    if (!is.null(idx)) U <- U[idx, , drop = FALSE]
    rownames(U) <- labels
    U
  }
  A <- basis(reference)
  B <- basis(candidate)
  if (xor(reference$method == "PCA-cor", candidate$method == "PCA-cor")) {
    stop("Compare PCA-cor with PCA-cor only. PCA and SVD use covariance coordinates.")
  }
  if (nrow(A) != nrow(B)) stop("Models must have the same number of channels.")
  idx <- .channel_order(rownames(B), rownames(A), "candidate")
  if (!is.null(idx)) B <- B[idx, , drop = FALSE]
  named <- !is.null(rownames(A)) && !is.null(rownames(B))

  dots <- crossprod(A, B)
  pairs <- .component_assignment(abs(dots))
  i <- pairs[, 1L]
  j <- pairs[, 2L]
  cosine <- pmax(-1, pmin(1, dots[pairs]))
  angles <- function(x) acos(ifelse(x >= 1 - 8 * .Machine$double.eps, 1, x)) * 180 / pi
  singular <- svd(dots, nu = 0L, nv = 0L)$d
  g1 <- .component_gaps(reference)[i]
  g2 <- .component_gaps(candidate)[j]
  matches <- data.frame(reference = i, candidate = j, swapped = i != j,
                        sign_flip = cosine < 0, cosine = cosine,
                        angle_deg = angles(abs(cosine)), reference_gap = g1,
                        candidate_gap = g2, near_tie = pmin(g1, g2) <= gap_tol)
  list(matches = matches, principal_angles_deg = angles(singular),
       subspace_overlap = min(1, sum(singular^2) / max(dim(dots))),
       unmatched_reference = setdiff(seq_len(ncol(A)), i),
       unmatched_candidate = setdiff(seq_len(ncol(B)), j),
       channel_matching = if (named) "name" else "position")
}

.component_gaps <- function(model) {
  ev <- model$D
  k <- nrow(model$W)
  if (length(ev) < ncol(model$W)) {
    # A partial decomposition omits the first excluded eigenvalue.
    target <- model$cov
    if (model$method == "PCA-cor") target <- stats::cov2cor(target)
    ev <- eigen(target, symmetric = TRUE, only.values = TRUE)$values[seq_len(k + 1L)]
  }
  n <- length(ev)
  gap <- 1 - pmax(0, ev[-1L]) / ev[-n]
  pmin(c(Inf, gap), c(gap, Inf))[seq_len(k)]
}

# Rectangular Hungarian assignment. The smaller set supplies the rows.
# Column 1 is a dummy root for each augmenting path.
.component_assignment <- function(similarity) {
  if (nrow(similarity) > ncol(similarity)) {
    pairs <- .component_assignment(t(similarity))[, 2:1, drop = FALSE]
    return(pairs[order(pairs[, 1L]), , drop = FALSE])
  }
  cost <- 1 - similarity
  m <- ncol(cost) + 1L
  owner <- integer(m)
  u <- numeric(nrow(cost))
  v <- numeric(m)
  for (i in seq_len(nrow(cost))) {
    owner[1L] <- i
    previous <- integer(m)
    seen <- logical(m)
    slack <- rep(Inf, m)
    j <- 1L
    while (owner[j] != 0L) {
      seen[j] <- TRUE
      row <- owner[j]
      free <- which(!seen)
      distance <- cost[row, free - 1L] - u[row] - v[free]
      better <- distance < slack[free]
      previous[free[better]] <- j
      slack[free[better]] <- distance[better]
      j <- free[which.min(slack[free])]
      step <- slack[j]
      u[owner[seen]] <- u[owner[seen]] + step
      v[seen] <- v[seen] - step
      slack[free] <- slack[free] - step
    }
    while (j != 1L) {
      owner[j] <- owner[previous[j]]
      j <- previous[j]
    }
  }
  rows <- seq_len(nrow(cost))
  unname(cbind(rows, match(rows, owner[-1L])))
}
