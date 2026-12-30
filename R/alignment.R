############################################################
# Euclidean / Riemannian alignment for batch EEG matrices
############################################################

# Compare the same channels on both axes before checking symmetry. Square
# raw data can have sample IDs on the rows instead of channel names.
.looks_like_covariance <- function(x) {
  if (!ncol(x) || nrow(x) != ncol(x)) return(FALSE)
  if (!is.null(rownames(x)) && !is.null(colnames(x)) &&
      setequal(rownames(x), colnames(x))) {
    x <- .align_cov_channels(x)
  }
  max(abs(x - t(x))) <= 1e-8 * max(abs(x))
}

.check_alignment_lambda <- function(lambda) {
  if (!is.null(dim(lambda))) stop("lambda must be a scalar.")
  .check_unit_interval(lambda, "lambda", allow_char_auto = TRUE)
}

.alignment_lambda_method <- function(lambda, method, target) {
  if (!is.character(lambda)) return(NA_character_)
  if (target == "diagonal") "ss" else method
}

# Xc has already been centered if requested. Match whiten_model's estimators
# while keeping the n - 1 denominator used by both alignment interfaces.
.raw_alignment_cov <- function(Xc, lambda, method, target) {
  C <- crossprod(Xc) / (nrow(Xc) - 1)
  if (is.character(lambda)) {
    lambda <- switch(method,
      oas = .lambda_oas_cov(C, nrow(Xc)),
      lw = .lambda_lw(Xc),
      ss = .lambda_ss(Xc)
    )
  }
  list(cov = .shrink_cov(C, lambda, target), lambda = lambda)
}

# A positive shrinkage intensity can rescue a singular covariance. Reject
# indefinite inputs before shrinkage can mask them, even for lambda = 1.
.alignment_cov_inputs <- function(covs, lambda, eps, expected = NULL,
                                  predict_p = NULL, auto_checked = FALSE,
                                  finite_error = "Each covariance must be a finite numeric matrix.") {
  if (is.character(lambda)) {
    stop("lambda = 'auto' requires raw samples. Use a numeric lambda for a supplied covariance or reference.")
  }
  shrink <- any(lambda > 0)
  # Check the original spectrum before changing basis for a named model.
  inputs <- .prepare_covs(covs, if (!shrink) expected, require_pd = !shrink,
                          predict_p = predict_p, auto_checked = auto_checked,
                          finite_error = finite_error)
  if (shrink) {
    # Keep the original indices for spectral diagnostics. A tighter
    # tolerance always uses eigenvalues, starting with the first trial.
    psd_eps <- min(eps, 1e-12)
    checked <- if (psd_eps < 1e-12) 0L else .pd_prefix(inputs)
    if (checked < length(inputs)) {
      .psd_thresholds(inputs, psd_eps, seq.int(checked + 1L, length(inputs)))
    }
    if (!is.null(expected)) inputs <- lapply(inputs, .align_cov_channels, expected = expected)
  }
  inputs
}

# Use the same trial-first covariance layout as tangent_space().
.ea_cov_slices <- function(x) {
  d <- dim(x)
  if (!is.numeric(x) || any(d == 0L) || d[2L] != d[3L]) {
    stop("A 3D covariance array must be numeric with nonempty shape [n, p, p].")
  }
  if (d[2L] == 1L) {
    out <- .as_cov_list(x)
  } else {
    out <- lapply(seq_len(d[1L]), function(i) x[i, , ])
  }
  names(out) <- dimnames(x)[[1L]]
  out
}

# For list callers keep each matrix in place. Array callers use two block
# products: [p, n*p] for the left factor and [n*p, p] for the right factor.
.ea_transform <- function(covs, W, as_array) {
  Wt <- t(W)
  n <- length(covs)
  if (!as_array) {
    out <- vector("list", n)
    names(out) <- names(covs)
    for (i in seq_along(covs)) out[[i]] <- Wt %*% covs[[i]] %*% W
    return(out)
  }
  p <- ncol(W)
  block <- unlist(covs, use.names = FALSE)
  dim(block) <- c(p, n * p)
  left <- Wt %*% block
  dim(left) <- c(p, p, n)
  rows <- aperm(left, c(3L, 1L, 2L))
  dim(rows) <- c(n * p, p)
  out <- rows %*% W
  dim(out) <- c(n, p, p)
  if (!is.null(names(covs)) || !is.null(colnames(W))) {
    dimnames(out) <- list(names(covs), colnames(W), colnames(W))
  }
  out
}

# Inputs have already been symmetrized. Only the diagonal needs a target.
.ea_shrink_covs <- function(covs, lambda, target) {
  if (lambda == 0) return(covs)
  p <- ncol(covs[[1L]])
  idx <- seq.int(1, p * p, by = p + 1)
  identity <- target == "identity"
  for (i in seq_along(covs)) {
    C <- covs[[i]]
    diagonal <- C[idx]
    C <- (1 - lambda) * C
    C[idx] <- if (identity) C[idx] + lambda * mean(diagonal) else diagonal
    covs[[i]] <- C
  }
  covs
}

#' Euclidean Alignment for EEG Matrices
#'
#' Aligns raw EEG matrices or covariance matrices to a global
#' reference covariance. This avoids per-matrix independent whitening,
#' which can distort between-session/class covariance structure.
#'
#' @param X_list List of numeric raw data matrices
#'   \code{[n_samples x n_channels]} or covariance matrices
#'   \code{[n_channels x n_channels]}. Covariances can also be supplied as
#'   an array \code{[n_trials, n_channels, n_channels]} with \code{input = "cov"}
#'   or \code{"auto"}. Each slice must pass the same checks as a list element.
#' @param input Input interpretation:
#'   \code{"auto"}, \code{"raw"}, or \code{"cov"}. Automatic detection
#'   treats square symmetric matrices as covariances after matching named
#'   axes. Specify \code{"raw"} for symmetric raw observations.
#' @param mean_method Reference covariance mean:
#'   \code{"riemann"}, \code{"logeuclid"}, or \code{"euclid"}.
#' @param center Logical; whether to center each raw matrix before covariance
#'   computation when \code{input = "raw"}. With \code{FALSE}, use the raw
#'   cross-product divided by \code{n - 1}. Named matrices are aligned to
#'   the first named matrix's channel order.
#' @param tol Tolerance for \code{"riemann"} mean convergence.
#' @param max_iter Maximum iterations for \code{"riemann"} mean.
#' @inheritParams spd_mean
#' @param eps Relative tolerance in \code{(0, 1)}. The smallest eigenvalue must
#'   exceed \code{eps} times the largest for spectral transforms.
#' @param lambda Shrinkage intensity in \code{[0, 1]} (default zero), or
#'   \code{"auto"} for a separate estimate from each raw matrix. Covariance
#'   inputs require a numeric intensity. Positive shrinkage allows
#'   positive-semidefinite inputs when the resulting reference and all
#'   matrices used in spectral transforms are positive-definite.
#' @param lambda_method Automatic estimator for the scaled identity target,
#'   either \code{"oas"} or \code{"lw"}.
#' @param shrink_target Shrink each covariance toward a scaled identity
#'   (\code{"identity"}) or its own diagonal (\code{"diagonal"}). Automatic
#'   shrinkage toward the diagonal uses the Schaefer-Strimmer estimator.
#'
#' @details Shrinkage precedes trimming and estimation of the shared
#'   reference. The fitted transform is applied to the original signals or
#'   covariances, so \code{predict()} and \code{inverse_ea()} use the same
#'   transformation as the training data.
#'
#' @return A list with:
#'   \item{aligned}{Aligned matrices in the input format. Array input preserves
#'     the trial dimension and its labels, including for a single trial.}
#'   \item{W}{Global alignment matrix \code{C_ref^{-1/2}}.}
#'   \item{reference_cov}{Reference covariance matrix \code{C_ref}.}
#'   \item{covariances}{List of covariances after any shrinkage, used to estimate \code{C_ref}.}
#'   \item{centers}{List of per-matrix centering vectors actually subtracted
#'     (column means when \code{center = TRUE}, zeros otherwise; \code{NULL}
#'     entries for covariance input).}
#'   \item{input_type}{Resolved input type (\code{"raw"} or \code{"cov"}).}
#'   \item{mean_method}{Mean method used.}
#'   \item{model}{Alignment model object (class \code{"ea_model"}).
#'     The model stores the per-matrix intensities in \code{lambda}, the
#'     automatic estimator in \code{lambda_method} (\code{NA} for numeric
#'     intensities) and the target in \code{shrink_target}.
#'     With positive \code{trim}, \code{model$trimming} stores the fraction,
#'     kept and dropped indices and distances to the initial mean.
#'     All input matrices are aligned regardless of trimming.}
#'
#' @family alignment
#' @seealso \code{\link{predict.ea_model}}, \code{\link{inverse_ea}},
#'   \code{\link{whiten_batch}} with \code{mode = "ea"}.
#'
#' @references
#' He, H., and Wu, D. (2020). Transfer learning for brain-computer interfaces:
#' A Euclidean space data alignment approach. IEEE Transactions on Biomedical
#' Engineering, 67(2), 399-410. \doi{10.1109/TBME.2019.2913914}
#'
#' @examples
#' set.seed(1)
#' X1 <- matrix(rnorm(200 * 6), 200, 6)
#' X2 <- matrix(rnorm(180 * 6), 180, 6)
#' ea <- euclidean_alignment(list(X1, X2), input = "raw",
#'                           mean_method = "logeuclid")
#' str(ea$aligned)
#'
#' C <- array(0, c(2, 6, 6))
#' C[1, , ] <- cov(X1)
#' C[2, , ] <- cov(X2)
#' fit <- euclidean_alignment(C, input = "cov", mean_method = "euclid")
#' Z <- predict(fit$model, C)
#' stopifnot(isTRUE(all.equal(inverse_ea(fit$model, Z), C)))
#'
#' @export
euclidean_alignment <- function(X_list,
                                input = c("auto", "raw", "cov"),
                                mean_method = c("logeuclid", "riemann", "euclid"),
                                center = TRUE,
                                tol = 1e-6,
                                max_iter = 50,
                                eps = 1e-12,
                                trim = 0,
                                lambda = 0,
                                lambda_method = c("oas", "lw"),
                                shrink_target = c("identity", "diagonal")) {
  input <- match.arg(input)
  mean_method <- match.arg(mean_method)
  .check_alignment_lambda(lambda)
  lambda_method <- match.arg(lambda_method)
  shrink_target <- match.arg(shrink_target)
  method <- .alignment_lambda_method(lambda, lambda_method, shrink_target)

  as_array <- !is.list(X_list) && length(dim(X_list)) == 3L
  if (as_array) {
    if (input == "raw") stop("For raw data, supply a list of matrices.")
    X_list <- .ea_cov_slices(X_list)
    input <- "cov"
  }
  if (!is.list(X_list) || length(X_list) == 0L) {
    stop("X_list must be a non-empty list of matrices.")
  }
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("center must be TRUE or FALSE.")
  }
  .check_mean_controls(tol, max_iter, eps)
  max_iter <- as.integer(max_iter)

  if (input != "cov") {
    ok_mat <- vapply(X_list, function(x) is.matrix(x) && is.numeric(x) && all(is.finite(x)), logical(1))
    if (!all(ok_mat)) stop("All elements in X_list must be finite numeric matrices.")
  }

  # Auto-detect whether inputs look like covariance matrices
  if (input == "auto") {
    all_cov <- all(vapply(X_list, .looks_like_covariance, logical(1)))
    input_type <- if (all_cov) "cov" else "raw"
  } else {
    input_type <- input
  }

  if (input_type == "raw") {
    p <- ncol(X_list[[1]])
    same_p <- all(vapply(X_list, function(x) ncol(x) == p, logical(1)))
    if (!same_p) stop("All raw matrices must have the same number of columns (channels).")

    if (!p || any(vapply(X_list, nrow, integer(1)) < 2L)) {
      stop("Each raw matrix must have at least 2 rows and 1 channel.")
    }
    channels <- NULL
    for (x in X_list) {
      channels <- .channel_names(x)
      if (!is.null(channels)) break
    }
    X_list <- lapply(X_list, .align_channels, expected = channels)
    centers <- lapply(X_list, function(x) {
      mu <- if (center) colMeans(x) else rep(0, p)
      names(mu) <- channels
      mu
    })
    estimates <- Map(function(x, mu) {
      if (!is.null(channels)) colnames(x) <- channels
      .raw_alignment_cov(if (center) .center_cols(x, mu) else x,
                         lambda, method, shrink_target)
    }, X_list, centers)
    covariances <- lapply(estimates, `[[`, "cov")
    intensities <- vapply(estimates, `[[`, numeric(1), "lambda")
  } else {
    originals <- .alignment_cov_inputs(
      X_list, lambda, eps, auto_checked = input == "auto",
      finite_error = "All elements in X_list must be finite numeric matrices."
    )
    covariances <- .ea_shrink_covs(originals, lambda, shrink_target)
    intensities <- rep(lambda, length(covariances))
    names(intensities) <- names(covariances)
    centers <- vector("list", length(covariances))
  }

  fit <- .fit_cov_reference(covariances, mean_method, tol, max_iter, eps, trim)
  C_ref <- fit$mean
  W_ref <- .invsqrtm_spd(C_ref, eps = eps)

  aligned <- if (input_type == "raw") {
    Map(function(x, mu) {
      x_use <- if (center) .center_cols(x, mu) else x
      x_use %*% W_ref
    }, X_list, centers)
  } else {
    .ea_transform(originals, W_ref, as_array)
  }

  model <- structure(
    list(
      W = W_ref,
      reference_cov = C_ref,
      input_type = input_type,
      mean_method = mean_method,
      lambda = intensities,
      lambda_method = method,
      shrink_target = shrink_target,
      center = center,
      tol = tol,
      max_iter = max_iter,
      eps = eps
    ),
    class = "ea_model"
  )
  model$trimming <- fit$trimming

  list(
    aligned = aligned,
    W = W_ref,
    reference_cov = C_ref,
    covariances = covariances,
    centers = centers,
    input_type = input_type,
    mean_method = mean_method,
    model = .ew_stamp(model)
  )
}

#' Recenter a single EEG matrix to the identity
#'
#' Whitens one data matrix by the inverse square root of its own covariance
#' (or a supplied reference covariance), mapping that covariance to the
#' identity. Applied independently to each session/subject, this is the
#' per-domain recentering at the heart of Euclidean Alignment (He and Wu,
#' 2020) and Riemannian recentering (Zanini et al., 2018). Every domain's mean
#' covariance is moved to a common point, which removes the bulk of
#' between-session / between-subject covariance shift before classification.
#'
#' Unlike \code{\link{euclidean_alignment}}, which applies a single shared
#' transform built from the grand-mean covariance, \code{recenter} aligns each
#' matrix by its own covariance, so each domain is individually whitened to the
#' identity.
#'
#' @param X Numeric matrix \code{[n_samples x n_channels]}.
#' @param reference Optional reference covariance \code{[p x p]}. If
#'   \code{NULL} (default), the covariance of \code{X} itself is used, mapping
#'   \code{X} to the identity.
#' @param center Logical; whether to subtract the column means before computing
#'   the covariance and before whitening. With \code{FALSE}, use the raw
#'   cross-product divided by \code{n - 1}.
#' @param lambda Numeric shrinkage in \code{[0, 1]} (default zero), or
#'   \code{"auto"} when estimating the covariance from \code{X}. A supplied
#'   \code{reference} requires numeric shrinkage. Positive shrinkage can make
#'   a rank-deficient positive-semidefinite reference invertible.
#' @inheritParams euclidean_alignment
#' @param eps Relative tolerance in \code{(0, 1)}. The smallest eigenvalue must
#'   exceed \code{eps} times the largest for spectral transforms.
#'
#' @details With shrinkage, the transform maps the regularized reference to
#'   identity. The empirical covariance of the output can differ from identity.
#'
#' @return A list with:
#'   \item{Z}{Recentered data matrix.}
#'   \item{W}{Alignment matrix \code{reference^{-1/2}}.}
#'   \item{reference_cov}{Covariance that was mapped to the identity.}
#'   \item{center}{Column means subtracted (zeros if \code{center = FALSE}).}
#'   \item{lambda}{Numeric intensity applied to the reference.}
#'   \item{lambda_method}{Automatic estimator or \code{NA} for numeric intensity.}
#'   \item{shrink_target}{Target used for shrinkage.}
#'
#' @references
#' He, H., and Wu, D. (2020). Transfer learning for brain-computer interfaces:
#' A Euclidean space data alignment approach. IEEE Transactions on Biomedical
#' Engineering, 67(2), 399-410. \doi{10.1109/TBME.2019.2913914}
#'
#' @family alignment
#' @seealso \code{\link{euclidean_alignment}}, \code{\link{whiten_batch}} with
#'   \code{mode = "recenter"}.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 6), 200, 6)
#' rc <- recenter(X)
#' diag(round(cov(rc$Z), 6))
#'
#' @export
recenter <- function(X, reference = NULL, center = TRUE, lambda = 0, eps = 1e-10,
                     lambda_method = c("oas", "lw"),
                     shrink_target = c("identity", "diagonal")) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X))) {
    stop("X must be a finite numeric matrix.")
  }
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("center must be TRUE or FALSE.")
  }
  .check_alignment_lambda(lambda)
  lambda_method <- match.arg(lambda_method)
  shrink_target <- match.arg(shrink_target)
  method <- .alignment_lambda_method(lambda, lambda_method, shrink_target)

  .check_spd_eps(eps)
  p <- ncol(X)
  if (!p || !nrow(X)) stop("X must have at least one row and one column.")
  channels <- .channel_names(X)
  mu <- if (center) colMeans(X) else rep(0, p)
  Xc <- if (center) .center_cols(X, mu) else X

  if (is.null(reference)) {
    if (nrow(X) < 2L) {
      stop("X must have at least 2 rows to estimate a covariance, or pass an explicit reference.")
    }
    estimate <- .raw_alignment_cov(Xc, lambda, method, shrink_target)
    C <- estimate$cov
    lambda <- estimate$lambda
  } else {
    if (!is.matrix(reference) || !is.numeric(reference) ||
        nrow(reference) != p || ncol(reference) != p) {
      stop(sprintf("reference must be a %d x %d numeric matrix.", p, p))
    }
    C <- .alignment_cov_inputs(list(reference), lambda, eps, channels)[[1L]]
    if (is.null(channels)) channels <- colnames(C)
    C <- .shrink_cov(C, lambda, target = shrink_target)
  }

  names(mu) <- channels
  if (!is.null(channels)) dimnames(C) <- list(channels, channels)
  W <- .invsqrtm_spd(C, eps)
  Z <- Xc %*% W

  model <- structure(
    list(Z = Z, W = W, reference_cov = C, center = mu,
         lambda = lambda, lambda_method = method, shrink_target = shrink_target),
    class = "recenter"
  )
  .ew_stamp(model)
}

#' Print a recentering model
#'
#' @param x A \code{recenter} object.
#' @param ... Unused.
#' @return The input object invisibly.
#' @export
#' @method print recenter
print.recenter <- function(x, ...) {
  cat("<recenter>\n")
  cat("  channels   :", ncol(x$W), "\n")
  cat("  samples    :", nrow(x$Z), "\n")
  cat("  centered   :", any(x$center != 0), "\n")
  invisible(x)
}

#' Apply a recentering model to new data
#'
#' @param object A \code{recenter} object.
#' @param newdata Numeric matrix with the same channels. Named columns are
#'   matched to the fitted channel order when both sides have names.
#' @param ... Unused.
#' @return Recentered data matrix.
#' @export
#' @method predict recenter
predict.recenter <- function(object, newdata, ...) {
  if (!inherits(object, "recenter")) stop("object must be a 'recenter' object.")
  .ew_check(object)
  if (!is.matrix(newdata) || !is.numeric(newdata) || any(!is.finite(newdata))) {
    stop("newdata must be a finite numeric matrix.")
  }
  p <- ncol(object$W)
  if (ncol(newdata) != p) {
    stop(sprintf("Mismatch: model expects %d channels, but newdata has %d.", p, ncol(newdata)))
  }
  newdata <- .align_channels(newdata, colnames(object$W))
  Xc <- .center_cols(newdata, object$center)
  Z <- Xc %*% object$W
  if (!is.null(colnames(newdata))) colnames(Z) <- colnames(newdata)
  Z
}

#' Print an EA model
#'
#' @param x An \code{ea_model} object.
#' @param ... Unused.
#' @return The input object invisibly.
#' @export
#' @method print ea_model
print.ea_model <- function(x, ...) {
  cat("<ea_model>\n")
  cat("  channels   :", ncol(x$W), "\n")
  cat("  input_type :", x$input_type, "\n")
  cat("  mean_method:", x$mean_method, "\n")
  cat("  centered   :", isTRUE(x$center), "\n")
  invisible(x)
}

#' Summarize an EA model
#'
#' @param object An \code{ea_model} object.
#' @param ... Unused.
#' @return The input object invisibly (prints reference-covariance conditioning).
#' @export
#' @method summary ea_model
summary.ea_model <- function(object, ...) {
  print(object)
  ev <- eigen(object$reference_cov, symmetric = TRUE, only.values = TRUE)$values
  ev <- ev[ev > 0]
  cond <- if (length(ev)) max(ev) / min(ev) else Inf
  cat("  ref cond   :", signif(cond, 4), "\n")
  invisible(object)
}

#' Apply an EA Model to New Data
#'
#' @param object An \code{ea_model} object returned by
#'   \code{euclidean_alignment()}.
#' @param newdata A numeric matrix or a list of numeric matrices. Covariance
#'   models also accept an array \code{[n_trials, n_channels, n_channels]}.
#'   Named channels are matched to the fitted order when both sides have names.
#'   With raw input and \code{center = TRUE}, each matrix must have at least
#'   two rows. Its own column means are subtracted before transformation.
#'   For one sample at a time, fit with \code{center = FALSE} and handle
#'   centering separately. Covariance inputs are transformed directly,
#'   without repeating the shrinkage used to estimate the reference.
#' @param ... Unused.
#'
#' @return Aligned data in the same format as the input matrix, list or array.
#'
#' @seealso \code{\link{euclidean_alignment}}, \code{\link{inverse_ea}}
#'
#' @examples
#' set.seed(1)
#' X1 <- matrix(rnorm(200 * 5), 200, 5)
#' X2 <- matrix(rnorm(180 * 5), 180, 5)
#' ea <- euclidean_alignment(list(X1, X2), input = "raw")
#' Z_new <- predict(ea$model, matrix(rnorm(100 * 5), 100, 5))
#'
#' @export
#' @method predict ea_model
predict.ea_model <- function(object, newdata, ...) {
  if (!inherits(object, "ea_model")) {
    stop("object must be an 'ea_model' object.")
  }
  .ew_check(object)

  W <- object$W
  p <- ncol(W)
  channels <- colnames(W)
  if (!identical(object$input_type, "raw")) {
    as_array <- !is.list(newdata) && length(dim(newdata)) == 3L
    single <- !as_array && !is.list(newdata)
    if (as_array) {
      newdata <- .ea_cov_slices(newdata)
    } else if (single) {
      newdata <- list(newdata)
    } else if (!is.null(dim(newdata))) {
      # Preserve the list semantics of lapply() for dimensioned lists.
      newdata <- lapply(newdata, identity)
    }
    if (!length(newdata)) return(newdata)
    covs <- .alignment_cov_inputs(
      newdata, object$lambda, object$eps, channels, predict_p = p,
      finite_error = "newdata must contain only finite numeric matrices."
    )
    out <- .ea_transform(covs, W, as_array)
    if (single) return(out[[1L]])
    return(out)
  }

  center <- isTRUE(object$center)
  apply_one <- function(x) {
    if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x))) {
      stop("newdata must contain only finite numeric matrices.")
    }
    if (ncol(x) != p) {
      stop(sprintf("Raw matrix must have %d columns.", p))
    }
    if (center && nrow(x) < 2L) {
      stop("EA with center = TRUE requires at least 2 rows in each raw matrix.")
    }
    x <- .align_channels(x, channels)
    x_use <- if (center) .center_cols(x, colMeans(x)) else x
    Z <- x_use %*% W
    if (is.null(colnames(Z))) colnames(Z) <- colnames(x)
    Z
  }
  if (is.list(newdata)) return(lapply(newdata, apply_one))
  apply_one(newdata)
}

#' Inverse Transform for EA-Aligned Data
#'
#' @param model An \code{ea_model} object.
#' @param Z An aligned matrix or list of aligned matrices. Covariance models
#'   also accept an aligned array \code{[n_trials, n_channels, n_channels]}.
#' @param center Optional vector of means to add back for raw data, or one
#'   vector per matrix in a list. Use the means of the actual data passed to
#'   \code{predict()}, or \code{ea$centers} for the original aligned list.
#'   When both lists have names, the same unique, nonempty trial IDs must
#'   appear in both. Centers are matched to the order of \code{Z} by ID.
#'   If either list is unnamed, supply centers in the same order as \code{Z}.
#'   Omitting this argument returns the centered signal when centering was used.
#'
#' @return Reconstructed data in the same format as the input matrix, list or array.
#'
#' @details The deprecated argument order \code{inverse_ea(Z, model)} is still
#'   accepted (with a warning) for backward compatibility.
#'
#' @family inverse transforms
#' @seealso \code{\link{euclidean_alignment}}, \code{\link{predict.ea_model}}
#'
#' @examples
#' set.seed(1)
#' X1 <- matrix(rnorm(200 * 5), 200, 5)
#' X2 <- matrix(rnorm(180 * 5), 180, 5)
#' ea <- euclidean_alignment(list(X1, X2), input = "raw", center = TRUE)
#' Z1 <- predict(ea$model, X1)
#' X1_rec <- inverse_ea(ea$model, Z1, center = colMeans(X1))
#' X_list_rec <- inverse_ea(ea$model, ea$aligned, center = ea$centers)
#'
#' @export
inverse_ea <- function(model, Z, center = NULL) {
  io <- .order_model_first(model, Z, "ea_model", "inverse_ea")
  model <- io$model
  .ew_check(model)
  Z <- io$data

  A <- .sqrtm_spd(model$reference_cov, eps = model$eps)
  if (identical(model$input_type, "cov") && !is.list(Z) && length(dim(Z)) == 3L) {
    covs <- .ea_cov_slices(Z)
    if (is.list(center) && length(center) != length(covs)) {
      stop("Provide one center vector for every matrix in Z.")
    }
    if (!all(is.finite(Z))) stop("Z must contain only finite numeric matrices.")
    p <- ncol(A)
    if (dim(Z)[2L] != p) stop(sprintf("Aligned covariance must be %d x %d.", p, p))
    if (!is.null(dimnames(Z))) covs <- lapply(covs, .align_cov_channels, colnames(A), "Z")
    x <- .ea_transform(covs, A, TRUE)
    return((x + aperm(x, c(1L, 3L, 2L))) / 2)
  }

  apply_one <- function(z, mu) {
    if (!is.matrix(z) || !is.numeric(z) || any(!is.finite(z))) {
      stop("Z must contain only finite numeric matrices.")
    }

    p <- ncol(model$W)
    if (identical(model$input_type, "raw")) {
      if (ncol(z) != p) {
        stop(sprintf("Aligned raw matrix must have %d columns.", p))
      }
      z <- .align_channels(z, colnames(A), "Z")
      x <- z %*% A
      if (is.null(colnames(x))) colnames(x) <- colnames(z)
      if (!is.null(mu)) {
        if (!is.numeric(mu) || !is.null(dim(mu)) || length(mu) != p || any(!is.finite(mu))) {
          stop("center must be a finite numeric vector with length ncol(model$W).")
        }
        idx <- .channel_order(.validate_channel_names(names(mu), "center"), colnames(x), "center")
        if (!is.null(idx)) mu <- mu[idx]
        x <- sweep(x, 2, mu, "+")
      }
      return(x)
    }

    if (nrow(z) != p || ncol(z) != p) {
      stop(sprintf("Aligned covariance must be %d x %d.", p, p))
    }
    z <- .align_cov_channels(z, colnames(A), "Z")
    .symmetrize(t(A) %*% z %*% A)
  }

  if (is.list(Z)) {
    if (is.list(center)) {
      if (length(center) != length(Z)) stop("Provide one center vector for every matrix in Z.")
      if (identical(model$input_type, "raw") &&
          !is.null(names(Z)) && !is.null(names(center))) {
        ids <- names(Z)
        if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids) ||
            !setequal(ids, names(center))) {
          stop("Z and center must have the same unique, nonempty trial IDs.")
        }
        center <- center[match(ids, names(center))]
      }
      return(Map(apply_one, Z, center))
    }
    return(lapply(Z, apply_one, mu = center))
  }
  apply_one(Z, center)
}
