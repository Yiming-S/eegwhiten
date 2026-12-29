############################################################
# Euclidean / Riemannian alignment for batch EEG matrices
############################################################

#' Euclidean Alignment for EEG Matrices
#'
#' Aligns a list of raw EEG matrices or covariance matrices to a global
#' reference covariance. This avoids per-matrix independent whitening,
#' which can distort between-session/class covariance structure.
#'
#' @param X_list List of numeric matrices. Each element is either:
#'   raw data \code{[n_samples x n_channels]} or
#'   covariance \code{[n_channels x n_channels]}.
#' @param input Input interpretation:
#'   \code{"auto"}, \code{"raw"}, or \code{"cov"}.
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
#'
#' @return A list with:
#'   \item{aligned}{Aligned matrices.}
#'   \item{W}{Global alignment matrix \code{C_ref^{-1/2}}.}
#'   \item{reference_cov}{Reference covariance matrix \code{C_ref}.}
#'   \item{covariances}{Covariances used to estimate \code{C_ref}.}
#'   \item{centers}{List of per-matrix centering vectors actually subtracted
#'     (column means when \code{center = TRUE}, zeros otherwise; \code{NULL}
#'     entries for covariance input).}
#'   \item{input_type}{Resolved input type (\code{"raw"} or \code{"cov"}).}
#'   \item{mean_method}{Mean method used.}
#'   \item{model}{Alignment model object (class \code{"ea_model"}).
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
#' @export
euclidean_alignment <- function(X_list,
                                input = c("auto", "raw", "cov"),
                                mean_method = c("logeuclid", "riemann", "euclid"),
                                center = TRUE,
                                tol = 1e-6,
                                max_iter = 50,
                                eps = 1e-12,
                                trim = 0) {
  input <- match.arg(input)
  mean_method <- match.arg(mean_method)

  if (!is.list(X_list) || length(X_list) == 0L) {
    stop("X_list must be a non-empty list of matrices.")
  }
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("center must be TRUE or FALSE.")
  }
  .check_mean_controls(tol, max_iter, eps)
  max_iter <- as.integer(max_iter)

  ok_mat <- vapply(X_list, function(x) is.matrix(x) && is.numeric(x) && all(is.finite(x)), logical(1))
  if (!all(ok_mat)) stop("All elements in X_list must be finite numeric matrices.")

  # Auto-detect whether inputs look like covariance matrices
  if (input == "auto") {
    all_square <- all(vapply(X_list, function(x) nrow(x) == ncol(x), logical(1)))
    all_sym <- all(vapply(X_list, function(x) isTRUE(all.equal(x, t(x), tolerance = 1e-8)), logical(1)))
    input_type <- if (all_square && all_sym) "cov" else "raw"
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
    covariances <- Map(function(x, mu) {
      C <- crossprod(if (center) .center_cols(x, mu) else x) / (nrow(x) - 1)
      if (!is.null(channels)) dimnames(C) <- list(channels, channels)
      C
    }, X_list, centers)
  } else {
    covariances <- .prepare_covs(X_list)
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
    lapply(covariances, function(C) t(W_ref) %*% C %*% W_ref)
  }

  model <- structure(
    list(
      W = W_ref,
      reference_cov = C_ref,
      input_type = input_type,
      mean_method = mean_method,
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
    model = model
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
#' @param lambda Numeric in \code{[0, 1]}; optional shrinkage of the covariance
#'   toward a scaled identity for stability with short epochs.
#' @param eps Relative tolerance in \code{(0, 1)}. The smallest eigenvalue must
#'   exceed \code{eps} times the largest for spectral transforms.
#'
#' @return A list with:
#'   \item{Z}{Recentered data matrix.}
#'   \item{W}{Alignment matrix \code{reference^{-1/2}}.}
#'   \item{reference_cov}{Covariance that was mapped to the identity.}
#'   \item{center}{Column means subtracted (zeros if \code{center = FALSE}).}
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
recenter <- function(X, reference = NULL, center = TRUE, lambda = 0, eps = 1e-10) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X))) {
    stop("X must be a finite numeric matrix.")
  }
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("center must be TRUE or FALSE.")
  }
  .check_unit_interval(lambda, "lambda")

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
    C <- crossprod(Xc) / (nrow(Xc) - 1)
    if (lambda > 0) C <- .shrink_cov(C, lambda, target = "identity")
  } else {
    if (!is.matrix(reference) || !is.numeric(reference) ||
        nrow(reference) != p || ncol(reference) != p) {
      stop(sprintf("reference must be a %d x %d numeric matrix.", p, p))
    }
    C <- .prepare_covs(list(reference), channels)[[1L]]
    if (is.null(channels)) channels <- colnames(C)
    if (lambda > 0) C <- .shrink_cov(C, lambda, target = "identity")
  }

  names(mu) <- channels
  if (!is.null(channels)) dimnames(C) <- list(channels, channels)
  W <- .invsqrtm_spd(C, eps)
  Z <- Xc %*% W

  structure(
    list(Z = Z, W = W, reference_cov = C, center = mu),
    class = "recenter"
  )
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
#' @param newdata A numeric matrix or a list of numeric matrices. Named
#'   channels are matched to the fitted order when both sides have names.
#' @param ... Unused.
#'
#' @return Aligned matrix or list of aligned matrices.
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

  apply_one <- function(x) {
    if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x))) {
      stop("newdata must contain only finite numeric matrices.")
    }

    p <- ncol(object$W)
    if (identical(object$input_type, "raw")) {
      if (ncol(x) != p) {
        stop(sprintf("Raw matrix must have %d columns.", p))
      }
      x <- .align_channels(x, colnames(object$W))
      x_use <- if (isTRUE(object$center)) .center_cols(x, colMeans(x)) else x
      Z <- x_use %*% object$W
      if (is.null(colnames(Z))) colnames(Z) <- colnames(x)
      return(Z)
    }

    if (nrow(x) != p || ncol(x) != p) {
      stop(sprintf("Covariance matrix must be %d x %d.", p, p))
    }
    x <- .prepare_covs(list(x), colnames(object$W))[[1L]]
    t(object$W) %*% x %*% object$W
  }

  if (is.list(newdata)) {
    return(lapply(newdata, apply_one))
  }
  apply_one(newdata)
}

#' Inverse Transform for EA-Aligned Data
#'
#' @param model An \code{ea_model} object.
#' @param Z An aligned matrix (or list of aligned matrices).
#' @param center Optional vector of means to add back for raw data, or one
#'   vector per matrix in a list. Use the means of the actual data passed to
#'   \code{predict()}, or \code{ea$centers} for the original aligned list.
#'   Omitting this argument returns the centered signal when centering was used.
#'
#' @return Matrix (or list of matrices) mapped back from EA-aligned space.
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
  Z <- io$data

  A <- .sqrtm_spd(model$reference_cov, eps = model$eps)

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
      return(Map(apply_one, Z, center))
    }
    return(lapply(Z, apply_one, mu = center))
  }
  apply_one(Z, center)
}
