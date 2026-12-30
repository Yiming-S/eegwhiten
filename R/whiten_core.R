############################################################
# FILENAME: whiten_core.R
# DESCRIPTION: Core whitening API for EEG data
# UPDATES: Added Regularization (lambda) and Dim Reduction (n_comp)
############################################################

#' Fit a whitening matrix from a covariance matrix
#'
#' Compute a whitening matrix \code{W} from a covariance matrix.
#' For a rank-deficient covariance, use positive shrinkage or request
#' a reduction with PCA, PCA-cor or SVD to retain only positive directions.
#'
#' @param Sigma Symmetric positive-semidefinite covariance matrix.
#' @param method Whitening method.
#'   Underscore aliases \code{"ZCA_cor"} and \code{"PCA_cor"} are also accepted.
#' @param n_comp Integer (optional); Number of components to keep
#'   (for PCA/PCA-cor/SVD).
#' @param var_threshold Numeric in (0, 1]; cumulative explained variance
#'   threshold used to choose \code{n_comp} automatically for
#'   \code{"PCA"}, \code{"PCA-cor"}, and \code{"SVD"}.
#' @param lambda Numeric in [0, 1]; optional shrinkage applied directly to
#'   \code{Sigma} toward a scaled identity target before whitening.
#' @param eig_method Eigen solver backend; one of \code{"auto"},
#'   \code{"base"}, or \code{"rspectra"}. Automatic selection considers
#'   \pkg{RSpectra} for at least 48 variables when retaining at most half
#'   by count. Small, near-full and numerically borderline problems use
#'   \code{eigen()}. An explicit \code{"rspectra"} requires the package.
#' @param fast Logical; if \code{TRUE}, allow faster approximate settings
#'   for iterative eigensolvers.
#' @param sign_reference Optional reference vectors used for stable component
#'   sign orientation in \code{"PCA"}, \code{"PCA-cor"}, and \code{"SVD"}.
#'   Supply a finite numeric matrix with one row per channel and at least
#'   one column, such as a previous fit's \code{U}. Rows match by channel
#'   name when both sides are named, otherwise by position. Columns match
#'   by position. Missing or orthogonal directions use the largest absolute
#'   coefficient to determine the sign.
#'
#' @return Whitening matrix \code{W}.
#'
#' @seealso \code{\link{whiten_model}} for the full fit/transform workflow,
#'   \code{\link{whiten_matrix}} for one-shot whitening.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 8), 200, 8)
#' S <- cov(X)
#' W <- whiten_fit(S, method = "PCA", n_comp = 4, lambda = 0.1)
#' dim(W)
#'
#' @export
whiten_fit <- function(Sigma,
                       method = c("SVD", "ZCA", "ZCA-cor",
                                  "PCA", "PCA-cor", "Cholesky"),
                       n_comp = NULL,
                       var_threshold = NULL,
                       lambda = 0,
                       eig_method = c("auto", "base", "rspectra"),
                       fast = FALSE,
                       sign_reference = NULL) {
  if (length(method) > 1L) method <- method[[1L]]
  method <- .normalize_whiten_method(method)
  eig_method <- match.arg(eig_method)
  .check_var_threshold(var_threshold)
  .check_unit_interval(lambda, "lambda")
  if (!is.logical(fast) || length(fast) != 1L || is.na(fast)) {
    stop("fast must be TRUE or FALSE.")
  }
  is_reduction <- .is_reduction_method(method)

  if (!is.null(n_comp)) {
    if (!is.numeric(n_comp) || length(n_comp) != 1L || !is.finite(n_comp)) {
      stop("n_comp must be a single finite numeric value.")
    }
    if (n_comp != floor(n_comp) || n_comp < 1L || n_comp > .Machine$integer.max) {
      stop("n_comp must be a positive integer.")
    }
    n_comp <- as.integer(n_comp)
  }
  if (!is.null(n_comp) && !is.null(var_threshold)) {
    stop("Specify only one of n_comp or var_threshold.")
  }

  Sigma <- .align_cov_channels(Sigma, what = "Sigma")
  if (!is_reduction) {
    if (!is.null(n_comp)) warning("n_comp is ignored for ZCA/ZCA-cor/Cholesky.")
    if (!is.null(var_threshold)) warning("var_threshold is ignored for ZCA/ZCA-cor/Cholesky.")
    n_comp <- var_threshold <- NULL
  }
  if (!is.null(n_comp) && n_comp > ncol(Sigma)) {
    stop("n_comp must be between 1 and ncol(Sigma).")
  }
  if (lambda > 0) {
    # Shrinkage can restore rank, but should not mask an indefinite input.
    .check_symmetric_pd(Sigma, require_pd = FALSE, return_eigen = FALSE)
    # eigen() and chol() read opposite triangles. For nonzero skew within
    # tolerance, use exactly the same triangle as the original rank test.
    # For a single small matrix the extra factorization costs more than
    # the eigenvalue check it would replace.
    if (ncol(Sigma) < 16L || !identical(Sigma, t(Sigma)) || .pd_prefix(list(Sigma)) == 0L) {
      ev <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
      if (min(ev) < -max(ev) * .PD_REL_TOL) stop("Sigma must be positive semidefinite.")
    }
  }
  .fit_cov_transform(.shrink_cov(Sigma, lambda), method, n_comp, var_threshold,
                     eig_method, fast, sign_reference, lambda, inverse = FALSE)$W
}

# The initial fit, low-level covariance API and incremental update share the
# same rank, component-selection and sign rules. S already includes shrinkage.
.fit_cov_transform <- function(S, method, n_comp, var_threshold, eig_method,
                               fast, sign_reference, lambda, inverse = TRUE) {
  # Cholesky always needs the full spectrum for the numerical rank check.
  # Its target is S itself, so reuse the result of the initial validation.
  cholesky <- method == "Cholesky"
  ev <- .check_symmetric_pd(S, require_pd = cholesky, return_eigen = cholesky)
  d <- ncol(S)
  reduce <- .is_reduction_method(method)
  use_cor <- method %in% c("PCA-cor", "ZCA-cor")
  if (use_cor && any(diag(S) <= 0)) {
    stop("Correlation whitening requires positive channel variances.")
  }
  target <- if (use_cor) .correlation_target(S) else S
  # A partial decomposition is sufficient only when the unobserved spectrum
  # is known to be positive. A conservative margin protects borderline ranks.
  partial <- reduce && !is.null(n_comp) && lambda < 1 &&
    .partial_solver(d, n_comp, eig_method) && .pd_prefix(list(target)) == 1L
  if (!cholesky) {
    dec <- .eigen_spd(target, k = if (partial) n_comp else d,
                      method = eig_method, fast = fast)
    ev <- dec$values
  }
  cutoff <- max(ev) * .PD_REL_TOL
  rank <- sum(ev > cutoff)
  if (max(ev) <= 0 || min(ev) < -cutoff || rank == 0L) {
    stop("Covariance must be positive-definite on the retained subspace.")
  }
  if (rank < length(ev) && (!reduce || (is.null(n_comp) && is.null(var_threshold)))) {
    stop("Covariance must be positive-definite. Use shrinkage or select fewer components.")
  }
  explained <- NA_real_
  if (reduce) {
    if (!is.null(var_threshold)) {
      n_comp <- .n_comp_from_threshold(ev[seq_len(rank)], var_threshold)
    }
    if (is.null(n_comp)) n_comp <- d
    if (n_comp > rank) {
      stop(sprintf("n_comp exceeds the numerical rank (%d). Reduce n_comp or use shrinkage.", rank))
    }
    explained <- min(1, .explained_ratio(ev, n_comp, total = sum(diag(target))))
  }
  cond <- max(ev) / ev[if (reduce) n_comp else d]
  if (lambda == 0 && cond > 1e8) {
    warning(sprintf("Covariance is ill-conditioned (condition number ~ %.3e); consider lambda > 0.", cond))
  }

  # The validation flag is local to this call. Never mark a rank-deficient
  # covariance stored in a model as positive-definite.
  checked <- S
  attr(checked, ".checked_spd") <- TRUE
  args <- list(Sigma = checked, returnW = TRUE, PhiPsi = FALSE, return_decomp = inverse)
  if (reduce) {
    args$n_comp <- n_comp
    args$sign_ref <- sign_reference
  }
  if (method != "Cholesky") {
    args$precomp <- dec
    args$eig_method <- eig_method
    args$fast <- fast
  }
  result <- do.call(.method_to_function(method), args)
  list(W = result$W, decomp = result$decomp, n_comp = n_comp,
       explained_var = explained, cov = S)
}

#' Fit a whitening model for EEG data
#'
#' The input matrix \code{X} is assumed to have trials/epochs in rows
#' and channels or features in columns. This function estimates
#' a centering vector and a whitening matrix, optionally using
#' regularization (shrinkage) and dimensionality reduction.
#'
#' @param X Numeric matrix [n_trials x n_channels].
#' @param center Logical; whether to subtract column means before
#'   computing the covariance.
#' @param method Whitening method; one of \code{"SVD"}, \code{"ZCA"},
#'   \code{"ZCA-cor"}, \code{"PCA"}, \code{"PCA-cor"}, \code{"Cholesky"}.
#'   Underscore aliases \code{"ZCA_cor"} and \code{"PCA_cor"} are also accepted.
#' @param n_comp Integer (optional); Number of components to keep.
#'   Only applicable for "PCA", "PCA-cor", and "SVD".
#' @param var_threshold Numeric in (0, 1]; cumulative explained variance
#'   threshold for automatic component selection. Ignored by non-reduction
#'   methods.
#' @param lambda Numeric in [0, 1] for covariance shrinkage, or \code{"auto"}
#'   for unweighted empirical covariance. Zero leaves the estimate unchanged
#'   and one gives full shrinkage. For \code{"regularized_tyler"}, supply
#'   a number in (0, 1] and use \code{shrink_target = "identity"}.
#' @param lambda_method Method used when \code{lambda = "auto"}.
#'   One of \code{"oas"} or \code{"lw"}.
#' @param shrink_target Covariance shrinkage target; one of \code{"identity"}
#'   (shrink toward a scaled identity \code{(tr(S)/d) I}, the default) or
#'   \code{"diagonal"} (shrink correlations toward zero while preserving the
#'   per-channel variances \code{diag(S)}). \code{lambda = "auto"} works with
#'   both: it uses Ledoit-Wolf / OAS for the identity target and the
#'   scale-invariant Schaefer-Strimmer intensity for the diagonal target
#'   (\code{lambda_method} is then ignored).
#' @param na_action How to handle non-finite values in \code{X}; one of
#'   \code{"error"} (default) or \code{"omit"} (drop offending rows/trials with
#'   a warning).
#' @param sample_weight Optional non-negative sample weights with length
#'   \code{nrow(X)}.
#' @param cov_estimator One of \code{"empirical"}, \code{"mcd"},
#'   \code{"tyler"} or \code{"regularized_tyler"}. Both Tyler estimators
#'   require \code{center = TRUE}.
#' @param tyler_tol Relative Frobenius tolerance for the Tyler iterations.
#' @param tyler_max_iter Maximum number of Tyler iterations.
#' @param tyler_eps Numerical floor for squared Mahalanobis distances in
#'   the Tyler iterations. Regularized Tyler uses unit-length directions.
#' @param eig_method Eigen solver backend; one of \code{"auto"},
#'   \code{"base"}, or \code{"rspectra"}. Automatic selection considers
#'   \pkg{RSpectra} for at least 48 variables when retaining at most half
#'   by count. Small, near-full and numerically borderline problems use
#'   \code{eigen()}. An explicit \code{"rspectra"} requires the package.
#' @param fast Logical; if \code{TRUE}, allow faster approximate settings
#'   for iterative eigensolvers.
#' @param sign_reference Optional reference vectors used for stable component
#'   sign orientation in \code{"PCA"}, \code{"PCA-cor"}, and \code{"SVD"}.
#'   Supply a finite numeric matrix with one row per channel and at least
#'   one column, such as a previous fit's \code{U}. Rows match by channel
#'   name when both sides are named, otherwise by position. Columns match
#'   by position. Missing or orthogonal directions use the largest absolute
#'   coefficient to determine the sign.
#'
#' @details With a rank-deficient covariance, use shrinkage or specify
#'   \code{n_comp} or \code{var_threshold} for PCA, PCA-cor or SVD.
#'   Only directions above the numerical rank tolerance can be retained.
#'   Correlation-based methods require positive variances.
#'
#'   For short windows with more channels than observations,
#'   \code{"regularized_tyler"} starts at the identity, shrinks each Tyler
#'   update toward the identity by \code{lambda}, then normalizes the trace
#'   to the number of channels (Chen, Wiesel and Hero, 2011, equations 8-9).
#'   This completes the shrinkage step. In contrast, \code{"tyler"} applies
#'   the supplied shrinkage once after estimating the scatter.
#'
#'   The published iteration estimates shape for centered elliptical data.
#'   This implementation subtracts the weighted mean and uses normalized
#'   sample weights in the iteration. Zero-weight rows do not contribute.
#'   Regularized Tyler skips zero-length centered rows with a warning and
#'   requires positive total variance. Both Tyler estimators recover scale
#'   using the weighted median of positive squared Mahalanobis distances
#'   divided by the median of a chi-squared distribution with one degree
#'   of freedom per channel. This Gaussian calibration restores measurement
#'   units. The empirical covariance of transformed data can differ from
#'   the identity.
#'
#' @return A \code{whiten_model} with the fitted transform, \code{channel_names}
#'   (NULL for positional matching) and \code{kept_rows} (original row indices
#'   of the initial training data retained after omission). For both Tyler
#'   estimators, \code{tyler_converged} and \code{tyler_iterations} record
#'   the convergence status and iteration count. If the iteration limit is
#'   reached without convergence, the final iterate is returned with a warning.
#'   Centered empirical fits store \code{stat_scatter} for stable updates.
#'   Fitted models carry an integer \code{eegwhiten_schema} attribute.
#'   Prediction, inversion and updates accept older unmarked models and
#'   reject unsupported formats. The format number is independent of the
#'   package version. Keep the fitted model with its transformed data,
#'   including the original model when updating it online.
#'
#' @references Chen, Y., Wiesel, A. and Hero, A. O. III (2011).
#'   Robust Shrinkage Estimation of High-Dimensional Covariance Matrices.
#'   \emph{IEEE Transactions on Signal Processing}, 59(9), 4097-4107.
#'   \doi{10.1109/TSP.2011.2138698}
#'
#' @seealso \code{\link{predict.whiten_model}} to apply the model,
#'   \code{\link{unwhiten}} for inverse transforms,
#'   \code{\link{whiten_fit}} for the low-level API,
#'   \code{\link{whiten_matrix}} for one-shot whitening,
#'   \code{\link{diagnose_whitening}} for model diagnostics and
#'   \code{\link{diagnose_components}} for comparing two PCA fits.
#'
#' @examples
#' set.seed(42)
#' X_train <- matrix(rnorm(300 * 16), 300, 16)
#' colnames(X_train) <- paste0("Ch", 1:16)
#'
#' m <- whiten_model(X_train, method = "PCA", var_threshold = 0.95,
#'                   lambda = "auto")
#' Z <- predict(m, X_train)
#' print(m)
#'
#' short <- whiten_model(X_train[1:10, ], method = "ZCA",
#'                       cov_estimator = "regularized_tyler", lambda = 0.3)
#' short$tyler_converged
#'
#' @export
whiten_model <- function(X, center = TRUE,
                         method = c("SVD", "ZCA", "ZCA-cor",
                                    "PCA", "PCA-cor", "Cholesky"),
                         n_comp = NULL,
                         var_threshold = NULL,
                         lambda = "auto",
                         lambda_method = c("oas", "lw"),
                         sample_weight = NULL,
                         cov_estimator = c("empirical", "mcd", "tyler", "regularized_tyler"),
                         tyler_tol = 1e-6,
                         tyler_max_iter = 200,
                         tyler_eps = 1e-6,
                         eig_method = c("auto", "base", "rspectra"),
                         fast = FALSE,
                         sign_reference = NULL,
                         shrink_target = c("identity", "diagonal"),
                         na_action = c("error", "omit")) {
  if (length(method) > 1L) method <- method[[1L]]
  method <- .normalize_whiten_method(method)
  lambda_method <- match.arg(lambda_method)
  shrink_target <- match.arg(shrink_target)
  na_action <- match.arg(na_action)
  cov_estimator <- match.arg(cov_estimator)
  eig_method <- match.arg(eig_method)
  if (!is.logical(fast) || length(fast) != 1L || is.na(fast)) {
    stop("fast must be TRUE or FALSE.")
  }
  is_reduction <- .is_reduction_method(method)
  .check_var_threshold(var_threshold)

  input <- .prepare_whiten_rows(X, sample_weight, na_action)
  channel_names <- .channel_names(X)
  X <- input$X
  sample_weight <- input$weights
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("center must be TRUE or FALSE.")
  }

  n <- nrow(X)
  d <- ncol(X)

  if (n <= 1L) {
    stop("X must have at least 2 rows to estimate covariance.")
  }
  if (d <= 1L) {
    stop("X must have more than one column.")
  }

  .check_unit_interval(lambda, "lambda", allow_char_auto = TRUE)
  lambda_auto <- is.character(lambda)
  internal_shrinkage <- cov_estimator == "regularized_tyler"
  if (internal_shrinkage && (lambda_auto || lambda == 0)) {
    stop("cov_estimator='regularized_tyler' requires a numeric lambda in (0, 1].")
  }
  if (internal_shrinkage && shrink_target != "identity") {
    stop("cov_estimator='regularized_tyler' requires shrink_target='identity'.")
  }
  sample_weight <- .validate_sample_weight(sample_weight, n, allow_null = TRUE)
  if (lambda_auto && !is.null(sample_weight)) {
    stop("lambda='auto' is not supported with sample_weight. Set a numeric lambda in [0, 1].")
  }
  if (lambda_auto && cov_estimator != "empirical") {
    stop("lambda='auto' is only supported with cov_estimator='empirical'.")
  }

  # Validation for n_comp
  if (!is.null(n_comp)) {
    if (!is.numeric(n_comp) || length(n_comp) != 1L || !is.finite(n_comp)) {
      stop("n_comp must be a single finite numeric value.")
    }
    if (n_comp != floor(n_comp) || n_comp > .Machine$integer.max) {
      stop("n_comp must be an integer.")
    }
    n_comp <- as.integer(n_comp)
    if (n_comp < 1L || n_comp > d) {
      stop("n_comp must be between 1 and ncol(X).")
    }
  }
  if (!is.null(n_comp) && !is.null(var_threshold)) {
    stop("Specify only one of n_comp or var_threshold.")
  }
  if (!is_reduction) {
    if (!is.null(n_comp)) {
      warning("n_comp is ignored for ZCA/ZCA-cor/Cholesky. Use PCA/PCA-cor/SVD for dimension reduction.")
      n_comp <- NULL
    }
    if (!is.null(var_threshold)) {
      warning("var_threshold is ignored for ZCA/ZCA-cor/Cholesky.")
      var_threshold <- NULL
    }
  }
  if (!is.null(sign_reference)) {
    if (!is_reduction) {
      warning("sign_reference is ignored for ZCA/ZCA-cor/Cholesky.")
      sign_reference <- NULL
    } else {
      sign_reference <- .align_sign_reference(sign_reference, d, channel_names)
      # Already in training order. Synthetic V1, V2, ... labels below are
      # for display only and must not trigger a second name match.
      rownames(sign_reference) <- NULL
    }
  }

  # Ensure column names exist
  if (is.null(colnames(X))) {
    colnames(X) <- paste0("V", seq_len(d))
  }

  # 1. Covariance estimation
  cov_fit <- .estimate_covariance(
    X,
    center = center,
    sample_weight = sample_weight,
    cov_estimator = cov_estimator,
    tyler_tol = tyler_tol,
    tyler_max_iter = tyler_max_iter,
    tyler_eps = tyler_eps,
    lambda = lambda
  )
  mu <- cov_fit$mean
  names(mu) <- colnames(X)

  # 2. Optional shrinkage
  S <- cov_fit$cov
  # Estimator actually used for lambda='auto' (the diagonal target ignores
  # lambda_method and uses Schaefer-Strimmer); reported in the model metadata.
  lambda_method_used <- if (shrink_target == "diagonal") "ss" else lambda_method
  if (lambda_auto) {
    if (lambda_method_used == "oas") {
      lambda <- .lambda_oas_cov(S, n)
    } else {
      Xc <- if (center) .center_cols(X, mu) else X
      lambda <- if (lambda_method_used == "ss") .lambda_ss(Xc) else .lambda_lw(Xc)
    }
  }
  if (!internal_shrinkage) S <- .shrink_cov(S, lambda, target = shrink_target)
  fit <- .fit_cov_transform(S, method, n_comp, var_threshold, eig_method,
                            fast, sign_reference, lambda)
  W <- fit$W
  decomp <- fit$decomp
  if (is_reduction) rownames(decomp$U) <- channel_names
  inv_tW <- if (!is.null(decomp$inv_tW)) decomp$inv_tW else .pinv(t(W))
  sign_basis <- if (!is.null(decomp$U)) decomp$U else NULL

  model <- structure(
    list(
      W      = W,
      Wt     = t(W),
      center = mu,
      center_enabled = center,
      channel_names = channel_names,
      kept_rows = input$kept_rows,
      method = method,
      n_comp = fit$n_comp,
      var_threshold = var_threshold,
      explained_var = fit$explained_var,
      lambda = lambda,
      lambda_input = if (lambda_auto) "auto" else as.character(lambda),
      lambda_method = if (lambda_auto) lambda_method_used else NA_character_,
      shrink_target = shrink_target,
      eig_method = eig_method,
      fast = fast,
      cov_estimator = cov_estimator,
      tyler_converged = cov_fit$tyler_converged,
      tyler_iterations = cov_fit$tyler_iterations,
      sample_weighted = !is.null(sample_weight),
      U = decomp$U,
      D = decomp$D,
      inv_tW = inv_tW,
      sign_basis = sign_basis,
      cov = S,
      n_obs = n,
      stat_sum_w = cov_fit$sum_w,
      stat_sum_w2 = cov_fit$sum_w2,
      stat_sum_x = cov_fit$sum_x,
      stat_sum_xx = cov_fit$sum_xx,
      stat_scatter = cov_fit$scatter,
      update_count = 0L,
      dim_in = d,
      dim_out = nrow(W)
    ),
    class = "whiten_model"
  )
  .ew_stamp(model)
}

#' Apply a whitening model to new EEG data
#'
#' @param object A \code{whiten_model} object.
#' @param newdata Numeric matrix with the same number of columns
#'   as the data used to fit the model. If both matrices have explicit channel
#'   names, the columns are matched to the training order. Otherwise columns
#'   are matched by position.
#' @param self_center Logical; if \code{TRUE}, center \code{newdata} by its own
#'   column means instead of the stored training mean. This is useful for
#'   cross-session / cross-subject transfer where the test data has shifted
#'   relative to the training distribution. Ignored when the model was fitted
#'   with \code{center = FALSE}. Otherwise requires at least two rows.
#'   The batch mean is attached as \code{attr(Z, "whiten_center")} for inversion.
#' @param ... Unused.
#' @param recenter Deprecated; use \code{self_center}.
#'
#' @return Whitened data matrix (possibly with reduced dimensions).
#'
#' @seealso \code{\link{whiten_model}}, \code{\link{unwhiten}}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 8), 200, 8)
#' m <- whiten_model(X, method = "ZCA", lambda = 0.1)
#' Z <- predict(m, X)
#' dim(Z)
#'
#' @export
#' @method predict whiten_model
predict.whiten_model <- function(object, newdata, self_center = FALSE, ..., recenter = NULL) {
  if (!inherits(object, "whiten_model")) stop("object must be a 'whiten_model'.")
  .ew_check(object)
  if (!is.null(recenter)) {
    warning("The 'recenter' argument is deprecated; use 'self_center'.", call. = FALSE)
    self_center <- recenter
  }
  if (!is.matrix(newdata)) stop("newdata must be a matrix.")
  if (!is.numeric(newdata)) stop("newdata must be a numeric matrix.")
  if (any(!is.finite(newdata))) stop("newdata must contain only finite values.")
  if (!is.logical(self_center) || length(self_center) != 1L || is.na(self_center)) {
    stop("self_center must be TRUE or FALSE.")
  }

  d <- length(object$center)
  if (ncol(newdata) != d) {
    stop(sprintf("Mismatch: Model expects %d columns, but newdata has %d.", d, ncol(newdata)))
  }

  newdata <- .align_channels(newdata, .model_channel_names(object))
  if (isTRUE(object$center_enabled) && self_center && nrow(newdata) < 2L) {
    stop("self_center = TRUE requires at least 2 rows. Use the training mean for single samples.")
  }

  # Center using stored mean (skip if centering was disabled).
  # self_center = TRUE uses the new data's own column means instead.
  Xc <- if (isTRUE(object$center_enabled)) {
    mu <- if (self_center) colMeans(newdata) else object$center
    .center_cols(newdata, mu)
  } else {
    newdata
  }

  # Z = centered X times whitening matrix
  Wt <- if (!is.null(object$Wt)) object$Wt else t(object$W)
  Z <- Xc %*% Wt

  # Update column names based on output dimension
  k <- ncol(Z)
  if (!is.null(rownames(object$W))) {
    colnames(Z) <- rownames(object$W)
  } else {
    colnames(Z) <- paste0("Comp", seq_len(k))
  }
  attr(Z, "method") <- object$method
  if (isTRUE(object$center_enabled) && self_center) attr(Z, "whiten_center") <- mu

  Z
}

#' Inverse transform from whitened space back to original EEG space
#'
#' @param model A \code{whiten_model} object.
#' @param Z Whitened data matrix.
#' @param center Optional vector of means in training channel order. By default,
#'   use the \code{whiten_center} attribute from a self-centered prediction
#'   when present, or the training mean. Supply this vector explicitly if
#'   subsequent operations on \code{Z} removed that attribute.
#'
#' @return Approximate reconstruction of the original data matrix.
#'
#' @details The deprecated argument order \code{unwhiten(Z, model)} is still
#'   accepted (with a warning) for backward compatibility.
#'
#' @family inverse transforms
#' @seealso \code{\link{unwhiten_fast}}, \code{\link{predict.whiten_model}}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 6), 200, 6)
#' m <- whiten_model(X, method = "ZCA", lambda = 0)
#' Z <- predict(m, X)
#' X_rec <- unwhiten(m, Z)
#' max(abs(X_rec - X))
#'
#' @export
unwhiten <- function(model, Z, center = NULL) {
  io <- .order_model_first(model, Z, "whiten_model", "unwhiten")
  model <- io$model
  .ew_check(model)
  Z <- io$data
  if (!is.matrix(Z)) stop("Z must be a matrix.")
  if (!is.numeric(Z)) stop("Z must be a numeric matrix.")
  if (any(!is.finite(Z))) stop("Z must contain only finite values.")

  k <- if (!is.null(model$dim_out)) model$dim_out else nrow(model$W)
  if (ncol(Z) != k) {
    stop(sprintf("Mismatch: model expects %d whitened components, but Z has %d.", k, ncol(Z)))
  }

  if (is.null(center)) center <- attr(Z, "whiten_center", exact = TRUE)
  if (is.null(center)) center <- model$center
  if (!is.numeric(center) || !is.null(dim(center)) ||
      length(center) != length(model$center) || any(!is.finite(center))) {
    stop("center must be a finite numeric vector with one value per input channel.")
  }
  idx <- .channel_order(.validate_channel_names(names(center), "center"),
                        .model_channel_names(model), "center")
  if (!is.null(idx)) center <- center[idx]
  Z <- .align_channels(Z, rownames(model$W), "Z")
  A_inv <- model$inv_tW
  if (is.null(A_inv)) {
    A <- t(model$W)
    if (nrow(A) == ncol(A)) {
      A_inv <- tryCatch(
        solve(A),
        error = function(e) {
          warning("Whitening matrix is ill-conditioned; using pseudo-inverse for reconstruction.")
          .pinv(A)
        }
      )
    } else {
      A_inv <- .pinv(A)
    }
  }

  Xc <- Z %*% A_inv
  X  <- sweep(Xc, 2, center, "+")

  colnames(X) <- names(model$center)
  X
}

#' Optimized inverse transform from whitened space
#'
#' Uses cached decomposition terms from \code{whiten_model} when available.
#'
#' @param model A \code{whiten_model} object.
#' @param Z Whitened data matrix.
#' @param center Optional vector of means in training channel order. By default,
#'   use the \code{whiten_center} attribute from a self-centered prediction
#'   when present, or the training mean. Supply this vector explicitly if
#'   subsequent operations on \code{Z} removed that attribute.
#'
#' @return Approximate reconstruction of the original data matrix.
#'
#' @details The deprecated argument order \code{unwhiten_fast(Z, model)} is still
#'   accepted (with a warning) for backward compatibility.
#'
#' @family inverse transforms
#' @seealso \code{\link{unwhiten}}, \code{\link{predict.whiten_model}}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 6), 200, 6)
#' m <- whiten_model(X, method = "PCA", n_comp = 4, lambda = 0.1)
#' Z <- predict(m, X)
#' X_rec <- unwhiten_fast(m, Z)
#'
#' @export
unwhiten_fast <- function(model, Z, center = NULL) {
  io <- .order_model_first(model, Z, "whiten_model", "unwhiten_fast")
  unwhiten(io$model, io$data, center = center)
}

#' Diagnostic check for whitening quality
#'
#' @param Z Whitened data matrix.
#'
#' @return A list with elements:
#'   \item{diag_range}{Range (min, max) of diagonal entries of \code{cov(Z)}.}
#'   \item{diag_mean}{Mean diagonal value.}
#'   \item{offdiag_frob}{Frobenius norm of off-diagonal entries.}
#'   \item{cov_dev_frob}{Frobenius norm of \code{cov(Z) - I} (total deviation
#'     from identity, including the diagonal).}
#'   \item{logdet}{Natural log-determinant of \code{cov(Z)}. It is zero for
#'     the identity and \code{-Inf} for a numerically rank-deficient matrix.}
#'   \item{whiteness}{Bounded score in \code{[0, 1]}, equal to 1 when
#'     \code{cov(Z) = I} and decreasing as the data departs from white.}
#'   \item{dim}{Number of components.}
#'   \item{cov_matrix}{The sample covariance of \code{Z}.}
#'   \item{rank}{Numerical rank of \code{cov(Z)}. This counts eigenvalues
#'     greater than \code{1e-14} times the largest eigenvalue, up to
#'     \code{nrow(Z) - 1}.}
#'
#' @details Diagnostics describe the supplied data. Even if a regularized
#'   training covariance has full rank, a batch with no more observations
#'   than components has a singular sample covariance.
#'
#' @seealso \code{\link{whiten_model}}, \code{\link{check_condition}}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 8), 200, 8)
#' m <- whiten_model(X, method = "ZCA", lambda = 0.1)
#' Z <- predict(m, X)
#' d <- check_whitening(Z)
#' d$diag_mean
#'
#' @export
check_whitening <- function(Z) {
  if (!is.matrix(Z)) stop("Z must be a matrix.")
  if (!is.numeric(Z)) stop("Z must be a numeric matrix.")
  if (any(!is.finite(Z))) stop("Z must contain only finite values.")

  if (nrow(Z) < 2L || ncol(Z) < 1L) stop("Z must have at least 2 rows and 1 column.")
  S <- stats::cov(Z)
  d <- ncol(Z)

  diag_vals  <- diag(S)
  diag_range <- range(diag_vals)

  off_diag <- S
  diag(off_diag) <- 0
  off_norm <- norm(off_diag, type = "F")

  cov_dev_frob <- norm(S - diag(d), type = "F")
  spectrum <- .diagnostic_spectrum(S, nrow(Z))
  logdet <- if (spectrum$rank < d) -Inf else sum(log(spectrum$values))
  rel_dev <- cov_dev_frob / sqrt(d)
  whiteness <- max(0, 1 - rel_dev)

  list(
    diag_range   = diag_range,
    diag_mean    = mean(diag_vals),
    offdiag_frob = off_norm,
    cov_dev_frob = cov_dev_frob,
    logdet       = logdet,
    whiteness    = whiteness,
    dim          = d,
    cov_matrix   = S,
    rank         = spectrum$rank
  )
}

#' Spatial filters and forward patterns of a whitening model
#'
#' Returns the linear spatial filters (the rows of the whitening matrix
#' \code{W}, mapping channels to whitened components) and the corresponding
#' forward patterns (mapping components back to channel space). Patterns are
#' the appropriate object to visualize or interpret as scalp topographies
#' (Haufe et al., 2014); filter weights alone can be misleading.
#'
#' @param model A \code{whiten_model} object.
#'
#' @return A list with:
#'   \item{filters}{Matrix \code{[n_components x n_channels]}; the whitening
#'     filters \code{W} (each row extracts one whitened component).}
#'   \item{patterns}{Matrix \code{[n_channels x n_components]}; the forward
#'     patterns (columns), i.e. how each component projects back onto channels.}
#'
#' @references
#' Haufe, S., et al. (2014). On the interpretation of weight vectors of linear
#' models in multivariate neuroimaging. NeuroImage.
#'
#' @seealso \code{\link{whiten_model}}, \code{\link{unwhiten}}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 8), 200, 8)
#' m <- whiten_model(X, method = "PCA", n_comp = 4, lambda = 0.1)
#' fp <- whitening_patterns(m)
#' dim(fp$patterns)
#'
#' @export
whitening_patterns <- function(model) {
  .ew_check(model)
  if (!inherits(model, "whiten_model")) {
    stop("model must be a 'whiten_model' object.")
  }
  W <- model$W
  inv_tW <- if (!is.null(model$inv_tW)) model$inv_tW else .pinv(t(W))
  # inv_tW is [k x d]: rows map whitened components back to channels.
  patterns <- t(inv_tW)
  ch_names <- if (!is.null(colnames(W))) colnames(W) else names(model$center)
  comp_names <- rownames(W)
  if (!is.null(ch_names)) rownames(patterns) <- ch_names
  if (!is.null(comp_names)) colnames(patterns) <- comp_names
  list(filters = W, patterns = patterns)
}
