############################################################
# Advanced whitening workflows: update, tuning, and reporting
############################################################

#' Incrementally Update a Whitening Model
#'
#' Updates a fitted \code{whiten_model} using only summary moments from
#' new observations, avoiding a full refit from all historical data.
#' Currently supports models fitted with
#' \code{cov_estimator = "empirical"}.
#'
#' @param model A \code{whiten_model} object.
#' @param X_new Numeric matrix of new samples with
#'   \code{ncol(X_new) = model$dim_in}. Named channels are matched to
#'   the training order when the model stores channel names.
#' @param sample_weight Optional non-negative sample weights for
#'   \code{X_new}.
#' @param decay Forgetting factor in \code{(0, 1]} applied to the stored
#'   moments before adding the new batch. \code{decay = 1} (default) gives the
#'   standard cumulative update that weights all observations equally;
#'   \code{decay < 1} exponentially down-weights past data, which lets the model
#'   track non-stationary drift in streaming / online settings.
#'
#' @param keep_n_comp If \code{TRUE}, retain the current output dimension for
#'   this update and warn if it falls short of \code{var_threshold}. By default,
#'   a threshold-based model reselects the number of components. A model
#'   fitted with an explicit \code{n_comp} always keeps that count.
#'
#' @details Centered models store the weighted scatter matrix before shrinkage
#'   in \code{stat_scatter}. Updates combine the two within-batch scatters
#'   with the between-batch change in means. This avoids subtracting large
#'   raw moments when a recording has a large offset. Older models derive
#'   their initial scatter once from the saved raw moments. Refit from the
#'   original observations to recover precision lost in an older fit.
#'
#'   Unweighted cumulative updates recompute automatic OAS shrinkage.
#'   Ledoit-Wolf and Schaefer-Strimmer require information beyond the stored
#'   second moments. For these estimators, or after using weights or forgetting,
#'   an automatic fit retains its last shrinkage intensity. The first such
#'   update issues a warning. Refit on the original data to estimate a new
#'   automatic intensity.
#'
#' @return Updated \code{whiten_model} object. The \code{lambda_update} field
#'   records whether the intensity was supplied numerically (\code{"fixed"}),
#'   estimated again (\code{"recomputed"}), or carried over from a previous
#'   automatic fit (\code{"frozen"}).
#'
#' @seealso \code{\link{whiten_model}}
#'
#' @examples
#' set.seed(1)
#' X1 <- matrix(rnorm(200 * 8), 200, 8)
#' m <- whiten_model(X1, method = "ZCA", lambda = 0.1)
#' X2 <- matrix(rnorm(100 * 8), 100, 8)
#' m_updated <- whiten_model_update(m, X2)
#' m_updated$n_obs
#'
#' # Online tracking with exponential forgetting
#' m_drift <- whiten_model_update(m, X2, decay = 0.9)
#'
#' @export
whiten_model_update <- function(model, X_new, sample_weight = NULL, decay = 1,
                                keep_n_comp = FALSE) {
  if (!inherits(model, "whiten_model")) {
    stop("model must be a 'whiten_model' object.")
  }
  .ew_check(model)
  if (!is.matrix(X_new) || !is.numeric(X_new) || any(!is.finite(X_new))) {
    stop("X_new must be a finite numeric matrix.")
  }
  if (!is.numeric(decay) || length(decay) != 1L || !is.finite(decay) ||
      decay <= 0 || decay > 1) {
    stop("decay must be a single numeric value in (0, 1].")
  }
  if (!is.logical(keep_n_comp) || length(keep_n_comp) != 1L || is.na(keep_n_comp)) {
    stop("keep_n_comp must be TRUE or FALSE.")
  }
  if (nrow(X_new) == 0L) stop("X_new must have at least one row.")

  d <- if (!is.null(model$dim_in)) model$dim_in else ncol(model$W)
  if (ncol(X_new) != d) {
    stop(sprintf("Mismatch: model expects %d columns, but X_new has %d.", d, ncol(X_new)))
  }
  X_new <- .align_channels(X_new, .model_channel_names(model), "X_new")

  cov_estimator <- if (!is.null(model$cov_estimator)) model$cov_estimator else "empirical"
  if (!identical(cov_estimator, "empirical")) {
    stop("whiten_model_update currently supports only cov_estimator = 'empirical'.")
  }

  needed_stats <- c("stat_sum_w", "stat_sum_w2", "stat_sum_x", "stat_sum_xx")
  if (!all(vapply(needed_stats, function(nm) !is.null(model[[nm]]), logical(1)))) {
    stop("model is missing stored moments required for incremental updates; refit with current whiten_model().")
  }

  center_enabled <- is.null(model$center_enabled) || isTRUE(model$center_enabled)
  m_new <- .weighted_moments(X_new, sample_weight, center = center_enabled)

  # Exponential forgetting: down-weight stored moments by `decay` before adding
  # the new batch. sum_w2 scales by decay^2 so the variance denominator
  # sum_w - sum_w2 / sum_w shrinks consistently (equivalent to scaling every
  # past weight by decay).
  old_mass <- decay * model$stat_sum_w
  sum_w <- old_mass + m_new$sum_w
  sum_w2 <- decay^2 * model$stat_sum_w2 + m_new$sum_w2
  sum_x <- decay * model$stat_sum_x + m_new$sum_x
  sum_xx <- decay * model$stat_sum_xx + m_new$sum_xx

  scatter <- mu <- NULL
  if (center_enabled) {
    old_scatter <- model$stat_scatter
    if (is.null(old_scatter)) {
      old_scatter <- model$stat_sum_xx - model$stat_sum_w * tcrossprod(model$center)
    }
    delta <- m_new$mean - model$center
    # Start at the larger batch to avoid losing a small mean correction.
    mu <- if (old_mass >= m_new$sum_w) {
      model$center + (m_new$sum_w / sum_w) * delta
    } else {
      m_new$mean - (old_mass / sum_w) * delta
    }
    scatter <- decay * old_scatter + m_new$scatter +
      (old_mass * (m_new$sum_w / sum_w)) * tcrossprod(delta)
  }

  cfit <- .cov_from_moments(
    sum_w = sum_w,
    sum_w2 = sum_w2,
    sum_x = sum_x,
    sum_xx = sum_xx,
    center = center_enabled,
    scatter = scatter,
    mu = mu
  )

  mu <- cfit$mean
  names(mu) <- names(model$center)
  S <- cfit$cov

  lambda <- if (!is.null(model$lambda) && is.finite(model$lambda)) model$lambda else 0
  .check_unit_interval(lambda, "lambda")
  shrink_target <- if (is.null(model$shrink_target)) "identity" else model$shrink_target
  # Older models did not record decay in sample_weighted. Inspect the
  # stored weight sums as well, so that earlier forgetting is respected.
  weighted <- isTRUE(model$sample_weighted) || !is.null(sample_weight) ||
    decay < 1 || model$stat_sum_w != model$stat_sum_w2 ||
    (!is.null(model$n_obs) && model$stat_sum_w != model$n_obs)
  lambda_update <- "fixed"
  if (identical(model$lambda_input, "auto")) {
    if (!weighted && identical(model$lambda_method, "oas") &&
        identical(shrink_target, "identity")) {
      lambda <- .lambda_oas_cov(S, sum_w)
      lambda_update <- "recomputed"
    } else {
      lambda_update <- "frozen"
      if (!identical(model$lambda_update, "frozen")) {
        warning("Automatic shrinkage cannot be recomputed from the stored moments ",
                "for this update. Keeping the previous lambda.", call. = FALSE)
      }
    }
  }

  S <- .shrink_cov(S, lambda, target = shrink_target)

  method <- .normalize_whiten_method(model$method)
  is_reduction <- .is_reduction_method(method)

  eig_method <- if (!is.null(model$eig_method) && !is.na(model$eig_method) &&
    model$eig_method %in% c("auto", "base", "rspectra")) {
    model$eig_method
  } else {
    "auto"
  }
  fast <- if (!is.null(model$fast)) isTRUE(model$fast) else FALSE

  threshold <- if (is_reduction && !keep_n_comp) model$var_threshold else NULL
  n_comp <- if (is_reduction && is.null(threshold)) model$n_comp else NULL
  sign_ref <- if (is_reduction && is.matrix(model$sign_basis)) model$sign_basis else NULL
  fit <- .fit_cov_transform(S, method, n_comp, threshold, eig_method, fast, sign_ref, lambda)
  if (is_reduction && keep_n_comp && !is.null(model$var_threshold) &&
      fit$explained_var + 1e-12 < model$var_threshold) {
    warning(sprintf("Keeping %d components retains %.4f of the variance, below var_threshold = %.4f.",
                    fit$n_comp, fit$explained_var, model$var_threshold), call. = FALSE)
  }
  decomp <- fit$decomp
  if (is_reduction && !is.null(decomp$U)) rownames(decomp$U) <- .model_channel_names(model)
  W <- fit$W

  updated <- model
  updated$W <- W
  updated$Wt <- t(W)
  updated$center <- mu
  updated$n_comp <- fit$n_comp
  updated$explained_var <- fit$explained_var
  updated$U <- decomp$U
  updated$D <- decomp$D
  updated$inv_tW <- if (!is.null(decomp$inv_tW)) decomp$inv_tW else .pinv(t(W))
  updated$sign_basis <- if (!is.null(decomp$U)) decomp$U else updated$sign_basis
  updated$cov <- fit$cov
  updated$lambda <- lambda
  updated$lambda_update <- lambda_update

  updated$stat_sum_w <- sum_w
  updated$stat_sum_w2 <- sum_w2
  updated$stat_sum_x <- sum_x
  updated$stat_sum_xx <- sum_xx
  updated$stat_scatter <- scatter
  updated$n_obs <- if (!is.null(updated$n_obs)) updated$n_obs + nrow(X_new) else nrow(X_new)
  updated$update_count <- if (!is.null(updated$update_count)) updated$update_count + 1L else 1L
  updated$sample_weighted <- weighted
  updated$dim_in <- d
  updated$dim_out <- nrow(W)

  class(updated) <- "whiten_model"
  .ew_stamp(updated)
}

.normalize_lambda_grid <- function(lambda_grid) {
  vals <- if (is.list(lambda_grid)) lambda_grid else as.list(lambda_grid)
  if (length(vals) == 0L) {
    stop("lambda_grid must contain at least one value.")
  }

  lapply(vals, function(v) {
    if (is.character(v)) {
      if (length(v) != 1L || !(v %in% "auto")) {
        stop("Character values in lambda_grid must be exactly 'auto'.")
      }
      return("auto")
    }
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) {
      stop("Numeric values in lambda_grid must be finite scalars in [0, 1].")
    }
    .check_unit_interval(v, "lambda")
    as.numeric(v)
  })
}

.lambda_to_label <- function(x, digits = 4) {
  if (is.character(x)) return(x)
  format(signif(x, digits = digits), trim = TRUE, scientific = FALSE)
}

# Score a single train/valid split, shared by the full-refit and analytic paths.
.tune_score <- function(Z_train, Z_valid, y_train, y_valid, scoring, score_fn,
                        check_ties = FALSE, dimension = ncol(Z_valid)) {
  score <- if (identical(scoring, "accuracy")) {
    if (is.null(score_fn)) {
      accuracy <- .default_supervised_score(Z_train, y_train, Z_valid, y_valid, check_ties)
      if (check_ties && is.na(accuracy)) return(NA_real_)
      accuracy
    } else {
      score_fn(Z_train, y_train, Z_valid, y_valid)
    }
  } else if (!is.null(score_fn)) {
    score_fn(Z_valid)
  } else if (identical(scoring, "legacy")) {
    d <- check_whitening(Z_valid)
    -(abs(d$diag_mean - 1) + d$offdiag_frob)
  } else {
    .default_whitening_score(Z_valid, dimension)
  }
  if (!is.numeric(score) || length(score) != 1L || !is.finite(score)) {
    stop("Scoring must return one finite numeric value.")
  }
  as.numeric(score)
}

# Cache projections for this fold only. Shrinkage towards a scaled identity
# changes the eigenvalues, so the same projections serve the entire grid.
.tune_projections <- function(X_train, X_valid, estimator, supervised, auto_method,
                              tyler_tol, tyler_max_iter, tyler_eps, gaussian = FALSE) {
  fit <- .estimate_covariance(X_train, cov_estimator = estimator, tyler_tol = tyler_tol,
                              tyler_max_iter = tyler_max_iter, tyler_eps = tyler_eps)
  if (identical(fit$tyler_converged, FALSE)) return(fit)
  ev <- .eigen_spd(.symmetrize(fit$cov), method = "base")
  U <- .fix_component_sign(ev$vectors)
  if (supervised || identical(auto_method, "lw")) Xc <- .center_cols(X_train, fit$mean)
  projected <- .center_cols(X_valid, fit$mean) %*% U
  list(U = if (!gaussian) U, values = ev$values,
       train = if (supervised) Xc %*% U,
       valid = if (!gaussian) projected,
       mean_sq = if (gaussian) colMeans(projected^2),
       lambda = if (!is.null(auto_method)) {
         if (auto_method == "oas") .lambda_oas_cov(fit$cov, nrow(X_train)) else .lambda_lw(Xc)
       })
}

.tune_project <- function(projected, U, values, method, k) {
  Z <- sweep(projected[, seq_len(k), drop = FALSE], 2L, sqrt(values[seq_len(k)]), "/")
  if (method == "ZCA") {
    Z <- tcrossprod(Z, U)
  }
  colnames(Z) <- paste0(switch(method, PCA = "PC", SVD = "SV", ZCA = "L"), seq_len(k))
  attr(Z, "method") <- method
  Z
}

#' Automatically Tune Whitening Hyperparameters
#'
#' Performs cross-validation across candidate whitening configurations and
#' returns the best model fit on full data.
#'
#' @param X Numeric matrix \code{[n_samples x n_features]}.
#' @param y Optional labels for supervised tuning. With explicit
#'   \code{scoring = "gaussian_loglik"}, only the length is checked.
#'   Labels do not affect folds or scoring in that mode.
#' @param methods Candidate whitening methods.
#' @param n_comp_grid Optional integer grid for \code{n_comp}.
#' @param var_threshold_grid Optional numeric grid in \code{(0, 1]} for
#'   \code{var_threshold}.
#' @param lambda_grid Candidate shrinkage values. Can include numeric values
#'   in \code{[0, 1]} and \code{"auto"}.
#' @param lambda_method Method used when \code{lambda = "auto"}.
#' @param shrink_target Covariance shrinkage target passed to
#'   \code{\link{whiten_model}}; one of \code{"identity"} or \code{"diagonal"}.
#' @param cov_estimator_grid Candidate covariance estimators. Choices are
#'   \code{"empirical"}, \code{"mcd"}, \code{"tyler"} and
#'   \code{"regularized_tyler"}. The last uses a positive numeric
#'   \code{lambda} inside each iteration and requires the identity target.
#'   Its grid skips zero and \code{"auto"}. Each strength is fitted separately.
#'   With \code{fast_tune = TRUE} and no \code{sign_reference}, methods and
#'   component counts share the same regularized Tyler covariance within
#'   a training fold at a given strength. Each transform and score is still
#'   computed separately.
#'   For both Tyler estimators a non-converged training fit fails its fold.
#' @param sample_weight Optional sample weights (used in training folds).
#' @param cv_folds Number of random folds. Stratification requires at least
#'   this many samples per class. Ignored when \code{fold_id} is supplied.
#' @param seed Optional seed for fold generation, stochastic fits and custom
#'   scores, including when \code{fold_id} fixes the folds. With a seed, the
#'   caller's random number state is restored on return or error. With
#'   \code{NULL}, random draws advance the caller's stream as usual.
#' @param scoring With \code{"auto"}, use nearest-centroid \code{"accuracy"}
#'   when labels are supplied and \code{"unsupervised"} otherwise. The
#'   unsupervised score measures the deviation of the validation covariance
#'   from the identity under \code{dimension_policy}. \code{"legacy"} uses the
#'   negative sum of the absolute mean variance error and the off-diagonal
#'   Frobenius norm. These two scores need two validation rows per fold.
#'   \code{"gaussian_loglik"} compares full-dimensional covariance models
#'   by mean held-out Gaussian log density and allows singleton validation
#'   folds. See Details.
#' @param score_fn Optional custom scoring function. For unsupervised tuning,
#'   called as \code{score_fn(Z_valid)}. For supervised tuning, called as
#'   \code{score_fn(Z_train, y_train, Z_valid, y_valid)}. Each Z is a
#'   matrix of transformed rows using only the training fit. Return one
#'   finite number per fold. Higher scores win. Leave this argument
#'   \code{NULL} with \code{scoring = "gaussian_loglik"}.
#' @param tyler_tol Convergence tolerance for Tyler covariance.
#' @param tyler_max_iter Maximum iterations for Tyler covariance.
#' @param tyler_eps Numerical stabilization floor for Tyler covariance.
#' @param eig_method Eigen solver backend for model fits. \code{"base"} uses
#'   \code{eigen()}. \code{"auto"} checks for the optional \pkg{RSpectra}
#'   package only for partial decompositions. Explicit \code{"rspectra"}
#'   requires the package for eigen-based fits, even when a full spectrum
#'   is computed with \code{eigen()}.
#' @param fast Logical; fast mode for eigensolver.
#' @param sign_reference Optional reference vectors for sign stabilization.
#' @param top_n Maximum number of rows in each of \code{ranking} and
#'   \code{distinct_ranking}. The two tables are truncated independently.
#' @param fast_tune Logical; if \code{TRUE} (default), use an analytic shrinkage
#'   path for \code{"PCA"}, \code{"SVD"} and \code{"ZCA"} (all methods for
#'   \code{"gaussian_loglik"})
#'   with empirical or Tyler covariance, \code{shrink_target = "identity"},
#'   no \code{sample_weight}, no \code{sign_reference} and a built-in
#'   rotation-invariant score. Each fold's covariance is eigendecomposed once (with
#'   an exact base solver, so \code{eig_method} and \code{fast} are not used for
#'   these candidates) and reused across the entire
#'   \code{lambda}/\code{n_comp}/\code{var_threshold} grid, which can be
#'   dramatically faster. Set to \code{FALSE} to force a full model refit per
#'   candidate. When the full-dimensional score is rotation invariant, a
#'   single projection can serve all methods for the same well-conditioned
#'   covariance. Ambiguous component cuts and numerically singular folds
#'   use method-specific fits.
#' @param fold_id Optional numeric, character or factor vector with one fold
#'   label per row. Each distinct label defines one validation set. Use
#'   subject or session IDs to hold out entire groups. Each training set
#'   needs at least two rows and, for supervised scoring, all classes.
#' @param dimension_policy How the built-in unsupervised score treats
#'   dimension reduction. For \eqn{p} original and \eqn{k} retained variables,
#'   \code{"full"} (default) uses
#'   \eqn{-\sqrt{(\|S-I_k\|_F^2 + p-k)/p}}, where \eqn{S} is the sample
#'   covariance of the transformed validation rows. This counts each discarded
#'   coordinate as zero variance. \code{"retained"} uses the previous score
#'   \eqn{-\|S-I_k\|_F/\sqrt{k}} on the retained coordinates alone. The two
#'   coincide at full dimension. Other scoring rules are unchanged.
#' @param min_explained_var Optional minimum fraction of the fitted spectrum
#'   to retain on every training fold, between 0 (default) and 1. A candidate
#'   below the floor on any fold is excluded and recorded in \code{failures}.
#'   For a constraint on the final fit too, use \code{var_threshold_grid}.
#'
#' @details For \code{scoring = "gaussian_loglik"}, each fold estimates a
#'   center \eqn{\mu} and covariance \eqn{S} on the training rows. For a held-out
#'   row \eqn{x} with \eqn{p} channels the score in nats is
#'   \deqn{-\frac{1}{2}\left[p\log(2\pi) + \log\det S +
#'   (x-\mu)^\top S^{-1}(x-\mu)\right].}
#'   The fold score averages these log densities over its validation rows.
#'   Higher scores indicate better predictive density under the Gaussian
#'   model. All candidates must describe the same observed variables in the
#'   same units. Leave \code{n_comp_grid} and \code{var_threshold_grid}
#'   \code{NULL}. A reduced transform would need a model for the discarded
#'   directions. All whitening methods give the same density for a fixed
#'   center and covariance, so one method suffices to compare estimators.
#'
#'   Full-dimensional whiteners for the same covariance differ by an
#'   orthogonal transformation. The built-in \code{"unsupervised"},
#'   \code{"accuracy"} and \code{"gaussian_loglik"} scores are invariant
#'   to that rotation. The distinct summary groups such methods only for
#'   the same estimator and input \code{lambda} with agreeing fold scores.
#'   Explicit component grids, MCD fits, sign references, legacy scoring
#'   and custom scoring retain separate rows. The selected method is still
#'   fitted on the full input, respecting the supplied method order for ties.
#'
#' @return A list of class \code{whiten_tune} containing the best model,
#'   best parameters, the method-level \code{ranking}, a
#'   \code{distinct_ranking} used for printing and reports, the row assignments
#'   \code{fold_id}, and a \code{failures} data frame with each failed
#'   configuration, fold label and error. If a candidate fails to refit on
#'   the full data, its failure has \code{fold_id = NA}. It is removed from
#'   the ranking and the next candidate is tried, even beyond \code{top_n}.
#'   The \code{equivalent_methods} column
#'   lists the methods in a group, including the representative, and is empty
#'   for ungrouped rows. Only candidates with finite scores
#'   on every fold are ranked. The ranking column \code{mean_explained_var}
#'   averages the fraction of the fitted spectrum retained across training
#'   folds (correlation spectrum for PCA-cor, 1 for full dimensions).
#'   Folds are weighted equally. Ties in mean
#'   score favor lower standard deviation, then the original grid order.
#'   For built-in \code{"accuracy"}, \code{"unsupervised"} and
#'   \code{"gaussian_loglik"} scores,
#'   ranking compares means and standard deviations to 12 significant
#'   digits to ignore roundoff. Custom scores retain full precision.
#'   Gaussian results include \code{score_units} and \code{score_space}.
#'   A selected Tyler fit includes \code{tyler_iterations} and
#'   \code{tyler_converged} for the final fit.
#'
#' @references
#' Engemann, D. A. and Gramfort, A. (2015). Automated model selection in
#' covariance estimation and spatial whitening of MEG and EEG signals.
#' NeuroImage, 108, 328-342. \doi{10.1016/j.neuroimage.2014.12.040}
#'
#' @seealso \code{\link{whiten_model}}, \code{\link{report_whitening}}
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(150 * 6), 150, 6)
#' tuned <- auto_tune_whitening(
#'   X,
#'   methods = c("PCA", "ZCA"),
#'   n_comp_grid = c(3),
#'   lambda_grid = list(0, 0.1),
#'   cv_folds = 3, seed = 1, top_n = 4
#' )
#' head(tuned$ranking)
#' tuned$distinct_ranking
#' # Hold out one entire recording at a time
#' sessions <- rep(c("A", "B", "C"), each = 50)
#' auto_tune_whitening(X, methods = "ZCA", fold_id = sessions)
#' # Compare training covariances using the held-out channels in original units.
#' density_fit <- auto_tune_whitening(
#'   X, methods = "ZCA", scoring = "gaussian_loglik", fold_id = sessions,
#'   cov_estimator_grid = c("empirical", "regularized_tyler"),
#'   lambda_grid = list("auto", 0.1, 0.5)
#' )
#' density_fit$ranking
#'
#' @export
auto_tune_whitening <- function(X,
                                y = NULL,
                                methods = c("SVD", "ZCA", "ZCA-cor", "PCA", "PCA-cor", "Cholesky"),
                                n_comp_grid = NULL,
                                var_threshold_grid = NULL,
                                lambda_grid = list("auto", 0, 0.05, 0.1),
                                lambda_method = c("oas", "lw"),
                                shrink_target = c("identity", "diagonal"),
                                cov_estimator_grid = "empirical",
                                sample_weight = NULL,
                                cv_folds = 5L,
                                seed = NULL,
                                scoring = c("auto", "unsupervised", "accuracy", "legacy",
                                            "gaussian_loglik"),
                                score_fn = NULL,
                                tyler_tol = 1e-6,
                                tyler_max_iter = 200,
                                tyler_eps = 1e-6,
                                eig_method = c("auto", "base", "rspectra"),
                                fast = FALSE,
                                sign_reference = NULL,
                                top_n = 5L,
                                fast_tune = TRUE,
                                fold_id = NULL,
                                dimension_policy = c("full", "retained"),
                                min_explained_var = 0) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X))) {
    stop("X must be a finite numeric matrix.")
  }
  n <- nrow(X)
  d <- ncol(X)
  if (n < 4L) stop("X must have at least 4 rows for cross-validation.")
  if (d < 2L) stop("X must have at least 2 columns.")

  lambda_method <- match.arg(lambda_method)
  shrink_target <- match.arg(shrink_target)
  eig_method <- match.arg(eig_method)
  scoring <- match.arg(scoring)
  dimension_policy <- match.arg(dimension_policy)
  .check_unit_interval(min_explained_var, "min_explained_var")
  if (!is.logical(fast_tune) || length(fast_tune) != 1L || is.na(fast_tune)) {
    stop("fast_tune must be TRUE or FALSE.")
  }
  if (!is.logical(fast) || length(fast) != 1L || is.na(fast)) {
    stop("fast must be TRUE or FALSE.")
  }

  if (!is.null(score_fn) && !is.function(score_fn)) {
    stop("score_fn must be NULL or a function.")
  }
  gaussian <- identical(scoring, "gaussian_loglik")
  if (gaussian && !is.null(score_fn)) {
    stop("scoring='gaussian_loglik' requires score_fn = NULL.")
  }
  if (gaussian && (!is.null(n_comp_grid) || !is.null(var_threshold_grid))) {
    stop("scoring='gaussian_loglik' requires full dimensions. Leave n_comp_grid and var_threshold_grid NULL.")
  }

  .channel_names(X)
  methods <- unique(vapply(methods, .normalize_whiten_method, character(1)))

  if (!is.null(n_comp_grid)) {
    if (!is.numeric(n_comp_grid) || any(!is.finite(n_comp_grid))) {
      stop("n_comp_grid must be numeric.")
    }
    if (any(n_comp_grid != floor(n_comp_grid)) || any(n_comp_grid < 1L) || any(n_comp_grid > d)) {
      stop("n_comp_grid values must be integers between 1 and ncol(X).")
    }
    n_comp_grid <- sort(unique(as.integer(n_comp_grid)))
  }

  if (!is.null(var_threshold_grid)) {
    if (!is.numeric(var_threshold_grid) || any(!is.finite(var_threshold_grid))) {
      stop("var_threshold_grid must be numeric.")
    }
    for (vt in var_threshold_grid) .check_var_threshold(vt)
    var_threshold_grid <- sort(unique(as.numeric(var_threshold_grid)))
  }

  lambda_values <- unique(.normalize_lambda_grid(lambda_grid))

  cov_estimator_grid <- match.arg(
    cov_estimator_grid,
    choices = c("empirical", "mcd", "tyler", "regularized_tyler"),
    several.ok = TRUE
  )
  cov_estimator_grid <- unique(cov_estimator_grid)
  if ("regularized_tyler" %in% cov_estimator_grid && shrink_target != "identity") {
    stop("regularized_tyler requires shrink_target='identity'.")
  }

  sample_weight <- .validate_sample_weight(sample_weight, n, allow_null = TRUE)

  if (!is.null(y)) {
    if (length(y) != n) stop("y must have length nrow(X).")
  }

  if (identical(scoring, "auto")) {
    scoring <- if (is.null(y)) "unsupervised" else "accuracy"
  }
  if (identical(scoring, "accuracy") && is.null(y)) {
    stop("scoring='accuracy' requires non-NULL y.")
  }

  if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) ||
      top_n < 1L || top_n != floor(top_n) || top_n > .Machine$integer.max) {
    stop("top_n must be a positive integer.")
  }
  top_n <- as.integer(top_n)

  supervised <- identical(scoring, "accuracy")
  fold_y <- if (supervised) y else NULL
  # Seed once for the whole search, including stochastic fits on fixed folds
  # and the final full-data fit. Do not restart the stream after sampling.
  if (!is.null(seed)) {
    withr::local_preserve_seed()
    set.seed(seed)
  }
  folds <- .make_cv_folds(n, cv_folds, fold_y, fold_id = fold_id)
  if (any(n - lengths(folds) < 2L)) stop("Each training set needs at least two rows.")
  if (!supervised && !gaussian && is.null(score_fn) && any(lengths(folds) < 2L)) {
    stop("Unsupervised scoring needs at least two validation rows per fold.")
  }
  if (is.null(fold_id)) {
    fold_id <- integer(n)
    fold_id[unlist(folds, use.names = FALSE)] <- rep(seq_along(folds), lengths(folds))
  }
  cv_folds <- length(folds)

  build_comp_grid <- function(method) {
    if (!.is_reduction_method(method)) {
      return(list(list(n_comp = NULL, var_threshold = NULL)))
    }

    out <- list(list(n_comp = NULL, var_threshold = NULL))

    if (!is.null(n_comp_grid)) {
      for (k in n_comp_grid) {
        out[[length(out) + 1L]] <- list(n_comp = k, var_threshold = NULL)
      }
    }

    if (!is.null(var_threshold_grid)) {
      for (vt in var_threshold_grid) {
        out[[length(out) + 1L]] <- list(n_comp = NULL, var_threshold = vt)
      }
    }

    # Both numeric grids are already unique. Rounding a threshold for display
    # can hide a distinct candidate on the other side of a component cut.
    out
  }

  candidates <- list()
  idx <- 1L
  for (method in methods) {
    comp_grid <- build_comp_grid(method)
    for (comp_cfg in comp_grid) {
      for (lam in lambda_values) {
        for (cov_estimator in cov_estimator_grid) {
          if (is.character(lam) && identical(lam, "auto") && (!identical(cov_estimator, "empirical") || !is.null(sample_weight))) {
            next
          }
          if (cov_estimator == "regularized_tyler" && lam == 0) next

          candidates[[idx]] <- list(
            method = method,
            n_comp = comp_cfg$n_comp,
            var_threshold = comp_cfg$var_threshold,
            lambda = lam,
            cov_estimator = cov_estimator
          )
          idx <- idx + 1L
        }
      }
    }
  }

  if (length(candidates) == 0L) {
    if ("regularized_tyler" %in% cov_estimator_grid) {
      stop("regularized_tyler requires a positive numeric lambda in lambda_grid.")
    }
    stop("No valid tuning candidates were generated. Check lambda/cov_estimator/sample_weight compatibility.")
  }

  require_convergence <- function(fit) {
    if (identical(fit$tyler_converged, FALSE)) {
      stop(sprintf("Tyler covariance did not converge after %d iterations.", fit$tyler_iterations))
    }
  }

  fit_candidate <- function(cfg, data, weights) {
    fit <- whiten_model(
      data, method = cfg$method, n_comp = cfg$n_comp, var_threshold = cfg$var_threshold,
      lambda = cfg$lambda, lambda_method = lambda_method, shrink_target = shrink_target,
      sample_weight = weights, cov_estimator = cfg$cov_estimator, tyler_tol = tyler_tol,
      tyler_max_iter = tyler_max_iter, tyler_eps = tyler_eps, eig_method = eig_method,
      fast = fast, sign_reference = sign_reference
    )
    require_convergence(fit)
    fit
  }

  # The full Gaussian likelihood uses the original covariance for every
  # rotation, including correlation-based transforms and Cholesky.
  cov_methods <- if (gaussian) methods else c("PCA", "SVD", "ZCA")
  groups <- .tune_rotation_groups(candidates, scoring, score_fn, sign_reference)
  use_cache <- fast_tune && is.null(score_fn) && scoring != "legacy" &&
    shrink_target == "identity" && is.null(sample_weight) &&
    is.null(sign_reference) && (any(methods %in% cov_methods) || anyDuplicated(groups) > 0L) &&
    (eig_method != "rspectra" || requireNamespace("RSpectra", quietly = TRUE))
  # MCD is stochastic. Regularized Tyler changes the covariance inside each
  # iteration, so its projections cannot be shared across lambda values.
  cache_estimators <- if (use_cache) intersect(cov_estimator_grid, c("empirical", "tyler")) else character()
  need_auto <- any(vapply(lambda_values, is.character, logical(1)))
  shared <- if (length(cache_estimators)) {
    Filter(function(ids) length(ids) > 1L && candidates[[ids[1L]]]$cov_estimator %in% cache_estimators,
           split(seq_along(candidates), groups))
  } else list()

  evaluate_fold <- function(valid_idx) {
    train_idx <- setdiff(seq_len(n), valid_idx)
    X_train <- X[train_idx, , drop = FALSE]
    X_valid <- X[valid_idx, , drop = FALSE]
    weights <- if (!is.null(sample_weight)) sample_weight[train_idx]
    cache <- list()
    for (ce in cache_estimators) {
      auto_method <- if (ce == "empirical" && need_auto) lambda_method
      # On a cache error, retry through the normal fit for a candidate-specific
      # diagnostic. A single failed auto estimate must not exclude fixed lambdas.
      cache[[ce]] <- tryCatch(
        .tune_projections(X_train, X_valid, ce, supervised, auto_method,
                          tyler_tol, tyler_max_iter, tyler_eps, gaussian),
        error = function(e) NULL
      )
    }

    # Regularized Tyler fits the shrinkage *inside* the iteration. Only
    # candidates sharing this fold, its weights and the exact same lambda
    # can reuse that covariance. Keep transform validation method-specific.
    tyler_cache <- if (fast_tune && is.null(sign_reference) &&
                       "regularized_tyler" %in% cov_estimator_grid) new.env(parent = emptyenv())
    fold_fit <- function(cfg) {
      if (is.null(tyler_cache) || cfg$cov_estimator != "regularized_tyler") {
        return(fit_candidate(cfg, X_train, weights))
      }
      key <- sprintf("%a", cfg$lambda)
      est <- tyler_cache[[key]]
      if (is.null(est)) {
        est <- tryCatch(.estimate_covariance(
          X_train, sample_weight = weights, cov_estimator = cfg$cov_estimator,
          tyler_tol = tyler_tol, tyler_max_iter = tyler_max_iter,
          tyler_eps = tyler_eps, lambda = cfg$lambda
        ), error = identity)
        tyler_cache[[key]] <- est
      }
      if (inherits(est, "error")) stop(est)
      require_convergence(est)
      fit <- .fit_cov_transform(est$cov, cfg$method, cfg$n_comp, cfg$var_threshold,
                                eig_method, fast, NULL, cfg$lambda, inverse = FALSE)
      # Prediction and likelihood need only the forward transform. The
      # selected candidate still gets a fresh, complete full-data fit.
      .ew_stamp(structure(list(
        W = fit$W, Wt = t(fit$W), method = cfg$method,
        center_enabled = TRUE, center = est$mean, channel_names = colnames(X_train),
        dim_in = d, dim_out = nrow(fit$W), cov = est$cov, explained_var = fit$explained_var
      ), class = "whiten_model"))
    }

    evaluate <- function(cfg, share = FALSE, refit = FALSE) {
      entry <- if (!refit && (share || cfg$method %in% cov_methods)) cache[[cfg$cov_estimator]]
      if (share && is.null(entry)) return(NULL)
      analytic <- FALSE
      if (!is.null(entry)) {
        require_convergence(entry)
        lam <- if (is.character(cfg$lambda)) entry$lambda else cfg$lambda
        values <- .shrink_eigvals_identity(entry$values, lam)
        # Compare relative to the spectrum, including when EEG is in volts.
        # Let the full fit handle rank reduction and ambiguous eigenspaces.
        analytic <- is.finite(lam) && lam < 1 - 1e-9 && all(is.finite(values)) &&
          max(values) > 0 && min(values) > max(values) * .PD_REL_TOL
        if (share) {
          # A well-conditioned covariance also has positive channel variances.
          # The correlation matrix has largest eigenvalue at most d. Keep a
          # margin for both rank tests and defer borderline cases to each fit.
          tol <- max(sqrt(.Machine$double.eps), 2 * d * .PD_REL_TOL)
          if (any(!is.finite(values)) || max(values) <= 0 || min(values) <= max(values) * tol) {
            return(NULL)
          }
          # Any orthonormal basis works at full rank, even for lambda = 1.
          cfg$method <- "PCA"
          analytic <- TRUE
        }
      }
      if (gaussian) {
        # In the shared orthonormal basis the Mahalanobis term is a sum
        # of squared projections divided by the fitted eigenvalues.
        if (analytic && min(values) > max(values) * sqrt(.Machine$double.eps)) {
          score <- .gaussian_loglik(d, sum(log(values)), sum(entry$mean_sq / values))
        } else {
          score <- .gaussian_loglik_fit(fold_fit(cfg), X_valid)
        }
        return(c(score, 1))
      }
      if (analytic) {
        k <- d
        if (!is.null(cfg$n_comp)) k <- cfg$n_comp
        if (!is.null(cfg$var_threshold)) {
          k <- .n_comp_from_threshold(values, cfg$var_threshold)
        }
        # A cut through a repeated eigenspace has no unique basis.
        if (k < d && values[k] - values[k + 1L] <= values[1L] * .PD_REL_TOL) {
          analytic <- FALSE
        }
      }
      if (analytic) {
        retained <- .explained_ratio(values, k)
        if (supervised) Z_train <- .tune_project(entry$train, entry$U, values, cfg$method, k)
        Z_valid <- .tune_project(entry$valid, entry$U, values, cfg$method, k)
      } else {
        fit <- fold_fit(cfg)
        retained <- if (fit$dim_out == d) 1 else fit$explained_var
        if (supervised) Z_train <- stats::predict(fit, X_train)
        Z_valid <- stats::predict(fit, X_valid)
      }
      if (retained + 1e-12 < min_explained_var) {
        stop(sprintf("Training fraction %.6g is below min_explained_var %.6g.",
                     retained, min_explained_var))
      }
      score <- .tune_score(if (supervised) Z_train, Z_valid, fold_y[train_idx], fold_y[valid_idx],
                           scoring, score_fn, check_ties = analytic && supervised,
                           dimension = if (dimension_policy == "full") d else ncol(Z_valid))
      if (is.na(score)) {
        if (share) return(NULL)
        return(evaluate(cfg, refit = TRUE))
      }
      c(score, retained)
    }

    evaluated <- vector("list", length(candidates))
    refit <- logical(length(candidates))
    for (ids in shared) {
      value <- tryCatch(evaluate(candidates[[ids[1L]]], share = TRUE), error = function(e) NULL)
      if (is.null(value)) refit[ids] <- TRUE else evaluated[ids] <- list(value)
    }
    # If a shared score could not be computed, evaluate each original method.
    # Correlation methods can remain valid when the covariance rank test fails.
    remaining <- which(vapply(evaluated, is.null, logical(1)))
    if (length(remaining)) {
      evaluated[remaining] <- lapply(remaining, function(i) {
        tryCatch(evaluate(candidates[[i]], refit = refit[i]), error = conditionMessage)
      })
    }
    evaluated
  }

  scores <- matrix(NA_real_, length(candidates), cv_folds)
  retained <- matrix(NA_real_, length(candidates), cv_folds)
  errors <- matrix(NA_character_, length(candidates), cv_folds)
  for (i in seq_along(folds)) {
    result <- evaluate_fold(folds[[i]])
    ok <- vapply(result, is.numeric, logical(1))
    if (any(ok)) {
      values <- vapply(result[ok], identity, numeric(2L))
      scores[ok, i] <- values[1L, ]
      retained[ok, i] <- values[2L, ]
    }
    if (any(!ok)) errors[!ok, i] <- unlist(result[!ok], use.names = FALSE)
  }

  ranking <- do.call(rbind, lapply(candidates, function(cfg) {
    data.frame(method = cfg$method,
               n_comp = if (is.null(cfg$n_comp)) NA_integer_ else cfg$n_comp,
               var_threshold = if (is.null(cfg$var_threshold)) NA_real_ else cfg$var_threshold,
               lambda = .lambda_to_label(cfg$lambda, digits = 15L),
               cov_estimator = cfg$cov_estimator, stringsAsFactors = FALSE)
  }))
  ranking$mean_score <- rowMeans(scores)
  ranking$sd_score <- apply(scores, 1L, stats::sd)
  ranking$n_success <- as.integer(rowSums(is.finite(scores)))
  ranking$mean_explained_var <- rowMeans(retained)

  failed <- which(!is.na(errors), arr.ind = TRUE)
  failures <- ranking[failed[, 1L], , drop = FALSE]
  fold_labels <- fold_id[vapply(folds, function(rows) rows[1L], integer(1))]
  failures$fold_id <- fold_labels[failed[, 2L]]
  failures$error <- errors[failed]
  rownames(failures) <- NULL

  eligible <- which(ranking$n_success == cv_folds)
  if (!length(eligible)) {
    stop(sprintf("All tuning candidates failed during cross-validation. Fold %s (%s): %s",
                 failures$fold_id[1L], failures$method[1L], failures$error[1L]))
  }
  means <- ranking$mean_score[eligible]
  deviations <- ranking$sd_score[eligible]
  if (scoring %in% c("unsupervised", "accuracy", "gaussian_loglik") && is.null(score_fn)) {
    means <- signif(means, 12L)
    deviations <- signif(deviations, 12L)
  }
  ordered <- eligible[order(-means, deviations, eligible)]
  # All folds can succeed even if the full fit fails (e.g. Tyler convergence).
  # Keep the original fold label type, using NA for a failed full-data fit.
  for (i in ordered) {
    best_cfg <- candidates[[i]]
    best_model <- tryCatch(fit_candidate(best_cfg, X, sample_weight), error = identity)
    if (!inherits(best_model, "error")) break
    failure <- ranking[i, , drop = FALSE]
    failure$fold_id <- fold_labels[NA_integer_]
    failure$error <- conditionMessage(best_model)
    failures <- rbind(failures, failure)
  }
  if (inherits(best_model, "error")) {
    stop("All ranked candidates failed on the full data: ", conditionMessage(best_model))
  }
  rownames(failures) <- NULL
  ordered <- ordered[seq.int(match(i, ordered), length(ordered))]
  distinct <- .distinct_tune_ranking(ranking, ordered, groups, scores, top_n)
  ranking <- ranking[ordered[seq_len(min(top_n, length(ordered)))], , drop = FALSE]
  rownames(ranking) <- NULL

  out <- list(
    best_model = best_model,
    best_params = best_cfg,
    ranking = ranking,
    distinct_ranking = distinct,
    scoring = scoring,
    dimension_policy = if (scoring == "unsupervised" && is.null(score_fn)) dimension_policy,
    min_explained_var = min_explained_var,
    cv_folds = as.integer(cv_folds),
    seed = seed,
    lambda_method = lambda_method,
    fold_id = fold_id,
    failures = failures
  )
  if (gaussian) {
    out$score_units <- "nats per observation"
    out$score_space <- "original"
  }
  if (!is.null(best_model$tyler_iterations)) {
    out$tyler_converged <- best_model$tyler_converged
    out$tyler_iterations <- best_model$tyler_iterations
    out$lambda_method <- NA_character_
  }
  class(out) <- "whiten_tune"
  .ew_stamp(out)
}

#' Print a whitening tuning result
#'
#' @param x A \code{whiten_tune} object from \code{\link{auto_tune_whitening}}.
#' @param ... Unused.
#' @return The input object invisibly.
#' @export
#' @method print whiten_tune
print.whiten_tune <- function(x, ...) {
  bp <- x$best_params
  cat("<whiten_tune>\n")
  cat("  scoring     :", x$scoring, "\n")
  cat("  cv_folds    :", x$cv_folds, "\n")
  cat("  best method :", bp$method, "\n")
  cat("  best n_comp :", if (is.null(bp$n_comp)) "NA" else bp$n_comp, "\n")
  cat("  best lambda :", .lambda_to_label(bp$lambda), "\n")
  cat("  best cov_est:", bp$cov_estimator, "\n")
  if (!is.null(x$score_units)) cat("  score units :", x$score_units, "\n")
  if (!is.null(x$tyler_iterations)) cat("  Tyler iterations:", x$tyler_iterations, "\n")
  if (NROW(x$failures)) {
    cat("  failed evaluations:", nrow(x$failures), "(see $failures)\n")
  }
  tab <- if (is.null(x$distinct_ranking)) x$ranking else x$distinct_ranking
  if (NROW(tab)) {
    n_show <- min(5L, nrow(tab))
    cat("  top", n_show, "configurations:\n")
    print(tab[seq_len(n_show), , drop = FALSE], row.names = FALSE)
  }
  invisible(x)
}

#' Apply the best tuned whitening model to new data
#'
#' Convenience method that whitens \code{newdata} with the best model selected
#' by \code{\link{auto_tune_whitening}}, so a tuning result can be used directly
#' as a transformer without extracting \code{$best_model}.
#'
#' @param object A \code{whiten_tune} object from \code{\link{auto_tune_whitening}}.
#' @param newdata Numeric matrix to whiten.
#' @param ... Passed to \code{\link{predict.whiten_model}} (e.g. \code{self_center}).
#' @return Whitened data matrix.
#' @export
#' @method predict whiten_tune
predict.whiten_tune <- function(object, newdata, ...) {
  if (!inherits(object, "whiten_tune")) stop("object must be a 'whiten_tune' object.")
  .ew_check(object)
  stats::predict(object$best_model, newdata, ...)
}

#' Generate a whitening report
#'
#' Returns a Markdown report with model settings and whitening diagnostics.
#' For a tuning result, the report also includes the candidate ranking.
#'
#' @param model A \code{whiten_model} or \code{whiten_tune} object.
#' @param data Optional original-space data matrix used to compute
#'   diagnostics.
#' @param Z Optional whitened matrix. If missing and \code{data} is provided,
#'   \code{predict(model, data)} is used.
#' @param tune_result Optional tuning result from
#'   \code{auto_tune_whitening()}.
#' @param file Optional output path. The default, \code{NULL}, keeps the
#'   report in memory. Supplying a path creates any missing parent
#'   directories and replaces an existing file at that path.
#' @param digits Numeric formatting precision.
#'
#' @return A single character string containing the Markdown report by
#'   default. When writing a file, returns the path invisibly.
#'
#' @seealso \code{\link{whiten_model}}, \code{\link{auto_tune_whitening}}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 6), 200, 6)
#' m <- whiten_model(X, method = "ZCA", lambda = 0.1)
#' txt <- report_whitening(m, data = X)
#' cat(txt)
#'
#' @export
report_whitening <- function(model,
                             data = NULL,
                             Z = NULL,
                             tune_result = NULL,
                             file = NULL,
                             digits = 4) {
  if (inherits(model, "whiten_tune")) {
    tune_result <- model
    model <- model$best_model
  }

  if (!inherits(model, "whiten_model")) {
    stop("model must be a 'whiten_model' or 'whiten_tune' object.")
  }
  .ew_check(model)
  if (inherits(tune_result, "whiten_tune")) .ew_check(tune_result)

  if (!is.null(file) && (!is.character(file) || length(file) != 1L ||
                        is.na(file) || !nzchar(trimws(file)) || dir.exists(file))) {
    stop("file must be NULL or a single non-empty file path.")
  }

  if (!is.null(data)) {
    if (!is.matrix(data) || !is.numeric(data) || any(!is.finite(data))) {
      stop("data must be a finite numeric matrix.")
    }
  }

  if (is.null(Z) && !is.null(data)) {
    Z <- stats::predict(model, data)
  }

  diagnostics <- NULL
  if (!is.null(Z)) {
    diagnostics <- check_whitening(Z)
  }

  fmt <- function(x) {
    if (is.null(x)) return("NULL")
    if (length(x) == 1L && is.na(x)) return("NA")
    if (is.numeric(x)) return(format(signif(x, digits = digits), trim = TRUE, scientific = FALSE))
    as.character(x)
  }

  lines <- c(
    "# Whitening Report",
    "",
    sprintf("- Generated at: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("- Method: %s", model$method),
    sprintf("- Dimensions: %s -> %s", fmt(model$dim_in), fmt(model$dim_out)),
    sprintf("- n_comp: %s", fmt(model$n_comp)),
    sprintf("- var_threshold: %s", fmt(model$var_threshold)),
    sprintf("- explained_var: %s", fmt(model$explained_var)),
    sprintf("- lambda: %s", fmt(model$lambda)),
    sprintf("- lambda_input: %s", fmt(model$lambda_input)),
    if (!is.null(model$lambda_update)) sprintf("- lambda_update: %s", model$lambda_update),
    sprintf("- lambda_method: %s", fmt(model$lambda_method)),
    sprintf("- shrink_target: %s", fmt(if (!is.null(model$shrink_target)) model$shrink_target else "identity")),
    sprintf("- cov_estimator: %s", fmt(model$cov_estimator)),
    if (identical(model$cov_estimator, "regularized_tyler"))
      "- Regularization: lambda enters each Tyler iteration",
    if (!is.null(model$tyler_converged)) sprintf("- tyler_converged: %s", model$tyler_converged),
    if (!is.null(model$tyler_iterations)) sprintf("- tyler_iterations: %d", model$tyler_iterations),
    sprintf("- sample_weighted: %s", fmt(model$sample_weighted)),
    sprintf("- eig_method: %s", fmt(model$eig_method)),
    sprintf("- fast: %s", fmt(model$fast)),
    sprintf("- n_obs: %s", fmt(model$n_obs)),
    sprintf("- update_count: %s", fmt(model$update_count))
  )

  lines <- c(lines, "")
  lines <- c(lines, "## Whitening Diagnostics", "")
  if (is.null(diagnostics)) {
    lines <- c(lines, "Diagnostics unavailable (provide `data` or `Z`).")
  } else {
    lines <- c(
      lines,
      sprintf("- rank: %d/%d", diagnostics$rank, diagnostics$dim),
      sprintf("- logdet: %s", fmt(diagnostics$logdet)),
      sprintf("- diag_mean: %s", fmt(diagnostics$diag_mean)),
      sprintf("- diag_min: %s", fmt(min(diagnostics$diag_range))),
      sprintf("- diag_max: %s", fmt(max(diagnostics$diag_range))),
      sprintf("- offdiag_frob: %s", fmt(diagnostics$offdiag_frob))
    )
  }

  tune_obj <- if (!is.null(tune_result) && inherits(tune_result, "whiten_tune")) tune_result else NULL
  if (!is.null(tune_obj)) {
    lines <- c(lines, "", "## Tuning Summary", "")
    lines <- c(lines, sprintf("- Scoring: %s", tune_obj$scoring))
    if (!is.null(tune_obj$dimension_policy)) {
      lines <- c(lines, sprintf("- Dimension policy: %s", tune_obj$dimension_policy))
    }
    if (isTRUE(tune_obj$min_explained_var > 0)) {
      lines <- c(lines, sprintf("- Minimum retained fraction per fold: %s", fmt(tune_obj$min_explained_var)))
    }
    if (identical(tune_obj$scoring, "gaussian_loglik")) {
      lines <- c(lines, "- Mean held-out log density in original channel space (nats per observation, equal fold weights)")
    }
    lines <- c(lines, sprintf("- CV folds: %s", tune_obj$cv_folds))
    if (NROW(tune_obj$failures)) {
      lines <- c(lines, sprintf("- Failed evaluations: %d (see `failures` in the tuning result)",
                                nrow(tune_obj$failures)))
    }
    lines <- c(lines, "")

    tab <- if (is.null(tune_obj$distinct_ranking)) tune_obj$ranking else tune_obj$distinct_ranking
    if (is.null(tab) || nrow(tab) == 0L) {
      lines <- c(lines, "No ranking rows available.")
    } else {
      lines <- c(lines, "| method | n_comp | var_threshold | lambda | cov_estimator | mean_score | sd_score | n_success | mean_explained_var | equivalent_methods |")
      lines <- c(lines, "|---|---:|---:|---|---|---:|---:|---:|---:|---|")
      for (i in seq_len(nrow(tab))) {
        lines <- c(lines, sprintf(
          "| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |",
          fmt(tab$method[[i]]),
          fmt(tab$n_comp[[i]]),
          fmt(tab$var_threshold[[i]]),
          fmt(tab$lambda[[i]]),
          fmt(tab$cov_estimator[[i]]),
          fmt(tab$mean_score[[i]]),
          fmt(tab$sd_score[[i]]),
          fmt(tab$n_success[[i]]),
          if (is.null(tab$mean_explained_var)) "NA" else fmt(tab$mean_explained_var[[i]]),
          if (is.null(tab$equivalent_methods)) "" else tab$equivalent_methods[[i]]
        ))
      }
    }
  }

  text <- paste(lines, collapse = "\n")
  if (is.null(file)) {
    return(text)
  }

  out_dir <- dirname(file)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  writeLines(lines, con = file, useBytes = TRUE)
  invisible(file)
}
