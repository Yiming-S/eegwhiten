############################################################
# Convenience wrappers for single-matrix and batch whitening
############################################################

# Keep indices in the original row space so labels and weights stay aligned.
.prepare_whiten_rows <- function(X, sample_weight, na_action) {
  if (!is.matrix(X)) stop("X must be a matrix.")
  if (!is.numeric(X)) stop("X must be a numeric matrix.")
  if (!is.null(sample_weight) &&
      (!is.numeric(sample_weight) || length(sample_weight) != nrow(X))) {
    stop("sample_weight must be a numeric vector with length nrow(X).")
  }
  kept <- seq_len(nrow(X))
  finite <- is.finite(X)
  if (!all(finite)) {
    if (na_action == "error") stop("X must contain only finite values.")
    kept <- which(rowSums(finite) == ncol(X))
    warning(sprintf("Dropped %d row(s) of X containing non-finite values.", nrow(X) - length(kept)))
    X <- X[kept, , drop = FALSE]
    if (!is.null(sample_weight)) sample_weight <- sample_weight[kept]
  }
  list(X = X, weights = sample_weight, kept_rows = kept)
}

#' One-shot whitening for a single EEG matrix
#'
#' Convenience wrapper around \code{whiten_model()} that fits
#' a whitening model on \code{X} and immediately applies it to
#' \code{X}, returning both the whitened data and the underlying
#' model parameters.
#'
#' @param X Numeric matrix [n_trials x n_channels].
#' @param center Logical; whether to subtract the column means.
#' @param method Whitening method; one of \code{"SVD"}, \code{"ZCA"},
#'   \code{"ZCA-cor"}, \code{"PCA"}, \code{"PCA-cor"}, \code{"Cholesky"}.
#'   Underscore aliases \code{"ZCA_cor"} and \code{"PCA_cor"} are also accepted.
#' @param n_comp Integer (optional); number of components to keep for
#'   \code{"PCA"}, \code{"PCA-cor"}, and \code{"SVD"}.
#' @param var_threshold Numeric in (0, 1]; cumulative explained-variance
#'   threshold for automatic \code{n_comp} selection.
#' @param lambda Numeric in [0, 1] or \code{"auto"}; covariance shrinkage
#'   strength.
#' @param lambda_method Method used when \code{lambda = "auto"}.
#'   One of \code{"oas"} or \code{"lw"}.
#' @param shrink_target Covariance shrinkage target; one of \code{"identity"}
#'   or \code{"diagonal"}. See \code{\link{whiten_model}}.
#' @param na_action How to handle non-finite values in \code{X}; one of
#'   \code{"error"} or \code{"omit"}.
#' @param sample_weight Optional non-negative sample weights with
#'   length \code{nrow(X)}.
#' @param cov_estimator One of \code{"empirical"}, \code{"mcd"},
#'   \code{"tyler"} or \code{"regularized_tyler"}. The last option requires
#'   \code{center = TRUE}, a numeric \code{lambda} in (0, 1] and the identity
#'   target. See \code{\link{whiten_model}} for the iteration and scale.
#' @inheritParams whiten_model
#' @param eig_method Eigen solver backend; one of \code{"auto"},
#'   \code{"base"}, or \code{"rspectra"}.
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
#' @return A list with components:
#'   \item{Z}{Whitened data matrix.}
#'   \item{kept_rows}{Indices in the original input corresponding to rows of Z.}
#'   \item{W}{Whitening matrix.}
#'   \item{center}{Centering vector used.}
#'   \item{method}{Method name.}
#'   \item{n_comp}{Number of retained components (if applicable).}
#'   \item{var_threshold}{Variance threshold used for automatic selection.}
#'   \item{explained_var}{Cumulative explained variance of retained components.}
#'   \item{lambda}{Shrinkage value used during fitting.}
#'   \item{lambda_method}{Automatic shrinkage estimator, if used.}
#'   \item{model}{The fitted \code{whiten_model} object.}
#'
#' @seealso \code{\link{whiten_model}} for the fit/transform workflow,
#'   \code{\link{whiten_batch}} for batch whitening.
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(200 * 16), 200, 16)
#' colnames(X) <- paste0("Ch", seq_len(16))
#' res <- whiten_matrix(X, center = TRUE, method = "PCA")
#' str(res$Z)
#'
#' @export
whiten_matrix <- function(X, center = TRUE,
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

  model <- whiten_model(
    X,
    center = center,
    method = method,
    n_comp = n_comp,
    var_threshold = var_threshold,
    lambda = lambda,
    lambda_method = lambda_method,
    shrink_target = shrink_target,
    na_action = na_action,
    sample_weight = sample_weight,
    cov_estimator = cov_estimator,
    tyler_tol = tyler_tol,
    tyler_max_iter = tyler_max_iter,
    tyler_eps = tyler_eps,
    eig_method = eig_method,
    fast = fast,
    sign_reference = sign_reference
  )
  if (length(model$kept_rows) < nrow(X)) X <- X[model$kept_rows, , drop = FALSE]
  Z <- stats::predict(model, X)
  
  list(
    Z      = Z,
    kept_rows = model$kept_rows,
    W      = model$W,
    center = model$center,
    method = model$method,
    n_comp = model$n_comp,
    var_threshold = model$var_threshold,
    explained_var = model$explained_var,
    lambda = model$lambda,
    lambda_method = model$lambda_method,
    model  = model
  )
}

# Catch errors at the individual input, before mclapply can label the
# worker's entire group of jobs as failed. Send only the message to the parent.
.batch_input <- function(i, expr, defer = FALSE) {
  tryCatch(expr, error = function(e) {
    failure <- simpleError(sprintf("X_list[[%d]]: %s", i, conditionMessage(e)))
    if (defer) return(failure)
    stop(failure)
  })
}

#' Batch whitening for a list of EEG matrices
#'
#' Fit separate transforms, reuse the first fit across matrices, align to
#' a shared covariance or recenter each domain. For train/test evaluation,
#' use \code{mode = "shared_model"} with the training matrix first, or fit
#' \code{\link{whiten_model}} on training data and call \code{predict()}.
#'
#' @param X_list Nonempty list of numeric matrices with observations in
#'   rows and channels in columns. In \code{"ea"} mode the list may instead
#'   contain square channel covariance matrices. Shared models and EA
#'   require matching channels across matrices.
#' @param center Logical. Subtract column means before transforming raw
#'   data. Shared models reuse the first matrix's means. Other modes use
#'   each matrix's own means. Ignored for precomputed covariances.
#' @param method Whitening method for independent and shared models.
#'   One of \code{"SVD"}, \code{"ZCA"},
#'   \code{"ZCA-cor"}, \code{"PCA"}, \code{"PCA-cor"}, \code{"Cholesky"}.
#'   Underscore aliases \code{"ZCA_cor"} and \code{"PCA_cor"} are also accepted.
#' @param n_comp Integer (optional); number of components to keep for
#'   \code{"PCA"}, \code{"PCA-cor"}, and \code{"SVD"}.
#' @param var_threshold Numeric in (0, 1]; cumulative explained-variance
#'   threshold for automatic \code{n_comp} selection.
#' @param lambda Numeric in [0, 1] or \code{"auto"}; covariance shrinkage
#'   strength. If omitted, \code{"ea"} and \code{"recenter"} use zero
#'   shrinkage for backward compatibility. In these modes, an explicit
#'   \code{"auto"} estimates shrinkage separately for each raw matrix.
#'   Supplied covariances require numeric shrinkage. Other modes default
#'   to automatic estimation.
#' @param lambda_method Method used when \code{lambda = "auto"}.
#'   One of \code{"oas"} or \code{"lw"} for the identity target.
#'   The diagonal target uses the Schaefer-Strimmer estimator.
#' @param shrink_target Covariance shrinkage target; one of \code{"identity"}
#'   or \code{"diagonal"}. See \code{\link{whiten_model}}.
#' @param na_action How to handle non-finite values; one of \code{"error"} or
#'   \code{"omit"} (drop offending rows). Applied for the
#'   \code{"independent"}, \code{"shared_model"}, and \code{"recenter"} modes;
#'   for \code{mode = "ea"} pre-clean the inputs instead.
#' @param sample_weight Optional nonnegative observation weights. Supply
#'   one vector for a single fit or a list with one entry per input.
#'   Shared models use only the first matrix's weights. EA and recentering
#'   ignore weights with a warning.
#' @param cov_estimator For independent or shared models, one of
#'   \code{"empirical"}, \code{"mcd"}, \code{"tyler"} or
#'   \code{"regularized_tyler"}. The last option requires \code{center = TRUE},
#'   a numeric \code{lambda} in (0, 1] and the identity target.
#' @inheritParams whiten_model
#' @param eig_method Eigen solver backend; one of \code{"auto"},
#'   \code{"base"}, or \code{"rspectra"}.
#' @param fast Logical; if \code{TRUE}, allow faster approximate settings
#'   for iterative eigensolvers.
#' @param sign_reference Optional reference vectors used for stable component
#'   sign orientation in \code{"PCA"}, \code{"PCA-cor"}, and \code{"SVD"}.
#'   Supply a finite numeric matrix with one row per channel and at least
#'   one column, such as a previous fit's \code{U}. Rows match by channel
#'   name when both sides are named, otherwise by position. Columns match
#'   by position. Missing or orthogonal directions use the largest absolute
#'   coefficient to determine the sign.
#' @param shared_model Deprecated logical flag. Use \code{mode = "shared_model"}.
#' @param mode Batch whitening strategy:
#'   \code{"independent"} (fit each matrix separately),
#'   \code{"shared_model"} (fit once on first matrix),
#'   \code{"ea"} (Euclidean Alignment with a single global reference covariance),
#'   or \code{"recenter"} (fit a separate covariance reference to each raw
#'   matrix using \code{\link{recenter}}).
#' @param ea_mean Mean type used in \code{"ea"} mode; one of
#'   \code{"riemann"}, \code{"logeuclid"}, or \code{"euclid"}.
#' @param ea_input Input interpretation in \code{"ea"} mode; one of
#'   \code{"auto"}, \code{"raw"}, or \code{"cov"}.
#' @param ea_tol Tolerance for Riemannian mean convergence in \code{"ea"} mode.
#' @param ea_max_iter Maximum iterations for Riemannian mean in \code{"ea"} mode.
#' @param ea_trim Fraction excluded from the reference mean in \code{"ea"}
#'   mode. All matrices are transformed. See \code{\link{spd_mean}}.
#' @param parallel Logical. Use forked workers for per-matrix operations
#'   on Unix-like systems. Other platforms warn and run sequentially.
#' @param n_cores Positive integer giving the maximum number of workers.
#'   A single worker or a single input uses sequential processing.
#'
#' @details The method, component selection, covariance estimator, Tyler
#'   controls, eigensolver settings and sign reference apply only to
#'   independent and shared whitening models.
#'
#'   In \code{"ea"} and \code{"recenter"} modes, shrinkage affects
#'   reference estimation only. In \code{"ea"} mode it precedes trimming.
#'   The fitted transform is applied to the original signals or covariances.
#'   EA fits its common reference on the whole list. For a training-only
#'   reference, use \code{\link{euclidean_alignment}} on the training
#'   matrices and apply its model to held-out data with \code{predict()}.
#'
#'   An error in an individual fit or prediction stops the batch.
#'   Sequential and parallel processing report the first failing input
#'   in list order with its index and the original error message. No
#'   partial list is returned. Errors in a shared reference can concern
#'   the entire batch.
#'
#' @return A list in input order, preserving input names. Each entry has
#'   the transformed matrix \code{Z}, original row indices \code{kept_rows},
#'   transform \code{W}, centering vector \code{center}, \code{method},
#'   \code{lambda}, \code{lambda_method} and the following mode-specific
#'   fields:
#'   \describe{
#'     \item{\code{independent}}{The result of \code{\link{whiten_matrix}}
#'       for that input, including its own fitted \code{model}.}
#'     \item{\code{shared_model}}{The same fields, with a single
#'       \code{whiten_model} fitted to the first input and reused in each
#'       entry. The model is also stored in the list's \code{model} attribute.}
#'     \item{\code{ea}}{A shared \code{ea_model} in each entry and in the
#'       \code{model} attribute. With covariance input, \code{Z} is an
#'       aligned covariance and \code{center} is \code{NULL}.}
#'     \item{\code{recenter}}{A separate reference transform for each
#'       matrix. The \code{model} field is \code{NULL}.}
#'   }
#'   EA and recentering also report \code{shrink_target}. They use
#'   \code{NULL} for \code{n_comp} and \code{var_threshold} and
#'   \code{NA} for \code{explained_var}.
#'
#' @seealso \code{\link{whiten_matrix}}, \code{\link{whiten_model}},
#'   \code{\link{euclidean_alignment}} for direct EA access.
#'
#' @examples
#' set.seed(1)
#' X_list <- list(
#'   matrix(rnorm(200 * 8), 200, 8),
#'   matrix(rnorm(180 * 8), 180, 8)
#' )
#' out <- whiten_batch(X_list, mode = "shared_model",
#'                     method = "PCA", n_comp = 4, lambda = 0.1)
#' length(out)
#'
#' @export
whiten_batch <- function(X_list, center = TRUE,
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
                         shared_model = FALSE,
                         mode = c("independent", "shared_model", "ea", "recenter"),
                         ea_mean = c("logeuclid", "riemann", "euclid"),
                         ea_input = c("auto", "raw", "cov"),
                         ea_tol = 1e-6,
                         ea_max_iter = 50,
                         parallel = FALSE,
                         n_cores = 1L,
                         shrink_target = c("identity", "diagonal"),
                         na_action = c("error", "omit"),
                         ea_trim = 0) {
  if (length(method) > 1L) method <- method[[1L]]
  method <- .normalize_whiten_method(method)
  lambda_method <- match.arg(lambda_method)
  shrink_target <- match.arg(shrink_target)
  na_action <- match.arg(na_action)
  cov_estimator <- match.arg(cov_estimator)
  eig_method <- match.arg(eig_method)
  mode <- match.arg(mode)
  if (mode %in% c("ea", "recenter")) {
    if (missing(lambda)) lambda <- 0
    .check_alignment_lambda(lambda)
  }
  ea_mean <- match.arg(ea_mean)
  ea_input <- match.arg(ea_input)
  .check_trim(ea_trim)
  if (ea_trim > 0 && mode != "ea") stop("ea_trim requires mode = 'ea'.")
  if (!is.list(X_list)) stop("X_list must be a list of matrices.")
  if (length(X_list) == 0L) stop("X_list must not be empty.")
  if (!is.logical(shared_model) || length(shared_model) != 1L || is.na(shared_model)) {
    stop("shared_model must be TRUE or FALSE.")
  }
  if (!is.logical(parallel) || length(parallel) != 1L || is.na(parallel)) {
    stop("parallel must be TRUE or FALSE.")
  }
  if (!is.numeric(n_cores) || length(n_cores) != 1L || !is.null(dim(n_cores)) ||
      !is.finite(n_cores) || n_cores < 1 || n_cores > .Machine$integer.max ||
      n_cores != floor(n_cores)) {
    stop("n_cores must be a positive integer.")
  }
  n_cores <- min(as.integer(n_cores), length(X_list))
  if (parallel && .Platform$OS.type != "unix") {
    warning("parallel = TRUE is only supported on Unix-like systems; falling back to sequential processing.")
    parallel <- FALSE
  }

  apply_list <- function(fun) {
    indices <- seq_along(X_list)
    if (!parallel || n_cores <= 1L) {
      out <- lapply(indices, function(i) .batch_input(i, fun(i)))
    } else {
      out <- parallel::mclapply(indices, function(i) .batch_input(i, fun(i), defer = TRUE),
                                mc.cores = n_cores)
      for (i in indices) {
        value <- out[[i]]
        if (inherits(value, "error")) stop(value)
        # mclapply can return NULL or a try-error if a worker itself fails.
        if (is.null(value) || inherits(value, "try-error")) {
          detail <- if (is.null(value)) "worker returned no result" else as.character(value)
          stop(sprintf("X_list[[%d]]: %s", i, detail), call. = FALSE)
        }
      }
    }
    names(out) <- names(X_list)
    out
  }

  resolve_weights <- function(w_arg, mats, mode) {
    n_list <- length(mats)
    out <- vector("list", n_list)
    if (is.null(w_arg)) return(out)

    if (is.list(w_arg)) {
      if (length(w_arg) != n_list) {
        stop("When sample_weight is a list, it must have the same length as X_list.")
      }
      for (i in seq_len(n_list)) {
        out[i] <- list(.batch_input(i, .validate_sample_weight(w_arg[[i]], nrow(mats[[i]]))))
      }
      return(out)
    }

    if (!is.numeric(w_arg) || any(!is.finite(w_arg))) {
      stop("sample_weight must be NULL, a numeric vector, or a list of numeric vectors.")
    }

    if (n_list == 1L || identical(mode, "shared_model")) {
      out[[1L]] <- .batch_input(1L, .validate_sample_weight(w_arg, nrow(mats[[1L]]),
                                                         allow_null = FALSE))
      return(out)
    }

    stop("For multiple matrices in independent mode, sample_weight must be a list with one weight vector per matrix.")
  }

  if (shared_model && identical(mode, "independent")) {
    warning("'shared_model' parameter is deprecated; use mode = 'shared_model' instead.", call. = FALSE)
    mode <- "shared_model"
  }
  if (cov_estimator == "regularized_tyler" && mode %in% c("ea", "recenter")) {
    stop("Regularized Tyler requires mode='independent' or mode='shared_model'.")
  }
  if (mode == "independent" && length(X_list) > 1L) {
    warning("Independent per-matrix whitening may remove between-session covariance structure. Consider mode = 'ea' or mode = 'shared_model'.")
  }
  weight_list <- resolve_weights(sample_weight, X_list, mode)
  
  if (mode == "recenter") {
    if (any(vapply(weight_list, Negate(is.null), logical(1)))) {
      warning("sample_weight is ignored when mode = 'recenter'.")
    }
    out <- apply_list(function(i) {
      input <- .prepare_whiten_rows(X_list[[i]], NULL, na_action)
      rc <- recenter(input$X, center = center, lambda = lambda,
                     lambda_method = lambda_method, shrink_target = shrink_target)
      list(
        Z = rc$Z,
        kept_rows = input$kept_rows,
        W = rc$W,
        center = rc$center,
        method = "recenter",
        n_comp = NULL,
        var_threshold = NULL,
        explained_var = NA_real_,
        lambda = rc$lambda,
        lambda_method = rc$lambda_method,
        shrink_target = rc$shrink_target,
        model = NULL
      )
    })
    attr(out, "alignment") <- "recenter"
    return(out)
  }

  if (mode == "ea") {
    if (any(vapply(weight_list, Negate(is.null), logical(1)))) {
      warning("sample_weight is ignored when mode = 'ea'.")
    }
    ea <- tryCatch(euclidean_alignment(
      X_list,
      input = ea_input,
      mean_method = ea_mean,
      center = center,
      tol = ea_tol,
      max_iter = ea_max_iter,
      trim = ea_trim,
      lambda = lambda,
      lambda_method = lambda_method,
      shrink_target = shrink_target
    ), error = function(e) {
      # EA validates all matrices together. Identify a malformed input on
      # failure without scanning the full data twice on successful calls.
      for (i in seq_along(X_list)) {
        x <- X_list[[i]]
        if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x))) {
          .batch_input(i, stop(e))
        }
      }
      stop(e)
    })
    
    out <- apply_list(function(i) {
      Z <- ea$aligned[[i]]
      list(
        Z = Z,
        kept_rows = seq_len(nrow(Z)),
        W = ea$W,
        center = if (ea$input_type == "raw") ea$centers[[i]] else NULL,
        method = "EA",
        n_comp = NULL,
        var_threshold = NULL,
        explained_var = NA_real_,
        lambda = ea$model$lambda[[i]],
        lambda_method = ea$model$lambda_method,
        shrink_target = ea$model$shrink_target,
        model = ea$model
      )
    })
    
    attr(out, "shared_model") <- TRUE
    attr(out, "model") <- ea$model
    attr(out, "alignment") <- "ea"
    return(out)
  }
  
  if (mode == "shared_model") {
    model <- .batch_input(1L, whiten_model(
      X_list[[1L]],
      center = center,
      method = method,
      n_comp = n_comp,
      var_threshold = var_threshold,
      lambda = lambda,
      lambda_method = lambda_method,
      shrink_target = shrink_target,
      na_action = na_action,
      sample_weight = weight_list[[1L]],
      cov_estimator = cov_estimator,
      tyler_tol = tyler_tol,
      tyler_max_iter = tyler_max_iter,
      tyler_eps = tyler_eps,
      eig_method = eig_method,
      fast = fast,
      sign_reference = sign_reference
    ))

    out <- apply_list(function(i) {
      X <- X_list[[i]]
      if (i == 1L) {
        kept <- model$kept_rows
        if (length(kept) < nrow(X)) X <- X[kept, , drop = FALSE]
      } else {
        input <- .prepare_whiten_rows(X, NULL, na_action)
        kept <- input$kept_rows
        X <- input$X
      }
      Z <- stats::predict(model, X)
      list(
        Z      = Z,
        kept_rows = kept,
        W      = model$W,
        center = model$center,
        method = model$method,
        n_comp = model$n_comp,
        var_threshold = model$var_threshold,
        explained_var = model$explained_var,
        lambda = model$lambda,
        lambda_method = model$lambda_method,
        model  = model
      )
    })
    
    attr(out, "shared_model") <- TRUE
    attr(out, "model") <- model
    return(out)
  }
  
  apply_list(
    function(i) {
      whiten_matrix(
        X_list[[i]],
        center = center,
        method = method,
        n_comp = n_comp,
        var_threshold = var_threshold,
        lambda = lambda,
        lambda_method = lambda_method,
        shrink_target = shrink_target,
        na_action = na_action,
        sample_weight = weight_list[[i]],
        cov_estimator = cov_estimator,
        tyler_tol = tyler_tol,
        tyler_max_iter = tyler_max_iter,
        tyler_eps = tyler_eps,
        eig_method = eig_method,
        fast = fast,
        sign_reference = sign_reference
      )
    }
  )
}
