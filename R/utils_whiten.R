
############################################################
# FILENAME: utils_whiten.R
# DESCRIPTION: Internal utilities
# UPDATES: Added check_condition
############################################################

# Set dimnames and method attribute on a matrix
.set_matrix_attr <- function(x, row_names, col_names, method) {
  if (!is.null(row_names)) rownames(x) <- row_names
  if (!is.null(col_names)) colnames(x) <- col_names
  attr(x, "method") <- method
  x
}

# Validate a probability-like scalar in [0, 1]
.check_unit_interval <- function(x, name, allow_char_auto = FALSE) {
  if (allow_char_auto && is.character(x)) {
    if (length(x) != 1L || !(x %in% "auto")) {
      stop(sprintf("%s must be numeric in [0, 1] or the string 'auto'.", name))
    }
    return(invisible(x))
  }

  if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
    stop(sprintf("%s must be a single finite numeric value in [0, 1].", name))
  }
  if (x < 0 || x > 1) {
    stop(sprintf("%s must be between 0 and 1.", name))
  }
  invisible(x)
}

# Validate cumulative explained-variance threshold in (0, 1]
.check_var_threshold <- function(var_threshold) {
  if (is.null(var_threshold)) return(invisible(NULL))
  if (!is.numeric(var_threshold) || length(var_threshold) != 1L || !is.finite(var_threshold)) {
    stop("var_threshold must be a single finite numeric value in (0, 1].")
  }
  if (var_threshold <= 0 || var_threshold > 1) {
    stop("var_threshold must be in (0, 1].")
  }
  invisible(var_threshold)
}

# Canonicalize user-facing whitening method names
.normalize_whiten_method <- function(method) {
  if (!is.character(method) || length(method) != 1L || is.na(method)) {
    stop("method must be a single non-missing character string.")
  }

  aliases <- c(
    "SVD" = "SVD",
    "svd" = "SVD",
    "ZCA" = "ZCA",
    "zca" = "ZCA",
    "ZCA-cor" = "ZCA-cor",
    "ZCA_cor" = "ZCA-cor",
    "zca-cor" = "ZCA-cor",
    "zca_cor" = "ZCA-cor",
    "PCA" = "PCA",
    "pca" = "PCA",
    "PCA-cor" = "PCA-cor",
    "PCA_cor" = "PCA-cor",
    "pca-cor" = "PCA-cor",
    "pca_cor" = "PCA-cor",
    "Cholesky" = "Cholesky",
    "cholesky" = "Cholesky"
  )

  key <- trimws(method)
  if (!key %in% names(aliases)) {
    stop("Unknown method. Use one of: SVD, ZCA, ZCA-cor, PCA, PCA-cor, Cholesky.")
  }
  aliases[[key]]
}

# Map canonical method names to concrete function names
.method_to_function <- function(method) {
  method <- .normalize_whiten_method(method)
  switch(
    method,
    "PCA-cor" = "PCA_cor",
    "ZCA-cor" = "ZCA_cor",
    method
  )
}

# Methods that support dimensionality reduction
.is_reduction_method <- function(method) {
  .normalize_whiten_method(method) %in% c("PCA", "PCA-cor", "SVD")
}

# Dense eigen() avoids iterative setup on small problems and when the
# requested subspace occupies most of the matrix. Explicit requests still
# select the optional solver wherever it supports the dimensions.
.partial_solver <- function(d, k, method) {
  d >= 3L && k < d && (method == "rspectra" ||
    (method == "auto" && d >= 48L && k <= d / 2))
}

# Unified SPD eigendecomposition helper with optional top-k solver.
# precomp may carry a previously computed full decomposition (values, vectors)
# of the same matrix; when it holds at least k components it is reused directly,
# which avoids recomputing the eigendecomposition inside whitening methods.
.eigen_spd <- function(Sigma,
                       k = NULL,
                       method = c("auto", "base", "rspectra"),
                       fast = FALSE,
                       precomp = NULL) {
  method <- match.arg(method)
  if (!is.matrix(Sigma) || !is.numeric(Sigma)) {
    stop("Sigma must be a numeric matrix.")
  }
  d <- ncol(Sigma)
  if (nrow(Sigma) != d) {
    stop("Sigma must be square.")
  }
  if (is.null(k)) {
    k <- d
  } else {
    if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 1 || k > d || k != as.integer(k)) {
      stop("k must be an integer between 1 and ncol(Sigma).")
    }
    k <- as.integer(k)
  }

  if (!is.null(precomp) && !is.null(precomp$values) && !is.null(precomp$vectors) &&
      length(precomp$values) >= k && ncol(precomp$vectors) >= k &&
      nrow(precomp$vectors) == d) {
    return(list(
      values = precomp$values[seq_len(k)],
      vectors = precomp$vectors[, seq_len(k), drop = FALSE],
      engine = if (!is.null(precomp$engine)) precomp$engine else "precomp"
    ))
  }

  # A full spectrum always uses eigen(). Avoid loading RSpectra and its
  # dependencies unless a partial solve is possible or it was requested.
  use_rs <- .partial_solver(d, k, method)
  if ((use_rs || method == "rspectra") && !requireNamespace("RSpectra", quietly = TRUE)) {
    if (method == "rspectra") {
      stop("eig_method = 'rspectra' requires package 'RSpectra'.")
    }
    use_rs <- FALSE
  }

  if (use_rs) {
    opts <- if (fast) list(tol = 1e-4, maxitr = 1000) else list()
    # Avoid absolute solver tolerances distorting tiny voltage covariances.
    magnitude <- max(abs(Sigma))
    if (magnitude == 0) stop("Sigma must be positive-definite.")
    rs <- tryCatch(
      RSpectra::eigs_sym(.symmetrize(Sigma) / magnitude, k = k,
                         which = "LM", opts = opts),
      error = function(e) {
        if (method == "rspectra") stop(e)
        NULL
      }
    )
    if (length(rs$values) == k && all(is.finite(rs$values)) &&
        all(is.finite(rs$vectors))) {
      ord <- order(rs$values, decreasing = TRUE)
      return(list(values = rs$values[ord] * magnitude,
                  vectors = rs$vectors[, ord, drop = FALSE], engine = "RSpectra"))
    }
    if (method == "rspectra") {
      stop("RSpectra failed to return the requested eigenvalues. Try eig_method = 'base'.")
    }
    # Automatic selection tolerates iterative non-convergence.
  }

  eig <- eigen(Sigma, symmetric = TRUE)
  values <- eig$values
  vectors <- eig$vectors
  if (k < d) {
    values <- values[seq_len(k)]
    vectors <- vectors[, seq_len(k), drop = FALSE]
  }
  list(values = values, vectors = vectors, engine = "eigen")
}

# Validate optional sample weights
.validate_sample_weight <- function(sample_weight, n, allow_null = TRUE) {
  if (is.null(sample_weight)) {
    if (allow_null) return(NULL)
    stop("sample_weight must not be NULL.")
  }
  if (!is.numeric(sample_weight) || length(sample_weight) != n || any(!is.finite(sample_weight))) {
    stop("sample_weight must be a finite numeric vector with length nrow(X).")
  }
  if (any(sample_weight < 0)) {
    stop("sample_weight must be non-negative.")
  }
  if (sum(sample_weight) <= .Machine$double.eps) {
    stop("sum(sample_weight) must be positive.")
  }
  as.numeric(sample_weight)
}

# Keep the raw moments for older readers. Use the centered cross-product
# directly for fitting, even when a large DC offset dominates the raw sums.
.weighted_moments <- function(X, sample_weight = NULL, center = TRUE) {
  n <- nrow(X)
  w <- .validate_sample_weight(sample_weight, n, allow_null = TRUE)
  if (is.null(w)) {
    sw <- sw2 <- n
    sum_x <- colSums(X)
  } else {
    sw <- sum(w)
    sw2 <- sum(w ^ 2)
    sum_x <- colSums(X * w)
  }
  mu <- sum_x / sw
  if (center && is.null(w)) {
    # Each column of the transpose is one observation. R recycles mu
    # down that column without expanding it to a second full-sized array.
    S <- tcrossprod(t(X) - mu)
  } else {
    if (center) X <- .center_cols(X, mu)
    if (!is.null(w)) X <- X * sqrt(w)
    S <- crossprod(X)
  }
  list(sum_w = sw, sum_w2 = sw2, sum_x = sum_x,
       sum_xx = if (center) S + sw * tcrossprod(mu) else S,
       scatter = if (center) S, mean = mu)
}

# Only models saved without centered scatter need the raw-moment fallback.
.cov_from_moments <- function(sum_w, sum_w2, sum_x, sum_xx, center = TRUE,
                              scatter = NULL, mu = sum_x / sum_w) {
  if (center) {
    if (is.null(scatter)) scatter <- sum_xx - sum_w * tcrossprod(mu)
  } else {
    mu <- rep(0, length(sum_x))
    scatter <- sum_xx
  }
  denom <- sum_w - (sum_w2 / sum_w)
  if (!is.finite(denom) || denom <= .Machine$double.eps) {
    stop("Insufficient effective sample size for covariance estimation.")
  }
  list(
    cov = .symmetrize(scatter / denom),
    mean = mu,
    denom = denom
  )
}

# Empirical covariance with optional sample weights
.cov_empirical <- function(X, center = TRUE, sample_weight = NULL) {
  m <- .weighted_moments(X, sample_weight = sample_weight, center = center)
  cfit <- .cov_from_moments(
    sum_w = m$sum_w,
    sum_w2 = m$sum_w2,
    sum_x = m$sum_x,
    sum_xx = m$sum_xx,
    center = center,
    scatter = m$scatter,
    mu = m$mean
  )
  list(
    cov = cfit$cov,
    mean = cfit$mean,
    sum_w = m$sum_w,
    sum_w2 = m$sum_w2,
    sum_x = m$sum_x,
    sum_xx = m$sum_xx,
    scatter = m$scatter,
    denom = cfit$denom
  )
}

# Robust MCD covariance estimator
.cov_mcd <- function(X, center = TRUE, sample_weight = NULL) {
  if (!center) {
    stop("cov_estimator='mcd' requires center = TRUE.")
  }
  if (!is.null(sample_weight)) {
    stop("sample_weight is not supported for cov_estimator='mcd'.")
  }
  if (!requireNamespace("robustbase", quietly = TRUE)) {
    stop("cov_estimator='mcd' requires package 'robustbase'.")
  }
  fit <- robustbase::covMcd(X)
  list(
    cov = .symmetrize(fit$cov),
    mean = fit$center,
    sum_w = NA_real_,
    sum_w2 = NA_real_,
    sum_x = NULL,
    sum_xx = NULL,
    denom = NA_real_
  )
}

# Midpoint at exactly half the mass, matching median() for equal weights.
.weighted_median <- function(x, w) {
  if (all(w == w[1L])) return(stats::median(x))
  idx <- order(x)
  mass <- cumsum(w[idx])
  half <- sum(w) / 2
  k <- which(mass >= half)[1L]
  if (mass[k] == half && k < length(x)) {
    return(mean(x[idx[c(k, k + 1L)]]))
  }
  x[idx[k]]
}

# Unregularized Tyler iteration, with the original numerical ridge.
.tyler_shape <- function(Xc, S, w, tol, max_iter, eps) {
  d <- ncol(Xc)
  sw <- sum(w)
  S <- (S + eps * diag(d)) / (1 + eps)

  converged <- FALSE
  for (iter in seq_len(max_iter)) {
    Sinv <- tryCatch(
      chol2inv(chol(S)),
      error = function(e) chol2inv(chol(S + eps * diag(d)))
    )
    q <- rowSums((Xc %*% Sinv) * Xc)
    q <- pmax(q, eps)
    Xw <- Xc * sqrt(w / q)
    S_new <- (d / sw) * crossprod(Xw)
    S_new <- .symmetrize(S_new + eps * diag(d))
    tr_new <- sum(diag(S_new))
    if (!is.finite(tr_new) || tr_new <= eps) {
      S_new <- diag(1, d)
    } else {
      S_new <- S_new * (d / tr_new)
    }
    rel <- norm(S_new - S, type = "F") / pmax(norm(S, type = "F"), eps)
    S <- S_new
    if (rel < tol) {
      converged <- TRUE
      break
    }
  }
  list(shape = S, converged = converged, iterations = iter)
}

# Shared centering and scale calibration for both Tyler estimators.
.cov_tyler <- function(X,
                       center = TRUE,
                       sample_weight = NULL,
                       tol = 1e-6,
                       max_iter = 200,
                       eps = 1e-6,
                       lambda = NULL) {
  regularized <- !is.null(lambda)
  if (!center) {
    estimator <- if (regularized) "regularized_tyler" else "tyler"
    stop(sprintf("cov_estimator='%s' requires center = TRUE.", estimator))
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("tyler_tol must be a positive finite scalar.")
  }
  if (!is.numeric(max_iter) || length(max_iter) != 1L || !is.finite(max_iter) ||
      max_iter < 1 || max_iter != floor(max_iter) || max_iter > .Machine$integer.max) {
    stop("tyler_max_iter must be a positive integer.")
  }
  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps <= 0) {
    stop("tyler_eps must be a positive finite scalar.")
  }
  max_iter <- as.integer(max_iter)

  n <- nrow(X)
  d <- ncol(X)
  w <- .validate_sample_weight(sample_weight, n, allow_null = TRUE)
  if (is.null(w)) {
    w <- rep(1, n)
  } else if (any(w == 0)) {
    X <- X[w > 0, , drop = FALSE]
    w <- w[w > 0]
  }
  if (length(w) < 2L) stop("Tyler estimation requires at least two positive weights.")
  sw <- sum(w)
  sw2 <- sum(w ^ 2)
  mu <- colSums(X * w) / sw
  Xc <- sweep(X, 2, mu, "-")

  # Use one common scale to preserve relative channel amplitudes.
  if (regularized) {
    # A rounding residual in a constant column would otherwise define a
    # spurious direction once each observation is normalized to length one.
    mu <- mu + colSums(Xc * w) / sw
    Xc <- sweep(X, 2, mu, "-")
    scale2 <- sum(rowSums(Xc ^ 2) * (w / sw)) / d
  } else {
    S <- crossprod(Xc * sqrt(w / sw))
    scale2 <- mean(diag(S))
  }
  if (!is.finite(scale2) || scale2 <= 0) {
    stop("Tyler estimation requires positive, finite total variance.")
  }
  Xc <- Xc / sqrt(scale2)
  if (regularized) {
    fit <- .regularized_tyler_shape(Xc, w, lambda, tol, max_iter, eps)
  } else {
    fit <- .tyler_shape(Xc, S / scale2, w, tol, max_iter, eps)
  }
  S <- fit$shape
  if (!fit$converged) {
    warning(if (regularized) "Regularized Tyler" else "Tyler",
            " covariance estimator did not converge within max_iter.", call. = FALSE)
  }

  # Tyler's iteration estimates only the SHAPE (normalized to trace = d); it is
  # scale-free, so whitening with it would not produce unit-variance data.
  # Use the weighted median of the squared distances with Gaussian
  # calibration, then restore the original measurement units.
  Sinv <- tryCatch(
    chol2inv(chol(S)),
    error = function(e) chol2inv(chol(S + eps * diag(d)))
  )
  q_scale <- rowSums((Xc %*% Sinv) * Xc)
  valid <- is.finite(q_scale) & q_scale > 0
  if (!any(valid)) stop("Tyler estimation found no positive finite distances.")
  sigma2 <- .weighted_median(q_scale[valid], w[valid]) / stats::qchisq(0.5, df = d)
  if (!is.finite(sigma2) || sigma2 <= 0) {
    stop("Tyler estimation could not recover a positive finite scale.")
  }
  S <- S * (sigma2 * scale2)

  list(
    cov = S,
    mean = mu,
    tyler_converged = fit$converged,
    tyler_iterations = fit$iterations,
    sum_w = sw,
    sum_w2 = sw2,
    sum_x = colSums(X * w),
    sum_xx = crossprod(X, X * w),
    denom = sw - (sw2 / sw)
  )
}

# Unified covariance estimator dispatch
.estimate_covariance <- function(X,
                                 center = TRUE,
                                 sample_weight = NULL,
                                 cov_estimator = c("empirical", "mcd", "tyler", "regularized_tyler"),
                                 tyler_tol = 1e-6,
                                 tyler_max_iter = 200,
                                 tyler_eps = 1e-6,
                                 lambda = NULL) {
  cov_estimator <- match.arg(cov_estimator)
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("center must be TRUE or FALSE.")
  }
  if (cov_estimator == "empirical") {
    return(.cov_empirical(X, center = center, sample_weight = sample_weight))
  }
  if (cov_estimator == "mcd") {
    return(.cov_mcd(X, center = center, sample_weight = sample_weight))
  }
  if (cov_estimator == "regularized_tyler" &&
      (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) ||
       lambda <= 0 || lambda > 1)) {
    stop("cov_estimator='regularized_tyler' requires a numeric lambda in (0, 1].")
  }
  .cov_tyler(
    X,
    center = center,
    sample_weight = sample_weight,
    tol = tyler_tol,
    max_iter = tyler_max_iter,
    eps = tyler_eps,
    lambda = if (cov_estimator == "regularized_tyler") lambda else NULL
  )
}

# Treat dropped coordinates as zero when comparing widths. Each then
# contributes one missing diagonal entry without allocating a padded matrix.
.default_whitening_score <- function(Z, dimension = ncol(Z)) {
  S <- stats::cov(Z)
  diag(S) <- diag(S) - 1
  err <- norm(S, "F")
  missing_dims <- dimension - ncol(Z)
  if (missing_dims > 0) err <- sqrt(err^2 + missing_dims)
  -err / sqrt(dimension)
}

# Default supervised score: nearest-centroid accuracy
.default_supervised_score <- function(Z_train, y_train, Z_valid, y_valid, check_ties = FALSE) {
  y_train <- droplevels(as.factor(y_train))
  cls <- levels(y_train)
  centers <- do.call(
    rbind,
    lapply(cls, function(cl) {
      colMeans(Z_train[y_train == cl, , drop = FALSE])
    })
  )
  # Shift both matrices before taking inner products to avoid cancellation
  # when coordinates share a large offset. Row norms cancel across classes.
  origin <- centers[1L, ]
  centers <- .center_cols(centers, origin)
  Z_valid <- .center_cols(Z_valid, origin)
  squared_norms <- rowSums(centers^2)
  scores <- sweep(tcrossprod(Z_valid, centers), 2L, squared_norms / 2, "-")
  winner <- max.col(scores, ties.method = "first")
  if (check_ties && length(cls) > 1L) {
    # A tiny difference in a rotated representation can flip a nearest-class
    # decision. Ask the caller for method-specific fits at the decision boundary.
    rows <- seq_len(nrow(scores))
    best <- scores[cbind(rows, winner)]
    scores[cbind(rows, winner)] <- -Inf
    second <- scores[cbind(rows, max.col(scores, ties.method = "first"))]
    scale <- pmax(1, rowSums(Z_valid^2), max(squared_norms))
    if (any(best - second <= sqrt(.Machine$double.eps) * scale)) return(NA_real_)
  }
  pred <- cls[winner]
  mean(pred == as.character(y_valid))
}

# Build fold indices for cross-validation
.make_cv_folds <- function(n, k = 5L, y = NULL, seed = NULL, fold_id = NULL) {
  if (!is.null(y)) {
    if (!is.atomic(y) || !is.null(dim(y)) || length(y) != n || anyNA(y) ||
        (is.numeric(y) && any(!is.finite(y)))) {
      stop("y must be a vector of non-missing class labels of length nrow(X).")
    }
    y <- droplevels(as.factor(y))
    if (nlevels(y) < 2L) stop("Supervised tuning requires at least two classes.")
  }
  if (!is.null(fold_id)) {
    if (!(is.numeric(fold_id) || is.character(fold_id) || is.factor(fold_id)) ||
        !is.null(dim(fold_id)) || length(fold_id) != n || anyNA(fold_id) ||
        (is.numeric(fold_id) && any(!is.finite(fold_id))) ||
        any(!nzchar(trimws(as.character(fold_id))))) {
      stop("fold_id must contain one non-missing fold label per row of X.")
    }
    ids <- match(fold_id, unique(fold_id))
    if (max(ids) < 2L) stop("fold_id must define at least two folds.")
    if (!is.null(y) && any(vapply(split(ids, y), function(g) length(unique(g)) < 2L,
                                  logical(1)))) {
      stop("fold_id must leave every class represented in each training set.")
    }
    return(split(seq_len(n), ids))
  }

  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 2 || k != floor(k)) {
    stop("cv_folds must be an integer >= 2.")
  }
  if (k > n) stop("cv_folds cannot exceed nrow(X).")
  k <- as.integer(k)
  if (!is.null(y) && any(table(y) < k)) {
    stop("Each class must have at least cv_folds samples for stratified tuning. Reduce cv_folds or set fold_id.")
  }
  if (!is.null(seed)) {
    withr::local_preserve_seed()
    set.seed(seed)
  }

  if (is.null(y)) {
    idx <- sample.int(n)
    return(split(idx, rep(seq_len(k), length.out = n)))
  }

  # Cycle continuously across classes so extra rows do not all go to fold 1.
  shuffled <- lapply(split(seq_len(n), y), function(idx) idx[sample.int(length(idx))])
  idx <- unlist(shuffled, use.names = FALSE)
  lapply(split(idx, rep(seq_len(k), length.out = n)), sort)
}

# Pick minimum k such that cumulative explained variance reaches threshold
.n_comp_from_threshold <- function(values, var_threshold) {
  if (length(values) == 0L) stop("values must not be empty.")
  denom <- sum(values)
  if (denom <= 0) {
    return(length(values))
  }
  csum <- cumsum(values) / denom
  k <- which(csum >= var_threshold)[1L]
  if (is.na(k)) length(values) else as.integer(k)
}

# Explained variance ratio for first k components
.explained_ratio <- function(values, k, total = NULL) {
  if (is.null(k)) return(NA_real_)
  if (is.null(total) && k >= length(values)) return(1)
  denom <- if (is.null(total)) sum(values) else total
  if (denom <= 0) return(NA_real_)
  k_use <- min(k, length(values))
  sum(values[seq_len(k_use)]) / denom
}

.align_sign_reference <- function(ref, d, channels) {
  if (!is.matrix(ref) || !is.numeric(ref) || any(!is.finite(ref)) ||
      nrow(ref) != d || !ncol(ref)) {
    stop("sign_reference (sign_ref) must be a finite numeric matrix with nrow equal to the channel count and ncol >= 1.")
  }
  labels <- .validate_channel_names(rownames(ref), "sign_reference")
  idx <- .channel_order(labels, channels, "sign_reference")
  if (is.null(idx)) ref else ref[idx, , drop = FALSE]
}

# Fix signs by the first largest coefficient unless a reference resolves them.
.fix_component_sign <- function(U, sign_ref = NULL, channels = rownames(U)) {
  if (!is.matrix(U)) stop("U must be a matrix.")
  k <- ncol(U)
  if (k == 0L) return(U)

  anchors <- max.col(t(abs(U)), ties.method = "first")
  flip <- U[cbind(anchors, seq_len(k))] < 0
  if (!is.null(sign_ref)) {
    sign_ref <- .align_sign_reference(sign_ref, nrow(U), channels)
    j <- seq_len(min(k, ncol(sign_ref)))
    dots <- colSums(U[, j, drop = FALSE] * sign_ref[, j, drop = FALSE])
    resolved <- is.finite(dots) & abs(dots) > .Machine$double.eps
    flip[j[resolved]] <- dots[resolved] < 0
  }
  if (any(flip)) U[, flip] <- -U[, flip, drop = FALSE]
  U
}

# Apply covariance shrinkage toward a target.
#   "identity": (1 - lambda) * S + lambda * (tr(S)/d) * I   (default)
#   "diagonal": (1 - lambda) * S + lambda * diag(diag(S))   (preserves variances,
#               shrinks correlations toward zero)
# The identity target preserves the eigenvectors of S (only the eigenvalues are
# shifted affinely), which the analytic shrinkage path in tuning relies on.
.shrink_cov <- function(S, lambda, target = c("identity", "diagonal")) {
  target <- match.arg(target)
  if (lambda <= 0) return(S)
  d <- ncol(S)
  if (target == "identity") {
    target_val <- mean(diag(S))
    S_t <- (1 - lambda) * S + lambda * diag(target_val, d)
  } else {
    S_t <- (1 - lambda) * S
    diag(S_t) <- diag(S)
  }
  .symmetrize(S_t)
}

# Shrunk eigenvalues for the identity target, derived analytically from the
# unshrunk eigenvalues. Adding lambda * c * I (c = mean eigenvalue = tr(S)/d)
# leaves the eigenvectors unchanged and maps each eigenvalue d_i to
# (1 - lambda) * d_i + lambda * c. Used by the fast tuning path.
.shrink_eigvals_identity <- function(d_vals, lambda) {
  if (lambda <= 0) return(d_vals)
  cc <- mean(d_vals)
  (1 - lambda) * d_vals + lambda * cc
}

# Subtract a per-column vector from every row without sweep() overhead.
# Integer repetition counts lay mu out in column-major order to match X.
.center_cols <- function(X, mu) {
  X - rep.int(mu, rep.int(nrow(X), length(mu)))
}

# Reuse the same coordinate order for every trial and for the inverse map.
.upper_tri_index <- function(p, convention = "R") {
  upper <- upper.tri(matrix(0, p, p), diag = TRUE)
  if (convention == "pyriemann") {
    return(t(matrix(seq_along(upper), p, p))[t(upper)])
  }
  which(upper)
}

# Vectorize a symmetric tangent matrix L into a vector of length p(p+1)/2.
# Off-diagonal entries are scaled by sqrt(2) so that the Euclidean norm of the
# vector equals the Frobenius norm of L (isometry of the tangent inner product).
.spd_tangent_vec <- function(L, idx = .upper_tri_index(ncol(L))) {
  w <- L
  off <- sqrt(2)
  w[upper.tri(w)] <- w[upper.tri(w)] * off
  w[idx]
}

# Inverse of .spd_tangent_vec: rebuild the symmetric matrix from its vector.
.spd_tangent_unvec <- function(v, p, idx = .upper_tri_index(p)) {
  L <- matrix(0, p, p)
  L[idx] <- v
  off <- sqrt(2)
  ut <- upper.tri(L)
  L[ut] <- L[ut] / off
  L <- L + t(L)
  diag(L) <- diag(L) / 2
  L
}

# Relative tolerance for the scale-invariant positive-definiteness test: a
# symmetric matrix is treated as PD when its smallest eigenvalue exceeds
# .PD_REL_TOL times its largest (i.e. condition number below ~1 / .PD_REL_TOL).
.PD_REL_TOL <- 1e-14

# A tiny skew in low-variance channels can be large on the correlation
# scale. Validate on the scale used by both chol() and eigen().
.correlation_target <- function(S) {
  R <- stats::cov2cor(S)
  .check_symmetric_pd(R, require_pd = FALSE, return_eigen = FALSE)
  R
}

# Sufficient test for PSD when only a yes/no decision is needed. The caller
# supplies finite, symmetric matrices of one size. For p channels, p * max|C|
# bounds the spectral norm. A Cholesky factorization after subtracting a
# margin on that scale screens out matrices close to the rank boundary.
# The margin is only for the test. Never factor a shifted matrix for fitting.
# Return the number of leading matrices certified. If a later trial needs
# eigenvalues, earlier trials need not be rechecked.
.pd_prefix <- function(covs) {
  p <- ncol(covs[[1L]])
  diagonal <- seq.int(from = 1, by = p + 1, length.out = p)
  margin <- p * sqrt(.Machine$double.eps)
  small <- sqrt(.Machine$double.xmin)
  large <- sqrt(.Machine$double.xmax)
  tryCatch({
    for (i in seq_along(covs)) {
      C <- covs[[i]]
      if (is.object(C) || !is.double(C)) return(i - 1L)
      scale <- max(abs(C))
      if (!is.finite(scale) || scale < small || scale > large) return(i - 1L)
      C[diagonal] <- C[diagonal] - margin * scale
      chol.default(C)
    }
    length(covs)
  }, error = function(e) i - 1L)
}

# Basic check: Sigma must be symmetric; optionally positive-definite
.check_symmetric_pd <- function(Sigma, tol = 1e-8, require_pd = TRUE, return_eigen = TRUE) {
  if (!is.matrix(Sigma)) stop("Sigma must be a matrix.")
  if (nrow(Sigma) != ncol(Sigma)) stop("Sigma must be a square matrix.")
  if (!is.numeric(Sigma)) stop("Sigma must be numeric.")
  if (any(!is.finite(Sigma))) stop("Sigma must contain only finite values.")
  if (ncol(Sigma) == 0L) stop("Sigma must be nonempty.")
  if (max(abs(Sigma - t(Sigma))) > tol * max(abs(Sigma))) {
    stop("Sigma must be symmetric.")
  }

  if (!return_eigen) {
    if (require_pd) {
      chol_ok <- tryCatch(
        {
          chol(Sigma)
          TRUE
        },
        error = function(e) FALSE
      )
      if (!chol_ok) {
        eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
        min_eig <- min(eig)
        stop(sprintf("Sigma must be positive-definite. Min eigenvalue = %g. Try using lambda > 0 in whiten_model().", min_eig))
      }
    }
    return(invisible(NULL))
  }

  eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  if (require_pd) {
    # Scale-invariant positive-definiteness test: compare the smallest
    # eigenvalue to the largest (a numerical-rank tolerance) rather than to an
    # absolute floor, so a well-conditioned matrix at any magnitude is accepted.
    max_eig <- max(eig)
    if (!is.finite(max_eig) || max_eig <= 0 || min(eig) <= max_eig * .PD_REL_TOL) {
      stop(sprintf("Sigma must be positive-definite (min/max eigenvalue = %g / %g). Try using lambda > 0 in whiten_model().", min(eig), max_eig))
    }
  }
  invisible(eig)
}

# Moore-Penrose pseudo-inverse using SVD
.pinv <- function(A, tol = NULL) {
  if (!is.matrix(A)) stop("A must be a matrix.")
  if (!is.numeric(A)) stop("A must be numeric.")

  s <- svd(A)
  if (is.null(tol)) {
    tol <- sqrt(.Machine$double.eps) * max(dim(A)) * max(s$d)
  }
  nz <- s$d > tol

  if (!any(nz)) {
    return(matrix(0, nrow = ncol(A), ncol = nrow(A)))
  }

  s$v[, nz, drop = FALSE] %*%
    diag(1 / s$d[nz], nrow = sum(nz), ncol = sum(nz)) %*%
    t(s$u[, nz, drop = FALSE])
}

# Ledoit-Wolf style shrinkage intensity toward scaled identity
.lambda_lw <- function(Xc) {
  if (!is.matrix(Xc)) stop("Xc must be a matrix.")
  n <- nrow(Xc)
  p <- ncol(Xc)
  if (n <= 1L || p <= 1L) return(0)

  S <- crossprod(Xc) / n
  # Both terms in the ratio scale with amplitude to the fourth power.
  # Normalize before squaring to keep the tolerance independent of units.
  scale2 <- max(diag(S))
  if (scale2 <= 0) return(1)
  S <- S / scale2
  mu <- sum(diag(S)) / p
  target <- diag(mu, p)
  gamma_hat <- sum((S - target) ^ 2)
  if (gamma_hat <= .Machine$double.eps) return(1)

  # sum_i x_i' S x_i = n * sum(S^2) in normalized units.
  x2_sum <- rowSums(Xc ^ 2) / scale2
  beta_hat <- (sum(x2_sum ^ 2) - n * sum(S ^ 2)) / (n ^ 2)
  lambda <- beta_hat / gamma_hat
  min(max(lambda, 0), 1)
}

# Schaefer-Strimmer (2005) analytic shrinkage intensity toward the diagonal
# target (shrink correlations toward zero, preserve variances). Computed on the
# correlation scale, so it is scale-invariant -- the right companion to
# shrink_target = "diagonal". Xc is centered (not standardized) data.
.lambda_ss <- function(Xc) {
  n <- nrow(Xc)
  p <- ncol(Xc)
  if (n <= 2L || p <= 1L) return(0)
  sds <- sqrt(colSums(Xc ^ 2) / (n - 1L))
  if (any(sds <= 0)) return(1)
  W <- sweep(Xc, 2L, sds, "/")              # standardized variables
  R <- crossprod(W) / (n - 1L)              # sample correlation matrix
  wbar <- R * ((n - 1L) / n)
  sum_m2 <- crossprod(W ^ 2)                # sum_k (w_ik w_jk)^2
  var_r <- (n / (n - 1L) ^ 3) * (sum_m2 - n * wbar ^ 2)
  off <- row(R) != col(R)
  num <- sum(var_r[off])
  den <- sum((R ^ 2)[off])
  if (!is.finite(den) || den <= .Machine$double.eps) return(1)
  min(max(num / den, 0), 1)
}

# OAS shrinkage intensity toward scaled identity
.lambda_oas <- function(Xc) {
  if (!is.matrix(Xc)) stop("Xc must be a matrix.")
  n <- nrow(Xc)
  if (n <= 1L || ncol(Xc) <= 1L) return(0)
  .lambda_oas_cov(crossprod(Xc) / n, n)
}

# OAS depends only on the sample size and the covariance up to a scalar.
# The same formula applies to covariance denominators n and n - 1.
.lambda_oas_cov <- function(S, n) {
  p <- ncol(S)
  if (n <= 1L || p <= 1L) return(0)
  scale2 <- max(diag(S))
  if (scale2 <= 0) return(1)
  S <- S / scale2
  mu <- sum(diag(S)) / p
  alpha <- mean(S ^ 2)

  num <- alpha + mu ^ 2
  den <- (n + 1) * (alpha - (mu ^ 2 / p))
  if (!is.finite(den) || den <= .Machine$double.eps) return(1)

  lambda <- num / den
  min(max(lambda, 0), 1)
}

# Ensure matrix is numerically symmetric
.symmetrize <- function(A) {
  (A + t(A)) / 2
}

# Resolve (model, data) arguments, accepting the deprecated (data, model) order.
# The model is identified by its S3 class; a deprecation warning is emitted when
# the old order is detected.
.order_model_first <- function(a, b, model_class, fn) {
  if (inherits(a, model_class)) {
    return(list(model = a, data = b))
  }
  if (inherits(b, model_class)) {
    warning(sprintf("%s(data, model) is deprecated; use %s(model, data).", fn, fn),
            call. = FALSE)
    return(list(model = b, data = a))
  }
  stop(sprintf("%s() requires a '%s' object.", fn, model_class))
}

# Covariance spectra change with the square of the signal units. Compare
# eigenvalues within a spectrum, never to a fixed variance in physical units.
.check_spd_eps <- function(eps) {
  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) ||
      eps <= 0 || eps >= 1) {
    stop("eps must be a finite scalar strictly between 0 and 1.")
  }
}

.spd_eigen <- function(S, eps = 1e-12, only.values = FALSE) {
  .check_spd_eps(eps)
  ed <- eigen(.symmetrize(S), symmetric = TRUE, only.values = only.values)
  if (min(ed$values) <= eps * max(ed$values)) {
    stop("Matrix must be positive-definite at the requested relative tolerance. Check rank or apply shrinkage.")
  }
  ed
}

# Reuse the same eigenvectors for both square roots and carry channel labels.
.spectral_matrix <- function(ed, f, labels) {
  M <- ed$vectors %*% (t(ed$vectors) * f(ed$values))
  dimnames(M) <- labels
  .symmetrize(M)
}

.sqrtm_spd <- function(S, eps = 1e-12) {
  .spectral_matrix(.spd_eigen(S, eps), sqrt, dimnames(S))
}

.invsqrtm_spd <- function(S, eps = 1e-12) {
  .spectral_matrix(.spd_eigen(S, eps), function(x) 1 / sqrt(x), dimnames(S))
}

.logm_spd <- function(S, eps = 1e-12) {
  .spectral_matrix(.spd_eigen(S, eps), log, dimnames(S))
}

.expm_sym <- function(S) {
  .spectral_matrix(eigen(.symmetrize(S), symmetric = TRUE), exp, dimnames(S))
}

.check_mean_controls <- function(tol, max_iter, eps) {
  .check_spd_eps(eps)
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("tol must be a positive finite scalar.")
  }
  if (!is.numeric(max_iter) || length(max_iter) != 1L || !is.finite(max_iter) ||
      max_iter < 1 || max_iter != floor(max_iter) || max_iter > .Machine$integer.max) {
    stop("max_iter must be a positive integer.")
  }
}

# Affine-invariant Riemannian mean. A full step can oscillate for dispersed
# covariances. Retry from the same point with a shorter step in that case.
.riemann_mean_spd <- function(C_list, tol = 1e-6, max_iter = 50, eps = 1e-12) {
  .check_mean_controls(tol, max_iter, eps)
  n <- length(C_list)
  if (!n) stop("C_list must not be empty.")
  evaluate <- function(G) {
    ed <- .spd_eigen(G, eps)
    R <- .spectral_matrix(ed, function(x) 1 / sqrt(x), dimnames(G))
    delta <- matrix(0, nrow(G), ncol(G))
    for (C in C_list) delta <- delta + .logm_spd(R %*% C %*% R, eps)
    delta <- delta / n
    list(half = .spectral_matrix(ed, sqrt, dimnames(G)),
         delta = delta, residual = norm(delta, type = "F"))
  }
  G <- .symmetrize(Reduce("+", C_list) / n)
  state <- evaluate(G)
  step <- 1
  for (iter in seq_len(max_iter)) {
    if (state$residual <= tol) return(G)
    repeat {
      candidate <- .symmetrize(state$half %*% .expm_sym(step * state$delta) %*% state$half)
      updated <- evaluate(candidate)
      if (updated$residual <= tol ||
          updated$residual <= (1 - 0.1 * step) * state$residual) break
      step <- step / 2
      if (step < 2^-20) {
        warning(sprintf("Riemannian mean did not converge at iteration %d (residual %g).",
                        iter, state$residual), call. = FALSE)
        return(G)
      }
    }
    G <- candidate
    state <- updated
  }
  if (state$residual > tol) {
    warning(sprintf("Riemannian mean did not converge after %d iterations (residual %g, tol %g).",
                    max_iter, state$residual, tol), call. = FALSE)
  }
  G
}

# Both diagnostics use the same relative cutoff for the sample covariance.
# Centering limits its rank to n - 1 even if rounding lifts a zero eigenvalue.
.diagnostic_spectrum <- function(S, n) {
  values <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  cutoff <- max(0, values[1L]) * .PD_REL_TOL
  rank <- min(n - 1L, sum(values > cutoff))
  list(values = values, rank = rank)
}

#' Check Condition Number of Data Matrix
#'
#' Computes the condition number of the sample covariance matrix of
#' \code{X}, defined as the ratio of the largest to smallest
#' eigenvalue. High values indicate ill-conditioning.
#'
#' @param X Numeric matrix with at least 2 rows and 2 columns.
#'
#' @return The condition number (a single positive numeric value, or
#'   \code{Inf} for a numerically rank-deficient covariance).
#'
#' @details As in \code{\link{check_whitening}}, the numerical rank counts
#'   eigenvalues greater than \code{1e-14} times the largest eigenvalue and
#'   cannot exceed the number of rows minus one.
#'
#' @seealso \code{\link{whiten_model}}, \code{\link{check_whitening}}
#'
#' @examples
#' X <- matrix(rnorm(100 * 8), 100, 8)
#' check_condition(X)
#'
#' @export
check_condition <- function(X) {
  if (!is.matrix(X)) stop("X must be a matrix.")
  if (!is.numeric(X)) stop("X must be a numeric matrix.")
  if (any(!is.finite(X))) stop("X must contain only finite values.")
  if (nrow(X) < 2L) stop("X must have at least 2 rows.")
  if (ncol(X) < 2L) stop("X must have at least 2 columns.")
  spectrum <- .diagnostic_spectrum(stats::cov(X), nrow(X))
  if (spectrum$rank < ncol(X)) return(Inf)
  spectrum$values[1L] / spectrum$values[ncol(X)]
}
