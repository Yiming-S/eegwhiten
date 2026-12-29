# Average log density in the original feature space, in nats per observation.
# The log determinant includes the change of volume under whitening.
.gaussian_loglik <- function(p, log_det, mean_mahalanobis_sq) {
  score <- -0.5 * (p * log(2 * pi) + log_det + mean_mahalanobis_sq)
  if (!is.finite(score)) stop("Non-finite Gaussian log likelihood.")
  score
}

# Evaluate the fitted covariance directly. This path is independent of the
# rotation or standardization used to construct the whitening matrix.
.gaussian_loglik_fit <- function(fit, X_valid) {
  p <- ncol(X_valid)
  if (fit$dim_in != p || fit$dim_out != p) {
    stop("Gaussian log likelihood requires a full-dimensional model.")
  }
  X_valid <- .align_channels(X_valid, .model_channel_names(fit), "X_valid")
  centered <- .center_cols(X_valid, fit$center)
  R <- chol(fit$cov)
  residuals <- backsolve(R, t(centered), transpose = TRUE)
  .gaussian_loglik(p, 2 * sum(log(diag(R))), mean(colSums(residuals^2)))
}
