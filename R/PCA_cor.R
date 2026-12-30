############################################################
# FILENAME: PCA_cor.R
# DESCRIPTION: PCA on correlation matrix
# UPDATES: Added n_comp support and stability checks
############################################################

#' PCA-based whitening on the correlation matrix
#'
#' Perform whitening using PCA on the correlation matrix implied
#' by \code{Sigma}. This is useful when variables (EEG channels or
#' features) have very different scales and one wants to whiten in
#' a scale-invariant way.
#'
#' @param Sigma Symmetric positive-semidefinite covariance with positive
#'   diagonal entries. Retained components must have positive variance.
#' @param n_comp Integer; number of components to keep. If NULL, keeps all.
#' @param sign_ref Optional reference vectors used to stabilize component
#'   signs across runs. Supply a finite numeric matrix with one row per
#'   channel and at least one column. Rows match by name when both sides
#'   have channel labels. See \code{\link{whiten_model}}.
#' @param returnW Logical; if TRUE, return the whitening matrix \code{W}.
#' @param PhiPsi Logical; if TRUE, return factor loadings \code{Phi}
#'   and standardized loadings \code{Psi}.
#' @param return_decomp Logical; if TRUE, return decomposition terms used for
#'   fast inverse transformation.
#' @param eig_method Eigen solver backend; one of \code{"auto"},
#'   \code{"base"}, or \code{"rspectra"}.
#' @param fast Logical; if \code{TRUE}, use faster iterative eigensolver
#'   settings when available.
#'
#' @param precomp Optional precomputed eigendecomposition of the correlation
#'   matrix for internal reuse.
#'
#' @return A list with some of the elements:
#'   \item{W}{Whitening matrix based on the correlation structure.}
#'   \item{Phi}{Factor loadings in the original space.}
#'   \item{Psi}{Standardized loadings.}
#'
#' @seealso \code{\link{PCA}}, \code{\link{ZCA_cor}}, \code{\link{whiten_fit}}
#'
#' @examples
#' S <- cov(matrix(rnorm(200 * 6), 200, 6))
#' res <- PCA_cor(S, n_comp = 3)
#' dim(res$W)
#'
#' @export
PCA_cor <- function(Sigma,
                    n_comp = NULL,
                    sign_ref = NULL,
                    returnW = TRUE,
                    PhiPsi = TRUE,
                    return_decomp = FALSE,
                    eig_method = c("auto", "base", "rspectra"),
                    fast = FALSE,
                    precomp = NULL) {
  checked <- isTRUE(attr(Sigma, ".checked_spd"))
  if (!checked) .check_symmetric_pd(Sigma, require_pd = FALSE, return_eigen = FALSE)
  eig_method <- match.arg(eig_method)
  if (!is.logical(fast) || length(fast) != 1L || is.na(fast)) {
    stop("fast must be TRUE or FALSE.")
  }
  
  v <- diag(Sigma)
  if (any(v <= 0)) {
    stop("Diagonal elements of Sigma must be positive.")
  }
  
  R <- if (checked) stats::cov2cor(Sigma) else .correlation_target(Sigma)

  # --- Dimensionality Reduction and Stability Check ---
  d <- ncol(R)
  if (!is.null(n_comp)) {
    if (!is.numeric(n_comp) || length(n_comp) != 1L || !is.finite(n_comp) ||
        n_comp < 1 || n_comp > d || n_comp != floor(n_comp)) stop("n_comp out of range.")
    k <- n_comp
  } else {
    k <- d
  }
  # Truncation can conceal a negative eigenvalue. Check the omitted directions
  # as well, reusing the full decomposition when no partial solve is needed.
  if (!checked && .pd_prefix(list(R)) == 0L) {
    full <- .eigen_spd(R, method = eig_method)
    if (min(full$values) < -max(full$values) * .PD_REL_TOL) {
      stop("PCA_cor: Sigma must be positive semidefinite.")
    }
    precomp <- full
  }
  dec <- .eigen_spd(R, k = k, method = eig_method, fast = fast, precomp = precomp)
  G <- dec$vectors
  theta <- dec$values
  
  # Crucial stability check for PCA whitening
  # If eigenvalues of R are <= 0, 1/sqrt(theta) will fail or produce NaNs
  if (any(theta <= max(theta) * .PD_REL_TOL)) {
    stop("PCA_cor: Non-positive eigenvalues detected in correlation matrix. Try reducing n_comp or increasing regularization lambda in whiten_model().")
  }
  
  # Fix sign ambiguity with deterministic / reference-driven alignment
  G <- .fix_component_sign(G, sign_ref, colnames(Sigma))
  
  result <- list()
  
  if (returnW) {
    # W for PCA-cor with reduction
    # W = Theta^-1/2 * G^T * V^-1/2
    # Dimensions: (k x k) * (k x d) * (d x d) = (k x d)
    W <- t(G) * (1 / sqrt(theta))
    W <- t(t(W) * (1 / sqrt(v)))
    
    result$W <- .set_matrix_attr(
      W,
      row_names = paste0("PC", seq_len(k)),
      col_names = colnames(Sigma),
      method    = "PCA-cor"
    )
  }
  
  if (PhiPsi || return_decomp) {
    # Psi (Standardized Loadings): G * Theta^1/2
    Psi <- t(t(G) * sqrt(theta))
    # Phi (Loadings): V^1/2 * Psi
    Phi <- Psi * sqrt(v)
  }
  if (PhiPsi) {
    row_names <- colnames(Sigma)
    col_names <- paste0("PC", seq_len(k))
    
    result$Phi <- .set_matrix_attr(Phi, row_names, col_names, "PCA-cor")
    result$Psi <- .set_matrix_attr(Psi, row_names, col_names, "PCA-cor")
  }

  if (return_decomp) {
    rownames(G) <- colnames(Sigma)
    result$decomp <- list(
      U = G,
      D = theta,
      scale_diag = v,
      inv_tW = t(Phi)
    )
  }
  
  result
}
