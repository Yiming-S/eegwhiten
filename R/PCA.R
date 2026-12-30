
############################################################
# FILENAME: PCA.R
# DESCRIPTION: PCA-based whitening
# UPDATES: Added n_comp support
############################################################

#' PCA-based whitening on the covariance matrix
#'
#' Perform whitening based on the eigen-decomposition.
#' Supports dimensionality reduction via \code{n_comp}.
#'
#' @param Sigma Symmetric positive-definite covariance matrix.
#' @param n_comp Integer; number of components to keep.
#' @param sign_ref Optional reference vectors used to stabilize component
#'   signs across runs. Supply a finite numeric matrix with one row per
#'   channel and at least one column. Rows match by name when both sides
#'   have channel labels. See \code{\link{whiten_model}}.
#' @param returnW Logical; if TRUE, return the whitening matrix \code{W}.
#' @param PhiPsi Logical; if TRUE, return factor loadings.
#' @param return_decomp Logical; if TRUE, return decomposition terms used for
#'   fast inverse transformation.
#' @param eig_method Eigen solver backend; one of \code{"auto"},
#'   \code{"base"}, or \code{"rspectra"}.
#' @param fast Logical; if \code{TRUE}, allow faster approximate settings
#'   for iterative eigensolvers.
#' @param precomp Optional precomputed eigendecomposition of \code{Sigma}
#'   (a list with \code{values} and \code{vectors}) used internally to avoid
#'   recomputing the decomposition. Reused only when it holds at least
#'   \code{n_comp} components.
#'
#' @return A list containing only the requested elements. Let \eqn{d} be the
#'   number of channels and \eqn{k} the number of retained components
#'   (\eqn{k = d} when \code{n_comp = NULL}). By default the list contains
#'   \code{W}, \code{Phi} and \code{Psi}. If all three output flags are
#'   \code{FALSE}, the list is empty.
#'   \item{W}{A \eqn{k \times d} whitening matrix when \code{returnW = TRUE}.
#'     Multiply centered data on the right by \code{t(W)} to obtain scores.}
#'   \item{Phi}{A \eqn{d \times k} loading matrix when \code{PhiPsi = TRUE}.
#'     Each column is a retained eigenvector multiplied by the square root
#'     of its eigenvalue.}
#'   \item{Psi}{A \eqn{d \times k} matrix of standardized loadings when
#'     \code{PhiPsi = TRUE}. Each row of \code{Phi} is divided by the
#'     corresponding channel standard deviation from \code{Sigma}.}
#'   \item{decomp}{When \code{return_decomp = TRUE}, a list containing the
#'     \eqn{d \times k} eigenvector matrix \code{U}, the length-\eqn{k}
#'     vector of eigenvalues \code{D}, and the \eqn{k \times d} matrix
#'     \code{inv_tW}. Multiplying the scores on the right by \code{inv_tW}
#'     reconstructs the centered data projected onto the retained components.}
#'
#'   Each of \code{W}, \code{Phi} and \code{Psi} has a \code{method} attribute
#'   of \code{"PCA"}. Component labels start at \code{"PC1"}. Channel labels
#'   come from \code{colnames(Sigma)} when available.
#'
#' @seealso \code{\link{whiten_fit}}, \code{\link{PCA_cor}}, \code{\link{ZCA}}
#'
#' @examples
#' S <- cov(matrix(rnorm(200 * 6), 200, 6))
#' res <- PCA(S, n_comp = 3)
#' dim(res$W)
#'
#' @export
PCA <- function(Sigma,
                n_comp = NULL,
                sign_ref = NULL,
                returnW = TRUE,
                PhiPsi = TRUE,
                return_decomp = FALSE,
                eig_method = c("auto", "base", "rspectra"),
                fast = FALSE,
                precomp = NULL) {
  if (!isTRUE(attr(Sigma, ".checked_spd"))) {
    .check_symmetric_pd(Sigma, require_pd = TRUE)
  }
  eig_method <- match.arg(eig_method)
  if (!is.logical(fast) || length(fast) != 1L || is.na(fast)) {
    stop("fast must be TRUE or FALSE.")
  }
  
  v <- diag(Sigma)
  if (PhiPsi && any(v <= 0)) {
    stop("Diagonal elements of Sigma must be positive.")
  }
  
  # --- Dimensionality Reduction Logic ---
  d <- ncol(Sigma)
  if (!is.null(n_comp)) {
    if (n_comp < 1 || n_comp > d) stop("n_comp out of range.")
    k <- n_comp
  } else {
    k <- d
  }
  dec <- .eigen_spd(Sigma, k = k, method = eig_method, fast = fast, precomp = precomp)
  U <- dec$vectors
  lambda <- dec$values
  
  # Check positive eigenvalues after truncation (usually handled by check_pd but safe to check)
  if (any(lambda <= 0)) stop("Non-positive eigenvalues detected in PCA.")
  
  # Fix sign ambiguity with deterministic / reference-driven alignment
  U <- .fix_component_sign(U, sign_ref, colnames(Sigma))
  
  result <- list()
  
  if (returnW) {
    # W: [k x d]. 
    # Transforms X (n x d) -> Z (n x k) via Z = X %*% t(W)
    # W = D^-1/2 * U^T
    W <- t(U) * (1 / sqrt(lambda))
    
    result$W <- .set_matrix_attr(
      W,
      row_names = paste0("PC", seq_len(k)),
      col_names = colnames(Sigma),
      method    = "PCA"
    )
  }
  
  if (PhiPsi) {
    # Phi: Loadings in original space [d x k]
    Phi <- t(t(U) * sqrt(lambda))
    
    # Psi: Standardized loadings [d x k]
    # Psi_ij = Phi_ij / sigma_i
    Psi <- Phi * (1 / sqrt(v))
    
    row_names <- colnames(Sigma)
    col_names <- paste0("PC", seq_len(k))
    
    result$Phi <- .set_matrix_attr(Phi, row_names, col_names, "PCA")
    result$Psi <- .set_matrix_attr(Psi, row_names, col_names, "PCA")
  }

  if (return_decomp) {
    inv_tW <- t(U) * sqrt(lambda)
    rownames(U) <- colnames(Sigma)
    result$decomp <- list(
      U = U,
      D = lambda,
      inv_tW = inv_tW
    )
  }
  
  result
}
