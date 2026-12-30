############################################################
# ZCA whitening on the correlation matrix
############################################################

#' ZCA whitening on the correlation matrix
#'
#' Perform ZCA whitening using the correlation matrix implied
#' by \code{Sigma}. This is a scale-invariant whitening transform
#' that equalizes variance and removes linear correlations.
#'
#' @param Sigma Symmetric positive-definite covariance matrix.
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
#' @seealso \code{\link{ZCA}}, \code{\link{PCA_cor}}, \code{\link{whiten_fit}}
#'
#' @examples
#' S <- cov(matrix(rnorm(200 * 6), 200, 6))
#' res <- ZCA_cor(S)
#' dim(res$W)
#'
#' @export
ZCA_cor <- function(Sigma,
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
  dec <- .eigen_spd(R, k = ncol(R), method = eig_method, fast = fast, precomp = precomp)
  theta <- dec$values
  Gt <- t(dec$vectors)
  
  if (any(theta <= 0)) {
    stop("Correlation matrix R must be positive-definite for ZCA-cor.")
  }
  
  result <- list()
  
  if (returnW) {
    # W: components x original features
    W <- crossprod(Gt * (1 / sqrt(theta)), Gt)
    W <- t(t(W) * (1 / sqrt(v)))
    result$W <- .set_matrix_attr(
      W,
      row_names = paste0("L", seq_len(ncol(Sigma))),
      col_names = colnames(Sigma),
      method    = "ZCA-cor"
    )
  }
  
  if (PhiPsi || return_decomp) Psi <- crossprod(Gt * sqrt(theta), Gt)
  if (PhiPsi) {
    Phi <- Psi * sqrt(v)
    
    row_names <- colnames(Sigma)
    col_names <- paste0("L", seq_len(ncol(Sigma)))
    
    result$Phi <- .set_matrix_attr(Phi, row_names, col_names, "ZCA-cor")
    result$Psi <- .set_matrix_attr(Psi, row_names, col_names, "ZCA-cor")
  }

  if (return_decomp) {
    inv_tW <- t(t(Psi) * sqrt(v))
    result$decomp <- list(
      U = dec$vectors,
      D = theta,
      scale_diag = v,
      inv_tW = inv_tW
    )
  }
  
  result
}
