############################################################
# ZCA whitening
############################################################

#' ZCA whitening on the covariance matrix
#'
#' Perform ZCA (Zero-phase Component Analysis) whitening on a
#' symmetric positive-definite covariance matrix. This transform
#' keeps the whitened data as close as possible (in L2 sense) to
#' the original data while decorrelating components.
#'
#' @param Sigma Symmetric positive-definite covariance matrix.
#' @param returnW Logical; if TRUE, return the whitening matrix \code{W}.
#' @param PhiPsi Logical; if TRUE, return factor loadings \code{Phi}
#'   and standardized loadings \code{Psi}.
#' @param return_decomp Logical; if TRUE, return decomposition terms used for
#'   fast inverse transformation.
#' @param eig_method Eigen solver backend; one of \code{"auto"},
#'   \code{"base"}, or \code{"rspectra"}.
#' @param fast Logical; if \code{TRUE}, allow faster approximate settings
#'   for iterative eigensolvers.
#' @param precomp Optional precomputed eigendecomposition of \code{Sigma}
#'   (a list with \code{values} and \code{vectors}) used internally to avoid
#'   recomputing the decomposition.
#'
#' @return A list of the requested outputs. Each matrix has one row and
#'   one column per input channel.
#'   \item{W}{When \code{returnW = TRUE}, the symmetric inverse square root
#'     of \code{Sigma}. Its rows are the whitening filters.}
#'   \item{Phi}{When \code{PhiPsi = TRUE}, the symmetric square root of
#'     \code{Sigma}. These loadings are the covariances between the original
#'     channels (rows) and the whitened components (columns).}
#'   \item{Psi}{When \code{PhiPsi = TRUE}, the corresponding correlations.
#'     Each row of \code{Phi} is divided by the channel standard deviation.}
#'   \item{decomp}{When \code{return_decomp = TRUE}, a list containing
#'     eigenvectors \code{U}, eigenvalues \code{D} and the inverse transform
#'     \code{inv_tW}, numerically equal to \code{Phi}.}
#'
#' @seealso \code{\link{ZCA_cor}}, \code{\link{PCA}}, \code{\link{whiten_fit}}
#'
#' @examples
#' S <- cov(matrix(rnorm(200 * 6), 200, 6))
#' res <- ZCA(S)
#' dim(res$W)
#'
#' @export
ZCA <- function(Sigma,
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
  
  dec <- .eigen_spd(Sigma, k = ncol(Sigma), method = eig_method, fast = fast, precomp = precomp)
  lambda <- dec$values
  U <- dec$vectors
  
  if (any(lambda <= 0)) {
    stop("Sigma must be positive-definite (eigenvalues > 0) for ZCA.")
  }
  
  result <- list()
  
  if (returnW) {
    W <- tcrossprod(sweep(U, 2L, 1 / sqrt(lambda), "*"), U)
    result$W <- .set_matrix_attr(
      W,
      row_names = paste0("L", seq_len(ncol(Sigma))),
      col_names = colnames(Sigma),
      method    = "ZCA"
    )
  }
  
  # For ZCA the forward loadings Sigma %*% t(W) also invert t(W).
  if (PhiPsi || return_decomp) {
    Phi <- tcrossprod(sweep(U, 2L, sqrt(lambda), "*"), U)
  }
  if (PhiPsi) {
    Psi <- sweep(Phi, 1L, sqrt(diag(Sigma)), "/")
    
    row_names <- colnames(Sigma)
    col_names <- paste0("L", seq_len(ncol(Sigma)))
    
    result$Phi <- .set_matrix_attr(Phi, row_names, col_names, "ZCA")
    result$Psi <- .set_matrix_attr(Psi, row_names, col_names, "ZCA")
  }

  if (return_decomp) {
    result$decomp <- list(
      U = U,
      D = lambda,
      inv_tW = Phi
    )
  }
  
  result
}
