############################################################
# Whitening via SVD of the covariance matrix
############################################################

#' SVD-based whitening on the covariance matrix
#'
#' Perform whitening using the singular value decomposition (SVD)
#' of a symmetric positive-definite covariance matrix. For SPD
#' matrices, SVD and eigen-decomposition coincide up to ordering,
#' but this function may be convenient in some workflows.
#'
#' @param Sigma Symmetric positive-definite covariance matrix.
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
#' @param fast Logical; if \code{TRUE}, allow faster approximate settings
#'   for iterative eigensolvers.
#' @param precomp Optional precomputed eigendecomposition of \code{Sigma}
#'   (a list with \code{values} and \code{vectors}) used internally to avoid
#'   recomputing the decomposition. Reused only when it holds at least
#'   \code{n_comp} components.
#'
#' @return A list with some of the elements:
#'   \item{W}{Whitening matrix based on the SVD.}
#'   \item{Phi}{Factor loadings in the original space.}
#'   \item{Psi}{Standardized loadings.}
#'
#' @seealso \code{\link{PCA}}, \code{\link{ZCA}}, \code{\link{whiten_fit}}
#'
#' @examples
#' S <- cov(matrix(rnorm(200 * 6), 200, 6))
#' res <- SVD(S, n_comp = 3)
#' dim(res$W)
#'
#' @export
SVD <- function(Sigma,
                n_comp = NULL,
                sign_ref = NULL,
                returnW = TRUE,
                PhiPsi = TRUE,
                return_decomp = FALSE,
                eig_method = c("auto", "base", "rspectra"),
                fast = FALSE,
                precomp = NULL) {
  # For a symmetric positive covariance, the singular directions and values
  # are its eigenvectors and eigenvalues. Preserve the SVD labels and API.
  result <- PCA(Sigma, n_comp = n_comp, sign_ref = sign_ref, returnW = returnW,
                PhiPsi = PhiPsi, return_decomp = return_decomp,
                eig_method = match.arg(eig_method), fast = fast, precomp = precomp)
  if (returnW) {
    rownames(result$W) <- paste0("SV", seq_len(nrow(result$W)))
    attr(result$W, "method") <- "SVD"
  }
  if (PhiPsi) {
    for (nm in c("Phi", "Psi")) {
      colnames(result[[nm]]) <- paste0("SV", seq_len(ncol(result[[nm]])))
      attr(result[[nm]], "method") <- "SVD"
    }
  }
  result
}
