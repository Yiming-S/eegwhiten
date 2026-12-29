# Chen, Wiesel and Hero (2011), equations (8)-(9), doi:10.1109/TSP.2011.2138698.
# Each step shrinks the new scatter toward I *before* restoring trace p.
# The weighted extension replaces 1/n with normalized observation weights.
.regularized_tyler_shape <- function(Xc, w, lambda, tol, max_iter, eps) {
  p <- ncol(Xc)
  lengths <- sqrt(rowSums(Xc ^ 2))
  keep <- lengths > 0
  if (!all(keep)) {
    warning("Ignoring zero-norm centered observations in the regularized Tyler ",
            "shape and scale estimates.", call. = FALSE)
  }
  U <- Xc[keep, , drop = FALSE] / lengths[keep]
  Ut <- t(U)
  weights <- w[keep] / sum(w[keep])
  S <- diag(p)
  for (iter in seq_len(max_iter)) {
    # Mahalanobis distances of the unit directions, without forming inv(S).
    Y <- backsolve(chol(S), Ut, transpose = TRUE)
    q <- pmax(colSums(Y ^ 2), eps)
    next_S <- crossprod(U * sqrt((1 - lambda) * p * weights / q))
    diag(next_S) <- diag(next_S) + lambda
    next_S <- next_S / mean(diag(next_S))
    rel <- norm(next_S - S, "F") / norm(S, "F")
    S <- next_S
    if (rel < tol) break
  }
  list(shape = S, converged = rel < tol, iterations = iter)
}
