# A full whitener of a fixed positive-definite covariance differs from another
# by an orthogonal transform. Only built-in rotation-invariant scores can share
# results. Never infer equivalence from rounded parameter labels or equal means.
.tune_rotation_groups <- function(candidates, scoring, score_fn, sign_reference) {
  index <- seq_along(candidates)
  if (!is.null(score_fn) || !is.null(sign_reference) ||
      !scoring %in% c("unsupervised", "accuracy", "gaussian_loglik")) {
    return(index)
  }
  keys <- vapply(index, function(i) {
    cfg <- candidates[[i]]
    if (!is.null(cfg$n_comp) || !is.null(cfg$var_threshold) || cfg$cov_estimator == "mcd") {
      return(as.character(i))
    }
    lambda <- if (is.character(cfg$lambda)) cfg$lambda else sprintf("%a", cfg$lambda)
    paste(cfg$cov_estimator, lambda)
  }, character(1))
  match(keys, keys)
}

# Keep a method-level table for programmatic use. Build the shorter display
# table before truncating either table, using only successful candidates.
.distinct_tune_ranking <- function(ranking, ordered, groups, scores, top_n) {
  ids <- groups[ordered]
  # Independent fits can disagree on a numerical boundary (e.g. nearest
  # centroid ties). In that case retain the different per-fold results.
  first <- ordered[match(ids, ids)]
  other <- which(first != ordered)
  if (length(other)) {
    ref <- scores[first[other], , drop = FALSE]
    delta <- abs(scores[ordered[other], , drop = FALSE] - ref)
    different <- other[rowSums(delta > 1e-10 * pmax(1, abs(ref))) > 0L]
    ids[different] <- -ordered[different]
  }
  keep <- which(!duplicated(ids))
  keep <- keep[seq_len(min(top_n, length(keep)))]
  tab <- ranking[ordered[keep], , drop = FALSE]
  tab$equivalent_methods <- vapply(keep, function(i) {
    methods <- ranking$method[ordered[ids == ids[i]]]
    if (length(methods) == 1L) "" else paste(methods, collapse = ", ")
  }, character(1))
  rownames(tab) <- NULL
  tab
}
