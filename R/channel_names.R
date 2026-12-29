# Only names supplied by the caller identify channels. Generated V1, V2, ...
# labels are for display and must not change positional matching.
.validate_channel_names <- function(labels, what) {
  if (!is.null(labels) &&
      (anyNA(labels) || any(!nzchar(trimws(labels))) || anyDuplicated(labels))) {
    stop(sprintf("%s must have unique, non-empty channel names.", what), call. = FALSE)
  }
  labels
}

.channel_names <- function(x, what = "X") {
  .validate_channel_names(colnames(x), what)
}

# Models saved before channel_names was recorded used V1, V2, ... for
# unnamed data. These synthetic labels cannot identify a recording montage.
.model_channel_names <- function(model) {
  if ("channel_names" %in% names(model)) return(model$channel_names)
  labels <- names(model$center)
  if (identical(labels, paste0("V", seq_along(labels)))) NULL else labels
}

.channel_order <- function(labels, expected, what) {
  if (is.null(expected) || is.null(labels) || identical(labels, expected)) return(NULL)
  index <- match(expected, labels)
  if (length(labels) != length(expected) || anyNA(index)) {
    stop(sprintf("%s channel names do not match. Missing [%s], unexpected [%s].",
                 what, paste(setdiff(expected, labels), collapse = ", "),
                 paste(setdiff(labels, expected), collapse = ", ")), call. = FALSE)
  }
  index
}

.align_channels <- function(x, expected, what = "newdata") {
  idx <- .channel_order(.channel_names(x, what), expected, what)
  if (is.null(idx)) x else x[, idx, drop = FALSE]
}

.align_cov_channels <- function(x, expected = NULL, what = "covariance") {
  if (!is.matrix(x) || nrow(x) != ncol(x)) {
    stop(sprintf("%s must be a square matrix.", what), call. = FALSE)
  }
  rows <- .validate_channel_names(rownames(x), what)
  cols <- .channel_names(x, what)
  if (is.null(rows) && is.null(cols)) return(x)
  if (is.null(rows)) rows <- cols
  if (is.null(cols)) cols <- rows
  if (is.null(expected)) expected <- cols
  i <- .channel_order(rows, expected, what)
  j <- .channel_order(cols, expected, what)
  if (!is.null(i)) x <- x[i, , drop = FALSE]
  if (!is.null(j)) x <- x[, j, drop = FALSE]
  dimnames(x) <- list(expected, expected)
  x
}
