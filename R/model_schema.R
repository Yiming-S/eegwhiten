# Model format changes independently of package releases. A missing marker
# identifies models saved before format tracking was introduced.
.ew_schema <- 1L

.ew_stamp <- function(x) {
  attr(x, "eegwhiten_schema") <- .ew_schema
  x
}

.ew_check <- function(x) {
  schema <- attr(x, "eegwhiten_schema", exact = TRUE)
  if (!is.null(schema) && !identical(schema, .ew_schema)) {
    stop("Unsupported eegwhiten model format. Use a compatible package version or refit the model.",
         call. = FALSE)
  }
  invisible(NULL)
}
