#' Abort with a ProtDCal package error
#'
#' @param message Error message.
#' @param class Additional condition classes.
#' @param ... Additional fields attached to the condition.
#' @keywords internal
pdc_abort <- function(message, class = character(), ...) {
  fields <- list(...)
  condition <- structure(
    c(fields, list(message = message, call = NULL)),
    class = c(class, "protdcal_error", "error", "condition")
  )
  stop(condition)
}

pdc_require_scalar_character <- function(value, name) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
    pdc_abort(
      sprintf("`%s` must be one non-empty character value.", name),
      class = "protdcal_invalid_argument",
      argument = name
    )
  }
  invisible(value)
}

pdc_require_scalar_logical <- function(value, name) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    pdc_abort(
      sprintf("`%s` must be one non-missing logical value.", name),
      class = "protdcal_invalid_argument",
      argument = name
    )
  }
  invisible(value)
}

pdc_require_scalar_numeric <- function(value, name, finite = TRUE) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      (finite && !is.finite(value))) {
    pdc_abort(
      sprintf("`%s` must be one %s numeric value.", name, if (finite) "finite" else "numeric"),
      class = "protdcal_invalid_argument",
      argument = name
    )
  }
  invisible(value)
}

pdc_warn <- function(message, class = character()) {
  warning(structure(class = c(class, "protdcal_warning", "warning", "condition"),
                    list(message = message, call = NULL)))
}
