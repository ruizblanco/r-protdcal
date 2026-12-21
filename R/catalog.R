#' ProtDCal capability catalog
#'
#' Returns the initial safety-oriented catalog. Engine-specific entries will be
#' populated only after conformance tests against a selected ProtDCal build.
#'
#' @return A data frame describing capability status and safety boundaries.
#' @export
pdc_catalog <- function() {
  data.frame(
    category = c("sequence", "three_dimensional", "three_dimensional"),
    capability = c("indices", "indices", "topographic_contact_weights"),
    support = c("planned", "planned", "forbidden"),
    weighting_policy = c("sequence_modifiers_allowed_after_validation", "unit_contact_only", "residue_property_weights_rejected"),
    validation_status = c("not_tested", "not_tested", "policy_enforced"),
    stringsAsFactors = FALSE
  )
}

#' Locate a ProtDCal installation
#'
#' @param jar Path to `ProtDCal.jar`.
#' @return An object of class `protdcal_engine`.
#' @export
pdc_engine <- function(jar) {
  pdc_require_scalar_character(jar, "jar")
  jar <- normalizePath(jar, winslash = "/", mustWork = FALSE)
  structure(
    list(jar = jar, exists = file.exists(jar)),
    class = "protdcal_engine"
  )
}
