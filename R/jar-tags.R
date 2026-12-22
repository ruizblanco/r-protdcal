pdc_catalog_ids <- function(type) {
  catalog <- pdc_registry()
  catalog$id[catalog$type == type]
}

pdc_require_ids <- function(values, type) {
  unknown <- setdiff(values, pdc_catalog_ids(type))
  if (length(unknown)) {
    pdc_abort(sprintf("Unknown or unsupported %s IDs: %s.", type, paste(unknown, collapse = ", ")),
              class = "protdcal_unknown_identifier", ids = unknown)
  }
  invisible(values)
}

pdc_index_categories <- function(indices) {
  index <- pdc_registry()
  index <- index[index$type == "index", , drop = FALSE]
  index$category[match(indices, index$id)]
}

pdc_invariant_parts <- function(value) {
  ids <- pdc_catalog_ids("invariant")
  if (value %in% ids) return(list(id = value, suffix = NA_character_))
  if (grepl("^(MI|SI|TI)[1-9][0-9]*$", value)) {
    return(list(id = substr(value, 1L, 2L), suffix = substring(value, 3L)))
  }
  NULL
}

#' Parse a documented ProtDCal descriptor tag
#'
#' Recognizes the currently cataloged four-field sequence tag forms in either
#' index-first or group-first order. Information-content suffixes are recorded
#' as text: their effect on the engine has not yet been verified. This parser
#' does not constitute execution approval or an inference-ready configuration.
#' Unknown/custom identifiers and 3D tags are rejected pending characterization.
#'
#' @param tag One exact native descriptor tag.
#' @return A one-row data frame of semantic fields and evidence status.
#' @export
pdc_parse_tag <- function(tag) {
  pdc_require_scalar_character(tag, "tag")
  if (grepl("[[:space:]]", tag)) {
    pdc_abort("Descriptor tags cannot contain whitespace.", class = "protdcal_parse_error", tag = tag)
  }
  parts <- strsplit(tag, "_", fixed = TRUE)[[1L]]
  if (length(parts) != 4L || any(!nzchar(parts)) || endsWith(tag, "_")) {
    pdc_abort("Descriptor tag must have four nonempty fields.", class = "protdcal_parse_error", tag = tag)
  }
  indices <- pdc_catalog_ids("index")
  groups <- pdc_catalog_ids("group")
  invariant <- pdc_invariant_parts(parts[[4L]])
  index_first <- parts[[1L]] %in% indices && parts[[3L]] %in% groups
  group_first <- parts[[1L]] %in% groups && parts[[2L]] %in% indices
  if (index_first && group_first) {
    pdc_abort("Descriptor tag order is ambiguous.", class = "protdcal_ambiguous_descriptor", tag = tag)
  }
  if (!index_first && !group_first) {
    pdc_abort("Descriptor index or group is unknown or unsupported.",
              class = "protdcal_unknown_identifier", tag = tag)
  }
  index <- if (index_first) parts[[1L]] else parts[[2L]]
  group <- if (index_first) parts[[3L]] else parts[[1L]]
  modifier <- if (index_first) parts[[2L]] else parts[[3L]]
  category <- pdc_index_categories(index)
  if (category == "topographic_contact") {
    if (!modifier %in% pdc_catalog_ids("modifier")) {
      pdc_abort("Unverified or property-weighted topographic descriptor is forbidden.",
                class = "protdcal_forbidden_weighting", tag = tag)
    }
    pdc_abort("Unit-contact encoding for this topographic descriptor is not yet verified.",
              class = "protdcal_unverified_descriptor", tag = tag)
  }
  if (category == "structure") {
    pdc_abort("3D descriptor tag semantics are not yet verified.",
              class = "protdcal_unverified_descriptor", tag = tag)
  }
  pdc_require_ids(modifier, "modifier")
  if (is.null(invariant)) {
    pdc_abort("Descriptor invariant is unknown or unsupported.",
              class = "protdcal_unknown_identifier", tag = tag)
  }
  data.frame(tag = tag, index = index, index_category = category,
             modifier = modifier, group = group, invariant = invariant$id,
             invariant_suffix = invariant$suffix,
             tag_order = if (index_first) "index_first" else "group_first",
             validation_status = "documented_unverified",
             catalog_version = pdc_catalog_version, stringsAsFactors = FALSE)
}
