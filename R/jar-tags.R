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

# The JAR wrapper's classifier of one tag against the JAR's catalog
# (pdc_registry()), in either index-first or group-first order, so that a
# refused tag gets the most specific reason (unknown, weighted or unverified
# 3D, a form the engine does not honour in IDL files). The public parser is
# pdc_parse_descriptors(); its column `jar` says whether the JAR engine
# calculates a tag.
pdc_parse_tag <- function(tag) {
  pdc_require_scalar_character(tag, "tag")
  parts <- pdc_tag_fields(tag)[, 1L]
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

# Forms the tested v4.0 JAR does not honour in an IDL file, although they are
# semantically parseable: with no error status it drops a group-first tag
# (logging an ERROR) and rewrites a bare MI/SI/TI to the configured bin count
# (e.g. MI -> MI50) so that the emitted column differs from the request.
# Accepting either would let a requested column silently vanish or change name.
pdc_require_engine_idl_forms <- function(metadata) {
  not_index_first <- metadata$tag[metadata$tag_order != "index_first"]
  if (length(not_index_first)) {
    pdc_abort("Only index-first IDL tags (INDEX_MODIFIER_GROUP_INVARIANT) are honoured by the characterized engine.",
              class = "protdcal_unsupported_tag_form", tags = not_index_first)
  }
  bare <- metadata$tag[metadata$invariant %in% c("MI", "SI", "TI") & is.na(metadata$invariant_suffix)]
  if (length(bare)) {
    pdc_abort("Information-content invariants in IDL tags require an explicit bin suffix (e.g. MI50).",
              class = "protdcal_unsupported_tag_form", tags = bare)
  }
  invisible(metadata)
}
