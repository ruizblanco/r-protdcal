pdc_read_lines <- function(path) {
  pdc_require_scalar_character(path, "path")
  if (!file.exists(path) || dir.exists(path)) {
    pdc_abort(sprintf("Configuration file does not exist: %s", path),
              class = "protdcal_file_error", path = path)
  }
  # R silently strips a leading BOM, but the engine does not: it rejects a
  # BOM-prefixed project and treats the BOM as part of the first IDL tag.
  con <- file(path, open = "rb")
  prefix <- tryCatch(readBin(con, what = "raw", n = 3L), finally = close(con))
  if (identical(prefix, as.raw(c(0xef, 0xbb, 0xbf)))) {
    pdc_abort("Configuration files must not begin with a UTF-8 byte order mark.",
              class = "protdcal_parse_error", path = path)
  }
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (!length(lines) || anyNA(lines) || any(!nzchar(trimws(lines)))) {
    pdc_abort("Configuration cannot be empty or contain blank lines.",
              class = "protdcal_parse_error", path = path)
  }
  lines
}

pdc_split_csv <- function(value, field) {
  if (grepl(",[[:space:]]*,", value)) {
    pdc_abort(sprintf("`%s` contains an empty value.", field),
              class = "protdcal_parse_error", field = field)
  }
  value <- sub(",[[:space:]]*$", "", value)
  values <- trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
  if (!length(values) || any(!nzchar(values))) {
    pdc_abort(sprintf("`%s` contains an empty value.", field),
              class = "protdcal_parse_error", field = field)
  }
  values
}

pdc_validate_idl_tags <- function(tags) {
  if (!is.character(tags) || !length(tags) || anyNA(tags) ||
      any(!nzchar(tags)) || any(tags != trimws(tags))) {
    pdc_abort("IDL must contain nonempty, unpadded descriptor tags.", class = "protdcal_parse_error")
  }
  if (anyDuplicated(tags)) {
    pdc_abort("IDL descriptor tags must be unique.", class = "protdcal_duplicate_descriptor")
  }
  result <- do.call(rbind, lapply(tags, pdc_parse_tag))
  rownames(result) <- NULL
  result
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

#' Read a ProtDCal direct descriptor list
#'
#' Only documented, currently cataloged sequence tags are accepted, and only in
#' the index-first form with explicit information-content bin suffixes, which
#' is what the characterized engine honours. A bare IDL
#' file is not an inference-ready specification and has not been approved for
#' engine execution; unknown and unverified 3D syntax is rejected.
#' @param path Path to an `.idl` file.
#' @return An object containing ordered tags and parsed metadata.
#' @export
read_pdc_idl <- function(path) {
  tags <- pdc_read_lines(path)
  metadata <- pdc_validate_idl_tags(tags)
  pdc_require_engine_idl_forms(metadata)
  structure(list(path = normalizePath(path, winslash = "/"), tags = tags,
                 metadata = metadata, execution_verified = FALSE),
            class = c("protdcal_idl", "list"))
}

#' Write an ordered ProtDCal direct descriptor list
#' @param idl A `protdcal_idl` object or character vector of tags.
#' @param path Destination path. The parent directory must exist.
#' @return `path`, invisibly.
#' @export
write_pdc_idl <- function(idl, path) {
  pdc_require_scalar_character(path, "path")
  tags <- if (inherits(idl, "protdcal_idl")) idl$tags else idl
  pdc_require_engine_idl_forms(pdc_validate_idl_tags(tags))
  if (!dir.exists(dirname(path))) {
    pdc_abort("Destination directory does not exist.", class = "protdcal_file_error", path = path)
  }
  writeLines(tags, path, useBytes = TRUE)
  invisible(path)
}

#' Read a ProtDCal combinatorial project
#'
#' Parses a deliberately limited subset of the native format. Unrecognized or
#' unsupported sections and unverified topographic contact encodings are
#' rejected. Parsed projects are not yet approved for engine execution.
#' @param path Path to a `.proj` file.
#' @return An object of class `protdcal_project`.
#' @export
read_pdc_project <- function(path) {
  lines <- pdc_read_lines(path)
  if (length(lines) %% 2L != 0L) {
    pdc_abort("Project sections require a header and a value line.", class = "protdcal_parse_error", path = path)
  }
  headers <- trimws(lines[seq.int(1L, length(lines), by = 2L)])
  values <- trimws(lines[seq.int(2L, length(lines), by = 2L)])
  expected_params <- "parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):"
  # D002: field 2 is the geometric, field 3 the harmonic mean option. The
  # package writes the names in that order; ProtDCal's own files name them
  # the other way round. Both are read.
  expected_options <- "options(decimals,geometricMeanType,harmonicMeanType,windexID,datasetType,outputOrder):"
  headers[headers == "options(decimals,harmonicMeanType,geometricMeanType,windexID,datasetType,outputOrder):"] <- expected_options
  section_names <- c("directory:", "indices:", "groups:", "invariants:", expected_params, expected_options)
  if (anyDuplicated(headers)) {
    pdc_abort("Project contains a duplicate section.", class = "protdcal_duplicate_section", path = path)
  }
  missing <- setdiff(section_names, headers)
  if (length(missing)) {
    pdc_abort(sprintf("Project is missing required sections: %s.", paste(missing, collapse = ", ")),
              class = "protdcal_parse_error", path = path)
  }
  fields <- stats::setNames(as.list(values), headers)
  indices <- pdc_split_csv(fields[["indices:"]], "indices")
  groups <- pdc_split_csv(fields[["groups:"]], "groups")
  invariants <- pdc_split_csv(fields[["invariants:"]], "invariants")
  pdc_require_ids(indices, "index")
  pdc_require_ids(groups, "group")
  pdc_require_ids(invariants, "invariant")
  extras <- setdiff(headers, section_names)
  contact_indices <- indices[pdc_index_categories(indices) == "topographic_contact"]
  contact_headers <- paste0(contact_indices, ":")
  if (length(intersect(extras, contact_headers))) {
    pdc_abort("Topographic contact weight sections are not yet supported; residue-property weights are forbidden.",
              class = "protdcal_forbidden_weighting", path = path)
  }
  if (length(extras)) {
    pdc_abort(sprintf("Unsupported project sections: %s.", paste(extras, collapse = ", ")),
              class = "protdcal_unsupported_section", path = path)
  }
  if (length(contact_indices)) {
    pdc_abort("Unit-contact encoding for topographic indices is not yet verified.",
              class = "protdcal_unverified_descriptor", path = path, indices = contact_indices)
  }
  parameters <- pdc_split_csv(fields[[expected_params]], "parameters")
  options <- pdc_split_csv(fields[[expected_options]], "options")
  if (length(parameters) != 8L || length(options) != 6L) {
    pdc_abort("Project parameters require 8 values and options require 6 values.",
              class = "protdcal_parse_error", path = path)
  }
  numeric_parameters <- suppressWarnings(as.numeric(parameters))
  numeric_options <- suppressWarnings(as.numeric(options[1:4]))
  if (anyNA(numeric_parameters) || any(!is.finite(numeric_parameters)) ||
      anyNA(numeric_options) || any(!is.finite(numeric_options)) ||
      any(numeric_options %% 1 != 0) || !numeric_options[[4]] %in% -1:4 ||
      !options[[5]] %in% c("fasta", "pdb", "true", "false") ||
      !options[[6]] %in% c("true", "false", "0", "1")) {
    pdc_abort("Project parameters or options contain invalid values.",
              class = "protdcal_parse_error", path = path)
  }
  # The native header calls these fields harmonic, geometric; the characterized
  # engine applies field 2 to the geometric and field 3 to the harmonic mean.
  pdc_parameters(t_cont = numeric_parameters[[1]], s_cont = numeric_parameters[[2]],
                 percent_area = numeric_parameters[[3]], dHSG = numeric_parameters[[4]],
                 n = numeric_parameters[[5]], intervals = numeric_parameters[[6]],
                 k = numeric_parameters[[7]], sub_graph_number = numeric_parameters[[8]],
                 decimals = numeric_options[[1]], geometric_mean_option = numeric_options[[2]],
                 harmonic_mean_option = numeric_options[[3]])
  if (any(pdc_index_categories(indices) == "structure") && numeric_options[[4]] != -1) {
    pdc_abort("3D indices cannot use a modification operator.",
              class = "protdcal_forbidden_weighting", path = path)
  }
  if (options[[5]] %in% c("fasta", "false")) {
    structural_groups <- pdc_registry()
    structural_groups <- structural_groups$id[structural_groups$type == "group" & structural_groups$category == "structure"]
    if (any(pdc_index_categories(indices) == "structure") || any(groups %in% structural_groups)) {
      pdc_abort("Structure-based indices and groups require PDB input.",
                class = "protdcal_invalid_spec", path = path)
    }
  }
  if (anyDuplicated(indices) || anyDuplicated(groups) || anyDuplicated(invariants)) {
    pdc_abort("Project contains duplicate identifiers.", class = "protdcal_parse_error", path = path)
  }
  structure(list(path = normalizePath(path, winslash = "/"), directory = fields[["directory:"]],
                 indices = indices, weight_sections = list(), groups = groups, invariants = invariants,
                 parameters = parameters, options = options, raw_lines = lines,
                 catalog_version = pdc_catalog_version, execution_verified = FALSE),
            class = c("protdcal_project", "list"))
}
