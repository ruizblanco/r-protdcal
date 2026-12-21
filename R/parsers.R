# Native ProtDCal configuration parsers

pdc_read_lines <- function(path) {
  pdc_require_scalar_character(path, "path")
  if (!file.exists(path) || dir.exists(path)) {
    pdc_abort(sprintf("Configuration file does not exist: %s", path),
              class = "protdcal_file_error", path = path)
  }
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (any(grepl("\\r", lines, fixed = TRUE))) {
    pdc_abort("Configuration contains carriage-return characters.",
              class = "protdcal_parse_error", path = path)
  }
  lines
}

pdc_split_csv <- function(value, field, allow_empty = FALSE) {
  if (!is.character(value) || length(value) != 1L) {
    pdc_abort(sprintf("`%s` must contain one character value.", field),
              class = "protdcal_parse_error", field = field)
  }
  values <- trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
  if (length(values) > 1L && !nzchar(values[[length(values)]])) {
    values <- values[-length(values)]
  }
  if (!allow_empty && (!length(values) || any(!nzchar(values)))) {
    pdc_abort(sprintf("`%s` contains an empty comma-separated value.", field),
              class = "protdcal_parse_error", field = field)
  }
  if (allow_empty && length(values) == 1L && !nzchar(values[[1L]])) {
    return(character())
  }
  values
}

pdc_parse_named_section <- function(lines, section, path) {
  index <- which(trimws(lines) == paste0(section, ":"))
  if (length(index) != 1L || index == length(lines)) {
    pdc_abort(sprintf("Project must contain exactly one `%s:` section with a value.", section),
              class = "protdcal_parse_error", path = path, section = section)
  }
  value <- trimws(lines[[index + 1L]])
  if (!nzchar(value)) {
    pdc_abort(sprintf("Project section `%s:` cannot be empty.", section),
              class = "protdcal_parse_error", path = path, section = section)
  }
  value
}

pdc_parse_project_options <- function(value, path) {
  match <- regexec("^options\\(([^)]+)\\):$", value)
  # This helper receives the section header through the caller's line scan.
  invisible(match)
}

pdc_forbidden_contact_weight_indices <- c(
  "wSp", "wNc", "wFLC", "wNLC", "wCO", "wLCO", "wRWCO", "wCTP", "wCLQ",
  "wRG", "wDHBd", "wPhiH", "wPhiS", "wPhiI", "wPsiH", "wPsiS", "wPsiI"
)

pdc_validate_project_weight_sections <- function(indices, weight_sections, path) {
  unsafe <- intersect(indices, pdc_forbidden_contact_weight_indices)
  explicit_unsafe <- intersect(names(weight_sections), pdc_forbidden_contact_weight_indices)
  if (length(unsafe) || length(explicit_unsafe)) {
    offending <- unique(c(unsafe, explicit_unsafe))
    pdc_abort(
      sprintf("Residue-property contact weighting is not available for 3D indices: %s.",
              paste(offending, collapse = ", ")),
      class = "protdcal_forbidden_weighting",
      path = path,
      indices = offending
    )
  }
  invisible(TRUE)
}

#' Read a ProtDCal direct descriptor list
#'
#' @param path Path to an `.idl` file.
#' @return An object of class `protdcal_idl` containing ordered native tags.
#' @export
read_pdc_idl <- function(path) {
  lines <- pdc_read_lines(path)
  if (!length(lines)) {
    pdc_abort("IDL file cannot be empty.", class = "protdcal_parse_error", path = path)
  }
  if (any(!nzchar(trimws(lines)))) {
    pdc_abort("IDL files cannot contain blank lines.", class = "protdcal_parse_error", path = path)
  }
  tags <- trimws(lines)
  if (any(grepl("[[:space:]]", tags))) {
    pdc_abort("IDL descriptor tags cannot contain whitespace.", class = "protdcal_parse_error", path = path)
  }
  if (any(!nzchar(tags))) {
    pdc_abort("IDL descriptor tags cannot be empty.", class = "protdcal_parse_error", path = path)
  }
  if (anyDuplicated(tags)) {
    pdc_abort("IDL descriptor tags must be unique and ordered.",
              class = "protdcal_duplicate_descriptor", path = path)
  }
  unsafe <- tags[grepl("^(w(CO|Nc|FLC|NLC|LCO|RWCO|CTP|CLQ|RG|Sp|DHBd)|w(Phi|Psi))_", tags)]
  if (length(unsafe)) {
    pdc_abort(
      sprintf("Residue-property weighted 3D descriptor tags are forbidden: %s.",
              paste(unsafe, collapse = ", ")),
      class = "protdcal_forbidden_weighting",
      path = path,
      tags = unsafe
    )
  }
  structure(list(path = normalizePath(path, winslash = "/"), tags = tags),
            class = c("protdcal_idl", "list"))
}

#' Write an ordered ProtDCal direct descriptor list
#'
#' @param idl A `protdcal_idl` object or character vector of tags.
#' @param path Destination path.
#' @return `path`, invisibly.
#' @export
write_pdc_idl <- function(idl, path) {
  pdc_require_scalar_character(path, "path")
  tags <- if (inherits(idl, "protdcal_idl")) idl$tags else idl
  if (!is.character(tags) || anyNA(tags) || any(!nzchar(tags))) {
    pdc_abort("`idl` must contain non-empty descriptor tags.", class = "protdcal_invalid_argument")
  }
  # Reuse the safety and uniqueness rules without requiring a source file.
  tmp <- tempfile(fileext = ".idl")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(tags, tmp, useBytes = TRUE)
  checked <- read_pdc_idl(tmp)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(checked$tags, path, useBytes = TRUE)
  invisible(path)
}

#' Read a ProtDCal combinatorial project
#'
#' @param path Path to a `.proj` file.
#' @return An object of class `protdcal_project`.
#' @export
read_pdc_project <- function(path) {
  lines <- pdc_read_lines(path)
  if (!length(lines) || any(!nzchar(trimws(lines)))) {
    pdc_abort("Project files cannot be empty or contain blank lines.",
              class = "protdcal_parse_error", path = path)
  }
  directory <- pdc_parse_named_section(lines, "directory", path)
  indices_value <- pdc_parse_named_section(lines, "indices", path)
  groups_value <- pdc_parse_named_section(lines, "groups", path)
  invariants_value <- pdc_parse_named_section(lines, "invariants", path)
  indices <- pdc_split_csv(indices_value, "indices")
  groups <- pdc_split_csv(groups_value, "groups")
  invariants <- pdc_split_csv(invariants_value, "invariants")

  parameter_header <- grep("^parameters\\([^)]*\\):$", trimws(lines), value = TRUE)
  option_header <- grep("^options\\([^)]*\\):$", trimws(lines), value = TRUE)
  if (length(parameter_header) != 1L || length(option_header) != 1L) {
    pdc_abort("Project must contain exactly one parameters and one options section.",
              class = "protdcal_parse_error", path = path)
  }
  parameter_index <- which(trimws(lines) == parameter_header)
  option_index <- which(trimws(lines) == option_header)
  if (parameter_index + 1L > length(lines) || option_index + 1L > length(lines)) {
    pdc_abort("Project parameters and options sections require values.",
              class = "protdcal_parse_error", path = path)
  }
  parameter_values <- pdc_split_csv(trimws(lines[[parameter_index + 1L]]), "parameters")
  option_values <- pdc_split_csv(trimws(lines[[option_index + 1L]]), "options")
  if (length(parameter_values) != 8L || length(option_values) != 6L) {
    pdc_abort("Project parameters require 8 values and options require 6 values.",
              class = "protdcal_parse_error", path = path)
  }

  weight_sections <- list()
  for (i in seq_along(lines)) {
    match <- regexec("^([^:]+):$", trimws(lines[[i]]))[[1L]]
    if (match[[1L]] == -1L || i == length(lines)) next
    name <- sub(":$", "", trimws(lines[[i]]))
    if (name %in% c("directory:", "indices:", "groups:", "invariants:") ||
        grepl("^(parameters|options)\\(", name)) next
    if (name %in% indices && !is.null(weight_sections[[name]])) {
      pdc_abort(sprintf("Duplicate project section: %s", name),
                class = "protdcal_duplicate_section", path = path)
    }
    if (name %in% indices) weight_sections[[name]] <- pdc_split_csv(trimws(lines[[i + 1L]]), name)
  }
  pdc_validate_project_weight_sections(indices, weight_sections, path)

  result <- list(
    path = normalizePath(path, winslash = "/"),
    directory = directory,
    indices = indices,
    weight_sections = weight_sections,
    groups = groups,
    invariants = invariants,
    parameters = parameter_values,
    options = option_values,
    raw_lines = lines
  )
  structure(result, class = c("protdcal_project", "list"))
}
