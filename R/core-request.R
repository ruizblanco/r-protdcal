# Calculation requests, shared by every engine. A request says what to
# calculate, independently of the engine that calculates it: the descriptor
# tags (parsed by the shared grammar), the project functions, the custom
# residue properties and groups, and the settings. Engines receive validated
# requests only (R/core-engine.R).

pdc_custom_name_ok <- function(x) grepl("^[A-Za-z][A-Za-z0-9]{0,31}\\z", x, perl = TRUE)

pdc_check_custom_properties <- function(properties) {
  properties <- pdc_properties_input(properties)
  if (!is.list(properties) || (length(properties) && is.null(names(properties)))) {
    pdc_abort("`properties` must be a named list of residue values.", class = "protdcal_invalid_resource")
  }
  if (!length(properties)) return(list())
  builtin <- c(pdc_index_catalog()$id, "None")
  out <- list()
  for (name in names(properties)) {
    if (!pdc_custom_name_ok(name) || name %in% builtin) {
      pdc_abort(sprintf("Custom property name `%s` must start with a letter, contain only letters and digits, and differ from built-in names.", name),
                class = "protdcal_invalid_resource", name = name)
    }
    out[[name]] <- pdc_check_property_values(properties[[name]], name)
  }
  out
}

# The values of one custom property, checked for both engines: 20 finite
# numbers named by one- or three-letter residue codes, each residue once.
# Returned in the order of pdc_aa1, named by one-letter codes.
pdc_check_property_values <- function(value, name) {
  if (!is.numeric(value) || length(value) != 20L || any(!is.finite(value)) || is.null(names(value))) {
    pdc_abort(sprintf("Custom property `%s` needs 20 finite values named by residue (one- or three-letter codes).", name),
              class = "protdcal_invalid_resource", name = name)
  }
  key <- names(value)
  if (all(key %in% pdc_aa3)) key <- pdc_aa1[match(key, pdc_aa3)]
  if (!setequal(key, pdc_aa1)) {
    pdc_abort(sprintf("Custom property `%s` must name each of the 20 residues once.", name),
              class = "protdcal_invalid_resource", name = name)
  }
  stats::setNames(as.double(value), key)[pdc_aa1]
}

# The ranges of one custom group, checked for both engines: (from, to)
# positions with 1 <= from <= to, as a matrix, a data frame or c(from, to).
pdc_check_group_ranges <- function(value, name) {
  if (is.numeric(value) && is.null(dim(value)) && length(value) %% 2L == 0L) value <- matrix(value, ncol = 2L, byrow = TRUE)
  if (is.data.frame(value)) value <- as.matrix(value)
  if (!is.numeric(value) || !is.matrix(value) || ncol(value) != 2L || !nrow(value) || any(!is.finite(value)) ||
      any(value %% 1 != 0) || any(value < 1) || any(value[, 1L] > value[, 2L])) {
    pdc_abort(sprintf("Custom group `%s` needs ranges of positions (from, to), with 1 <= from <= to.", name),
              class = "protdcal_invalid_resource", name = name)
  }
  matrix(as.integer(value), ncol = 2L, dimnames = list(NULL, c("from", "to")))
}

#' Read custom residue properties from a file
#'
#' The help page is maintained by hand in man/pdc_read_properties.Rd.
#' @export
pdc_read_properties <- function(path) {
  if (!is.character(path) || !length(path) || anyNA(path)) {
    pdc_abort("`path` must name one or more property files.", class = "protdcal_invalid_argument", argument = "path")
  }
  if (length(path) > 1L) {
    out <- do.call(c, lapply(path, pdc_read_properties))
    twice <- unique(names(out)[duplicated(names(out))])
    if (length(twice)) {
      pdc_abort(sprintf("Custom properties defined in more than one file: %s.", paste(twice, collapse = ", ")),
                class = "protdcal_invalid_resource", name = twice)
    }
    return(out)
  }
  if (!file.exists(path) || dir.exists(path)) {
    pdc_abort(sprintf("Property file does not exist: %s", path), class = "protdcal_file_error", path = path)
  }
  fail <- function(message) pdc_abort(sprintf("Property file %s: %s", path, message), class = "protdcal_invalid_resource",
                                      path = path)
  lines <- sub("^\ufeff", "", readLines(path, warn = FALSE, encoding = "UTF-8"))
  lines <- lines[nzchar(trimws(lines)) & !grepl("^\\s*#", lines)]
  if (length(lines) < 2L) fail("it needs a header line and at least one line of values.")
  # Separator of the header: tab, comma or semicolon, otherwise blanks.
  sep <- if (grepl("\t", lines[[1L]])) "\t" else if (grepl(",", lines[[1L]])) "," else if (grepl(";", lines[[1L]])) ";" else ""
  cells <- utils::read.table(text = lines, sep = sep, quote = "\"'", header = FALSE, colClasses = "character",
                             strip.white = TRUE, comment.char = "", fill = TRUE, check.names = FALSE)
  cells <- as.matrix(cells)
  cells[is.na(cells)] <- ""
  # Trailing separators leave empty columns.
  while (ncol(cells) > 1L && all(!nzchar(cells[, ncol(cells)]))) cells <- cells[, -ncol(cells), drop = FALSE]
  residue <- function(x) {
    x <- toupper(x)
    x[x == "HYS"] <- "HIS" # spelling of ProtDCal's own PropertyIndices.idx
    ifelse(x %in% pdc_aa1, x, pdc_aa1[match(x, pdc_aa3)])
  }
  header <- residue(cells[1L, -1L])
  first <- residue(cells[-1L, 1L])
  if (!anyNA(header)) {
    # One property per line: name, then one value per residue of the header.
    names <- cells[-1L, 1L]
    values <- cells[-1L, -1L, drop = FALSE]
    keys <- header
  } else if (!anyNA(first)) {
    # One residue per line: residue code, then one value per property of the header.
    names <- cells[1L, -1L]
    values <- t(cells[-1L, -1L, drop = FALSE])
    keys <- first
  } else {
    fail(paste("residues must be named by one- or three-letter codes, either in the header (one property per line)",
               "or in the first column (one residue per line)."))
  }
  if (anyDuplicated(names)) fail(sprintf("property names repeated: %s.", paste(unique(names[duplicated(names)]), collapse = ", ")))
  if (anyDuplicated(keys) || length(keys) != 20L || !setequal(keys, pdc_aa1)) {
    fail("it must give one value for each of the 20 residues, each residue once.")
  }
  out <- list()
  for (k in seq_along(names)) {
    text <- values[k, ]
    # Semicolon-separated files from spreadsheets may use decimal commas.
    if (sep == ";") text <- sub(",", ".", text, fixed = TRUE)
    number <- suppressWarnings(as.numeric(text))
    bad <- is.na(number) | !is.finite(number)
    if (any(bad)) {
      fail(sprintf("property `%s` has no finite number for %s.", names[[k]], paste(pdc_aa3[match(keys[bad], pdc_aa1)], collapse = ", ")))
    }
    out[[names[[k]]]] <- stats::setNames(number, keys)
  }
  pdc_check_custom_properties(out)
}

# `properties` arguments take a named list or the paths of property files.
pdc_properties_input <- function(properties) {
  if (is.character(properties)) pdc_read_properties(properties) else properties
}

pdc_check_custom_groups <- function(groups) {
  if (!is.list(groups) || (length(groups) && is.null(names(groups)))) {
    pdc_abort("`groups` must be a named list of position ranges.", class = "protdcal_invalid_resource")
  }
  if (!length(groups)) return(list())
  reserved <- c(pdc_builtin_groups(), "INT", "SUP")
  out <- list()
  for (name in names(groups)) {
    if (!pdc_custom_name_ok(name) || name %in% reserved) {
      pdc_abort(sprintf("Custom group name `%s` must start with a letter, contain only letters and digits, and differ from built-in groups.", name),
                class = "protdcal_invalid_resource", name = name)
    }
    out[[name]] <- pdc_check_group_ranges(groups[[name]], name)
  }
  out
}

pdc_default_settings <- function() {
  list(geometric_zero = 0L, harmonic_zero = 0L, t_cont = 4, s_cont = 8, percent_area = 5, dHSG = 9.4, n = 3)
}

# Allowed values of every setting, for requests and projects alike: the
# lower bound, the upper bound and whether the value must be whole.
# output_order (projects only) is TRUE or FALSE.
pdc_setting_rules <- list(
  t_cont = c(0, Inf, 0), s_cont = c(0, Inf, 0), percent_area = c(0, 100, 0), dHSG = c(0, Inf, 0), n = c(0, Inf, 0),
  bins = c(1, 10000, 1), decimals = c(-1, 15, 1), geometric_zero = c(0, 2, 1), harmonic_zero = c(0, 2, 1))

pdc_setting_valid <- function(name, x) {
  if (name == "output_order") return(is.logical(x) && length(x) == 1L && !is.na(x))
  rule <- pdc_setting_rules[[name]]
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= rule[[1]] && x <= rule[[2]] && (!rule[[3]] || x == round(x))
}

pdc_setting_range <- function(name) {
  if (name == "output_order") return("TRUE or FALSE")
  rule <- pdc_setting_rules[[name]]
  kind <- if (rule[[3]]) "a whole number" else "a number"
  if (is.finite(rule[[2]])) sprintf("%s from %s to %s", kind, rule[[1]], rule[[2]]) else sprintf("%s of at least %s", kind, rule[[1]])
}

# Complete settings: defaults for what is not given.
pdc_check_settings <- function(settings) {
  defaults <- pdc_default_settings()
  if (!is.list(settings) || (length(settings) && (is.null(names(settings)) || !all(names(settings) %in% names(defaults))))) {
    pdc_abort(sprintf("`settings` must be a named list with names among: %s.", paste(names(defaults), collapse = ", ")),
              class = "protdcal_invalid_argument", argument = "settings")
  }
  defaults[names(settings)] <- settings
  for (name in names(defaults)) {
    if (!pdc_setting_valid(name, defaults[[name]])) {
      pdc_abort(sprintf("`%s` must be %s.", name, pdc_setting_range(name)), class = "protdcal_invalid_argument", argument = name)
    }
  }
  defaults
}

# Resolve tags or a project, with custom resources and settings, into one
# validated request. Values given as arguments take precedence over those of
# the project.
pdc_request <- function(descriptors = NULL, project = NULL, properties = list(), groups = list(), settings = list()) {
  if (is.null(descriptors) == is.null(project)) {
    pdc_abort("Give either `descriptors` or `project`.", class = "protdcal_invalid_argument")
  }
  properties <- pdc_properties_input(properties)
  functions <- character()
  if (!is.null(project)) {
    if (is.character(project)) project <- pdc_project_read(project, properties = properties, custom_groups = groups)
    if (!inherits(project, "pdc_project")) {
      pdc_abort("`project` must be a project or the path of a .proj file.", class = "protdcal_invalid_argument")
    }
    properties <- c(project$properties, properties[setdiff(names(properties), names(project$properties))])
    groups <- c(project$custom_groups, groups[setdiff(names(groups), names(project$custom_groups))])
    calc <- project$settings[intersect(names(project$settings), names(pdc_default_settings()))]
    settings <- c(settings, calc[setdiff(names(calc), names(settings))])
    # Project functions are protein-level columns after the descriptors, in
    # the order of ProtDCal 4.0.
    functions <- as.character(project$functions)
    descriptors <- setdiff(pdc_project_descriptors(project), functions)
  }
  properties <- pdc_check_custom_properties(properties)
  groups <- pdc_check_custom_groups(groups)
  if (anyDuplicated(descriptors)) {
    pdc_abort("Descriptor tags must be unique.", class = "protdcal_duplicate_descriptor",
              tags = unique(descriptors[duplicated(descriptors)]))
  }
  parsed <- pdc_parse_descriptors(descriptors, names(properties), names(groups))
  structure(list(tags = descriptors, parsed = parsed, functions = functions, properties = properties, groups = groups,
                 settings = pdc_check_settings(settings), structure = any(parsed$structure)),
            class = "pdc_request")
}
