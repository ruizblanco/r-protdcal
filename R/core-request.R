# Calculation requests, shared by every engine. A request says what to
# calculate, independently of the engine that calculates it: the descriptor
# tags (parsed by the shared grammar), the project functions, the custom
# residue properties and groups, and the settings. Engines receive validated
# requests only (R/core-engine.R).

pdc_custom_name_ok <- function(x) grepl("^[A-Za-z][A-Za-z0-9]{0,31}\\z", x, perl = TRUE)

pdc_check_custom_properties <- function(properties) {
  if (!is.list(properties) || (length(properties) && is.null(names(properties)))) {
    pdc_abort("`properties` must be a named list of residue values.", class = "protdcal_invalid_resource")
  }
  if (!length(properties)) return(list())
  builtin <- c(pdc_index_catalog()$id, "None")
  out <- list()
  for (name in names(properties)) {
    value <- properties[[name]]
    if (!pdc_custom_name_ok(name) || name %in% builtin) {
      pdc_abort(sprintf("Custom property name `%s` must start with a letter, contain only letters and digits, and differ from built-in names.", name),
                class = "protdcal_invalid_resource", name = name)
    }
    if (!is.numeric(value) || length(value) != 20L || any(!is.finite(value)) || is.null(names(value))) {
      pdc_abort(sprintf("Custom property `%s` needs 20 finite values named by residue (one- or three-letter codes).", name),
                class = "protdcal_invalid_resource", name = name)
    }
    key <- names(value)
    if (all(key %in% pdc_aa3)) key <- pdc_aa1[match(key, pdc_aa3)]
    if (!setequal(key, pdc_aa1)) {
      pdc_abort(sprintf("Custom property `%s` must name each of the 20 residues once.", name), class = "protdcal_invalid_resource")
    }
    out[[name]] <- stats::setNames(as.double(value), key)[pdc_aa1]
  }
  out
}

pdc_check_custom_groups <- function(groups) {
  if (!is.list(groups) || (length(groups) && is.null(names(groups)))) {
    pdc_abort("`groups` must be a named list of position ranges.", class = "protdcal_invalid_resource")
  }
  if (!length(groups)) return(list())
  reserved <- c(pdc_builtin_groups(), "INT", "SUP")
  out <- list()
  for (name in names(groups)) {
    value <- groups[[name]]
    if (!pdc_custom_name_ok(name) || name %in% reserved) {
      pdc_abort(sprintf("Custom group name `%s` must start with a letter, contain only letters and digits, and differ from built-in groups.", name),
                class = "protdcal_invalid_resource", name = name)
    }
    if (is.numeric(value) && is.null(dim(value))) value <- matrix(value, ncol = 2L, byrow = TRUE)
    if (is.data.frame(value)) value <- as.matrix(value)
    if (!is.numeric(value) || ncol(value) != 2L || !nrow(value) || any(!is.finite(value)) ||
        any(value %% 1 != 0) || any(value < 1) || any(value[, 1L] > value[, 2L])) {
      pdc_abort(sprintf("Custom group `%s` needs ranges of positions (from, to), with 1 <= from <= to.", name),
                class = "protdcal_invalid_resource", name = name)
    }
    out[[name]] <- matrix(as.integer(value), ncol = 2L, dimnames = list(NULL, c("from", "to")))
  }
  out
}

pdc_default_settings <- function() {
  list(geometric_zero = 0L, harmonic_zero = 0L, t_cont = 4, s_cont = 8, percent_area = 5, dHSG = 9.4, n = 3)
}

# Complete settings: defaults for what is not given.
pdc_check_settings <- function(settings) {
  defaults <- pdc_default_settings()
  if (!is.list(settings) || (length(settings) && (is.null(names(settings)) || !all(names(settings) %in% names(defaults))))) {
    pdc_abort(sprintf("`settings` must be a named list with names among: %s.", paste(names(defaults), collapse = ", ")),
              class = "protdcal_invalid_argument", argument = "settings")
  }
  defaults[names(settings)] <- settings
  for (name in c("geometric_zero", "harmonic_zero")) {
    if (!defaults[[name]] %in% 0:2) {
      pdc_abort(sprintf("`%s` must be 0, 1 or 2.", name), class = "protdcal_invalid_argument", argument = name)
    }
  }
  lapply(defaults, unlist)
}

# Resolve tags or a project, with custom resources and settings, into one
# validated request. Values given as arguments take precedence over those of
# the project.
pdc_request <- function(descriptors = NULL, project = NULL, properties = list(), groups = list(), settings = list()) {
  if (is.null(descriptors) == is.null(project)) {
    pdc_abort("Give either `descriptors` or `project`.", class = "protdcal_invalid_argument")
  }
  functions <- character()
  if (!is.null(project)) {
    if (is.character(project)) project <- pdc_project_read(project, properties = properties, custom_groups = groups)
    # A project read by the JAR wrapper's reader is read again by the shared one.
    if (inherits(project, "protdcal_project") && !is.null(project$path)) {
      project <- pdc_project_read(project$path, properties = properties, custom_groups = groups)
    }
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
