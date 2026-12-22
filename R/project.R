# Projects for the R engine: one object, `pdc_project`, built in code, from the
# comprehensive template or from a ProtDCal 4.0 `.proj` file, and written back
# in the strict 4.0 format (runs unchanged in the JAR) or in an annotated
# dialect (comments, one item per line, self-contained resources).
#
# Facts about the 4.0 format (help *Projects*, checked with the JAR; see
# R_ENGINE_PLAN.md findings): header/value line pairs; `indices:`, then one
# section per weighted contact index (`wNc:` followed by its weights),
# `user-defined:`, `cdk:` (TAE; the help's `cdk indices:` is ignored, D031),
# `functions:`, `groups:`, `invariants:`, eight parameters and six options.
# Columns are ordered: indices as given (weights expanded in place), TAE,
# custom properties, then groups, then invariants (fastest), then functions.

pdc_project_functions <- c("DGfold", "DGwat", "DGconf", "DGpack", "ln(kf)", "DGscr", "DGHBd")

pdc_project_params_header <- "parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):"
pdc_project_options_header <- "options(decimals,harmonicMeanType,geometricMeanType,windexID,datasetType,outputOrder):"

pdc_project_default_settings <- function() {
  list(t_cont = 4, s_cont = 8, percent_area = 5, dHSG = 9.4, n = 3, bins = 50L, decimals = -1L,
       geometric_zero = 0L, harmonic_zero = 0L, output_order = TRUE)
}

pdc_project_error <- function(message, ...) {
  pdc_abort(message, class = c("protdcal_project_error", "protdcal_parse_error"), ...)
}

# Java's Double.toString for the values used in labels (INT5.0, INT12.5).
pdc_java_double <- function(x) {
  if (x == round(x) && abs(x) < 1e7) sprintf("%.1f", x) else format(x, digits = 15)
}

pdc_modifier_windex <- c(NO = -1L, AC = 0L, GR = 1L, KH = 2L, IB = 3L, ES = 4L)

pdc_check_modifier <- function(modifier) {
  if (!is.character(modifier) || length(modifier) != 1L || is.na(modifier) ||
      !grepl("^(NO|IB|ES|(AC|GR|KH)[1-9][0-9]*)$", modifier)) {
    pdc_project_error("`modifier` must be one of NO, IB, ES, AC<k>, GR<k> or KH<m> (k, m positive whole numbers).",
                      value = modifier)
  }
  modifier
}

# Splits indices written as wXX(weight) into the index and its weights.
pdc_project_split_weights <- function(indices, weights) {
  inline <- regmatches(indices, regexec("^(w[A-Za-z0-9]+)\\((.+)\\)$", indices))
  has <- lengths(inline) == 3L
  for (i in which(has)) {
    name <- inline[[i]][2L]
    weights[[name]] <- unique(c(weights[[name]], inline[[i]][3L]))
  }
  indices[has] <- vapply(inline[has], `[`, "", 2L)
  list(indices = unique(indices), weights = weights)
}

#' Create, read and write ProtDCal projects
#'
#' See the help page for the full description.
#' @export
pdc_project <- function(indices, groups = "PRT", invariants = "N1", modifier = "NO", weights = list(),
                        functions = character(), properties = list(), custom_groups = list(), settings = list(),
                        input = c("fasta", "pdb"), directory = "input", mode = NULL) {
  input <- match.arg(input)
  for (arg in c("indices", "groups", "invariants")) {
    value <- get(arg)
    if (!is.character(value) || !length(value) || anyNA(value) || any(!nzchar(value))) {
      pdc_project_error(sprintf("`%s` must be a nonempty character vector.", arg), argument = arg)
    }
  }
  if (!is.list(weights) || (length(weights) && is.null(names(weights)))) {
    pdc_project_error("`weights` must be a named list: contact index = character vector of weights.")
  }
  split <- pdc_project_split_weights(indices, lapply(weights, as.character))
  indices <- split$indices
  weights <- split$weights
  if (anyDuplicated(groups) || anyDuplicated(invariants)) {
    pdc_project_error("Groups and invariants must be unique.")
  }
  modifier <- pdc_check_modifier(modifier)
  if (!is.character(functions) || anyNA(functions) || length(setdiff(functions, pdc_project_functions))) {
    pdc_project_error(sprintf("Unknown functions; available: %s.", paste(pdc_project_functions, collapse = ", ")),
                      value = setdiff(functions, pdc_project_functions))
  }
  defaults <- pdc_project_default_settings()
  if (!is.list(settings) || (length(settings) && (is.null(names(settings)) || length(setdiff(names(settings), names(defaults)))))) {
    pdc_project_error(sprintf("`settings` may contain only: %s.", paste(names(defaults), collapse = ", ")))
  }
  settings <- c(settings, defaults[setdiff(names(defaults), names(settings))])[names(defaults)]
  pdc_check_project_settings(settings)
  if (!is.null(mode)) mode <- pdc_resolve_mode(mode)
  properties <- pdc_check_custom_properties(properties, "corrected")
  custom_groups <- pdc_check_custom_groups(custom_groups)
  # Contact indices: every one needs at least one weight; None = unweighted.
  contact <- indices %in% pdc_contact_indices
  for (name in indices[contact]) if (!length(weights[[name]])) weights[[name]] <- "None"
  extra <- setdiff(names(weights), indices[contact])
  if (length(extra)) {
    pdc_project_error(sprintf("Weights given for indices that are not selected contact indices: %s.",
                              paste(extra, collapse = ", ")))
  }
  weights <- if (any(contact)) weights[indices[contact]] else list()
  project <- structure(list(directory = directory, indices = indices, weights = weights, functions = functions,
                            groups = groups, invariants = invariants, modifier = modifier, settings = settings,
                            input = input, properties = properties, custom_groups = custom_groups, mode = mode),
                       class = c("pdc_project", "list"))
  # Validate every descriptor once, against the custom resources.
  pdc_project_descriptors(project, mode = "corrected")
  project
}

pdc_check_project_settings <- function(s) {
  number <- function(x, lower = -Inf, upper = Inf) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= lower && x <= upper
  whole <- function(x, lower, upper) number(x, lower, upper) && x == round(x)
  ok <- number(s$t_cont, 0) && number(s$s_cont, 0) && number(s$percent_area, 0, 100) && number(s$dHSG, 0) &&
    number(s$n, 0) && whole(s$bins, 1, 10000) && whole(s$decimals, -1, 15) && whole(s$geometric_zero, 0, 2) &&
    whole(s$harmonic_zero, 0, 2) && is.logical(s$output_order) && length(s$output_order) == 1L && !is.na(s$output_order)
  if (!ok) {
    pdc_project_error("Invalid project settings: t_cont, s_cont, dHSG, n >= 0; percent_area 0-100; bins 1-10000; decimals -1 (all digits) to 15; geometric_zero and harmonic_zero 0, 1 or 2; output_order TRUE or FALSE.")
  }
  invisible(s)
}

# Index order of the 4.0 output: other indices as given, TAE, custom properties.
pdc_project_index_order <- function(project) {
  tae <- project$indices %in% names(pdc_tae_properties)
  custom <- project$indices %in% names(project$properties) |
    (!project$indices %in% c(pdc_index_catalog()$id) & !tae)
  c(project$indices[!tae & !custom], project$indices[tae], project$indices[custom & !tae])
}

#' @rdname pdc_project
#' @export
pdc_project_descriptors <- function(project, mode = NULL) {
  if (!inherits(project, "pdc_project")) pdc_project_error("`project` must be a pdc_project.")
  mode <- pdc_resolve_mode(if (is.null(mode)) (if (is.null(project$mode)) "corrected" else project$mode) else mode)
  s <- project$settings
  order <- pdc_project_index_order(project)
  copies <- vapply(order, function(index) if (index %in% pdc_contact_indices) length(project$weights[[index]]) else 1L, 1L)
  base <- rep(order, copies)
  indices <- unlist(lapply(order, function(index) {
    if (index %in% pdc_contact_indices) paste0(index, "(", project$weights[[index]], ")") else index
  }), use.names = FALSE)
  groups <- ifelse(project$groups %in% c("INT", "SUP"), paste0(project$groups, pdc_java_double(s$percent_area)),
                   project$groups)
  invariants <- ifelse(project$invariants %in% c("MI", "SI", "TI"), paste0(project$invariants, s$bins),
                       project$invariants)
  grid <- expand.grid(invariant = seq_along(invariants), group = seq_along(groups), index = seq_along(indices))
  if (!s$output_order) grid <- grid[order(grid$group, grid$index, grid$invariant), ]
  tags <- paste(indices[grid$index], project$modifier, groups[grid$group], invariants[grid$invariant], sep = "_")
  if (mode == "legacy" && project$modifier == "NO") {
    # D022: combinations ProtDCal 4.0 leaves out of a project's output.
    restricted <- c(names(pdc_legacy_properties), "Gs(U)")
    residue <- project$groups[grid$group] %in% pdc_aa3
    gaps <- base[grid$index] == "Gw(U)" &
      project$groups[grid$group] %in% pdc_fasta_unavailable_index_group$group
    drop <- (base[grid$index] %in% restricted & residue & !project$invariants[grid$invariant] %in% c("N1", "N2", "N3")) | gaps
    tags <- tags[!drop]
  }
  pdc_parse_descriptors(tags, names(project$properties), names(project$custom_groups))
  c(tags, project$functions)
}

#' @rdname pdc_project
#' @export
pdc_project_summary <- function(project, mode = NULL) {
  tags <- pdc_project_descriptors(project, mode)
  parsed <- pdc_parse_descriptors(setdiff(tags, project$functions), names(project$properties), names(project$custom_groups))
  result <- list(descriptors = length(tags), indices = length(unique(parsed$index)),
                 weighted = sum(!is.na(unique(parsed[c("index", "weight")])$weight)),
                 groups = length(project$groups), invariants = length(project$invariants),
                 functions = length(project$functions), modifier = project$modifier,
                 structure = any(parsed$structure) || length(project$functions) > 0L,
                 families = table(parsed$family[!duplicated(parsed$index)]))
  class(result) <- c("pdc_project_summary", "list")
  result
}

#' @export
print.pdc_project_summary <- function(x, ...) {
  cat(sprintf("ProtDCal project: %d descriptors (%d indices%s x %d groups x %d invariants, modifier %s%s)\n",
              x$descriptors, x$indices, if (x$weighted) sprintf(", %d weighted", x$weighted) else "", x$groups,
              x$invariants, x$modifier, if (x$functions) sprintf(", plus %d functions", x$functions) else ""))
  cat(sprintf("Needs structures (PDB): %s\n", if (x$structure) "yes" else "no"))
  cat("Index families:", paste(sprintf("%s %d", names(x$families), as.vector(x$families)), collapse = ", "), "\n")
  invisible(x)
}

#' @export
print.pdc_project <- function(x, ...) {
  print(pdc_project_summary(x))
  invisible(x)
}

# ---- Reading -------------------------------------------------------------

pdc_project_known_headers <- c("directory", "indices", "user-defined", "cdk", "cdk indices", "functions", "groups",
                               "invariants", "parameters", "options", "modifier", "engine")

# Splits a file into sections: header lines end with ":"; values may be on one
# comma-separated line (4.0) or on several lines (annotated). Comments start
# with "#"; blank lines are ignored.
pdc_project_sections <- function(lines, path) {
  lines <- sub("^\ufeff", "", lines)
  lines <- trimws(sub("#.*$", "", lines))
  lines <- lines[nzchar(lines)]
  header <- grepl(":$", lines) & !grepl("=", lines)
  if (!length(lines) || !header[[1L]]) pdc_project_error("A project must start with a section header such as `indices:`.", path = path)
  id <- cumsum(header)
  names <- sub(":$", "", lines[header])
  names <- sub("^(parameters|options)\\(.*\\)$", "\\1", names)
  sections <- lapply(split(lines[!header], factor(id[!header], levels = seq_along(names))), function(v) v)
  names(sections) <- names
  if (anyDuplicated(names)) pdc_project_error(sprintf("Duplicate project sections: %s.", paste(unique(names[duplicated(names)]), collapse = ", ")), path = path)
  sections
}

pdc_project_items <- function(values) {
  items <- trimws(unlist(strsplit(values, ",", fixed = TRUE)))
  items[nzchar(items)]
}

# Parameters and options: 4.0 positional values, or `name = value` lines.
pdc_project_keyed <- function(values, positional, section, path) {
  if (!length(values)) return(list())
  if (any(grepl("=", values))) {
    pairs <- strsplit(pdc_project_items(values), "=", fixed = TRUE)
    if (any(lengths(pairs) != 2L)) pdc_project_error(sprintf("Lines of `%s` must have the form name = value.", section), path = path)
    keys <- trimws(vapply(pairs, `[`, "", 1L))
    bad <- setdiff(keys, positional)
    if (length(bad)) pdc_project_error(sprintf("Unknown names in `%s`: %s (allowed: %s).", section, paste(bad, collapse = ", "),
                                               paste(positional, collapse = ", ")), path = path)
    return(stats::setNames(as.list(trimws(vapply(pairs, `[`, "", 2L))), keys))
  }
  items <- pdc_project_items(values)
  if (length(items) != length(positional)) {
    pdc_project_error(sprintf("`%s` needs %d values (%s).", section, length(positional), paste(positional, collapse = ", ")), path = path)
  }
  stats::setNames(as.list(items), positional)
}

pdc_project_number <- function(text, name, path) {
  value <- suppressWarnings(as.numeric(text))
  if (length(value) != 1L || is.na(value)) pdc_project_error(sprintf("`%s` must be a number, not `%s`.", name, text), path = path)
  value
}

pdc_project_flag <- function(text, name, path) {
  value <- tolower(text)
  if (value %in% c("true", "1")) return(TRUE)
  if (value %in% c("false", "0")) return(FALSE)
  pdc_project_error(sprintf("`%s` must be true or false.", name), path = path)
}

# Annotated custom property: `A = 1.2, R = ...` or 20 values in ALA..VAL order.
pdc_project_property_values <- function(values, name, path) {
  items <- pdc_project_items(values)
  if (all(grepl("=", items))) {
    pairs <- strsplit(items, "=", fixed = TRUE)
    out <- stats::setNames(vapply(pairs, function(p) pdc_project_number(trimws(p[2L]), name, path), 0),
                           trimws(vapply(pairs, `[`, "", 1L)))
  } else {
    out <- stats::setNames(vapply(items, pdc_project_number, 0, name = name, path = path), pdc_aa1[seq_along(items)])
  }
  out
}

pdc_project_group_ranges <- function(values, name, path) {
  items <- pdc_project_items(values)
  parts <- strsplit(items, "-", fixed = TRUE)
  ranges <- t(vapply(parts, function(p) {
    p <- as.numeric(trimws(p))
    if (length(p) == 1L) p <- c(p, p)
    if (length(p) != 2L || anyNA(p)) pdc_project_error(sprintf("Ranges of group `%s` must look like 3-10.", name), path = path)
    p
  }, numeric(2)))
  ranges
}

#' @rdname pdc_project
#' @export
pdc_project_read <- function(path, properties = list(), custom_groups = list()) {
  pdc_require_scalar_character(path, "path")
  if (!file.exists(path) || dir.exists(path)) pdc_abort(sprintf("Project file does not exist: %s", path), class = "protdcal_file_error", path = path)
  sections <- pdc_project_sections(readLines(path, warn = FALSE, encoding = "UTF-8"), path)
  get <- function(name) if (is.null(sections[[name]])) character() else sections[[name]]
  property_sections <- grep("^property ", names(sections), value = TRUE)
  group_sections <- grep("^group ", names(sections), value = TRUE)
  weight_sections <- grep("^w[A-Za-z0-9]+$", names(sections), value = TRUE)
  unknown <- setdiff(names(sections), c(pdc_project_known_headers, property_sections, group_sections, weight_sections))
  if (length(unknown)) pdc_project_error(sprintf("Unknown project sections: %s.", paste(unknown, collapse = ", ")), path = path)
  settings <- pdc_project_default_settings()
  params <- pdc_project_keyed(get("parameters"), c("t_cont", "s_cont", "percent_area", "dHSG", "n", "bins", "K", "SubG"), "parameters", path)
  for (name in intersect(names(params), names(settings))) settings[[name]] <- pdc_project_number(params[[name]], name, path)
  input <- "fasta"
  modifier <- "NO"
  options <- get("options")
  if (length(options) && !any(grepl("=", options))) {
    # ProtDCal 4.0: six positional fields.
    o <- pdc_project_keyed(options, c("decimals", "field2", "field3", "windexID", "datasetType", "outputOrder"), "options", path)
    settings$decimals <- pdc_project_number(o$decimals, "decimals", path)
    # D002: despite the header, field 2 drives the geometric and field 3 the harmonic mean.
    settings$geometric_zero <- pdc_project_number(o$field2, "options field 2", path)
    settings$harmonic_zero <- pdc_project_number(o$field3, "options field 3", path)
    windex <- pdc_project_number(o$windexID, "windexID", path)
    if (!windex %in% pdc_modifier_windex) pdc_project_error("`windexID` must be -1 to 4.", path = path)
    code <- names(pdc_modifier_windex)[match(windex, pdc_modifier_windex)]
    k <- if (is.null(params$K)) 5 else pdc_project_number(params$K, "K", path)
    m <- if (is.null(params$SubG)) 3 else pdc_project_number(params$SubG, "SubG", path)
    modifier <- switch(code, AC = , GR = paste0(code, k), KH = paste0(code, m), code)
    # D014: only `pdb` switches the 4.0 engine to structures.
    input <- if (tolower(o$datasetType) == "pdb") "pdb" else "fasta"
    settings$output_order <- pdc_project_flag(o$outputOrder, "outputOrder", path)
  } else if (length(options)) {
    o <- pdc_project_keyed(options, c("decimals", "geometric_zero", "harmonic_zero", "input", "output_order"), "options", path)
    for (name in intersect(names(o), c("decimals", "geometric_zero", "harmonic_zero"))) settings[[name]] <- pdc_project_number(o[[name]], name, path)
    if (!is.null(o$input)) input <- tolower(o$input)
    if (!is.null(o$output_order)) settings$output_order <- pdc_project_flag(o$output_order, "output_order", path)
  }
  if (length(get("modifier"))) {
    modifier <- pdc_project_items(get("modifier"))
    if (length(modifier) != 1L) pdc_project_error("A project has exactly one modifier.", path = path)
  }
  for (name in c("bins", "decimals", "geometric_zero", "harmonic_zero")) settings[[name]] <- as.integer(settings[[name]])
  mode <- if (length(get("engine"))) pdc_project_keyed(get("engine"), "mode", "engine", path)$mode else NULL
  file_properties <- stats::setNames(lapply(property_sections, function(s) pdc_project_property_values(sections[[s]], s, path)),
                                     sub("^property ", "", property_sections))
  file_groups <- stats::setNames(lapply(group_sections, function(s) pdc_project_group_ranges(sections[[s]], s, path)),
                                 sub("^group ", "", group_sections))
  # Values given as arguments complete a 4.0 file, which lists custom names only.
  properties <- c(file_properties, properties[setdiff(names(properties), names(file_properties))])
  custom_groups <- c(file_groups, custom_groups[setdiff(names(custom_groups), names(file_groups))])
  # TAE come from `cdk:` (4.0) or `cdk indices:` (help, D031); the R engine reads both.
  indices <- c(pdc_project_items(get("indices")), pdc_project_items(get("cdk")), pdc_project_items(get("cdk indices")),
               pdc_project_items(get("user-defined")))
  if (!length(indices)) pdc_project_error("The project selects no indices.", path = path)
  weights <- lapply(stats::setNames(weight_sections, weight_sections), function(s) pdc_project_items(sections[[s]]))
  directory <- if (length(get("directory"))) get("directory")[[1L]] else "input"
  project <- pdc_project(indices = indices, groups = pdc_project_items(get("groups")), invariants = pdc_project_items(get("invariants")),
                         modifier = modifier, weights = weights, functions = pdc_project_items(get("functions")),
                         properties = properties, custom_groups = custom_groups, settings = settings, input = input,
                         directory = directory, mode = mode)
  project$path <- normalizePath(path, winslash = "/")
  project
}

# ---- Writing -------------------------------------------------------------

pdc_project_number_text <- function(x) {
  if (x == round(x) && abs(x) < 1e15) sprintf("%.1f", x) else pdc_number_text(x)
}

pdc_project_strict_lines <- function(project) {
  s <- project$settings
  csv <- function(x) paste0(paste(x, collapse = ","), ",")
  order <- pdc_project_index_order(project)
  tae <- order[order %in% names(pdc_tae_properties)]
  custom <- order[order %in% names(project$properties) | !order %in% pdc_index_catalog()$id]
  main <- setdiff(order, c(tae, custom))
  modifier <- sub("[0-9]+$", "", project$modifier)
  parameter <- suppressWarnings(as.integer(sub("^[A-Z]+", "", project$modifier)))
  k <- if (modifier %in% c("AC", "GR")) parameter else 5L
  m <- if (modifier == "KH") parameter else 3L
  if (!length(main)) {
    pdc_project_error("ProtDCal 4.0 needs at least one built-in index in `indices:`; TAE and custom properties alone are not accepted.")
  }
  c("directory:", project$directory,
    "indices:", csv(main),
    unlist(lapply(names(project$weights), function(index) c(paste0(index, ":"), csv(project$weights[[index]])))),
    if (length(custom)) c("user-defined:", csv(custom)),
    if (length(tae)) c("cdk:", csv(tae)),
    if (length(project$functions)) c("functions:", csv(project$functions)),
    "groups:", csv(project$groups),
    "invariants:", csv(project$invariants),
    pdc_project_params_header,
    paste(c(vapply(c(s$t_cont, s$s_cont, s$percent_area, s$dHSG, s$n), pdc_project_number_text, ""), s$bins, k, m), collapse = ","),
    pdc_project_options_header,
    # D002: field 2 drives the geometric mean, field 3 the harmonic mean.
    paste(c(s$decimals, s$geometric_zero, s$harmonic_zero, pdc_modifier_windex[[modifier]], project$input,
            if (s$output_order) "true" else "false"), collapse = ","))
}

pdc_project_annotated_lines <- function(project, describe = TRUE) {
  s <- project$settings
  catalog <- pdc_index_catalog()
  note <- function(ids, text) {
    if (!describe) return(ids)
    width <- max(nchar(ids), 12L)
    text <- rep_len(text, length(ids))
    ifelse(is.na(text) | !nzchar(text), ids, sprintf("%-*s # %s", width, ids, text))
  }
  index_lines <- unlist(lapply(pdc_project_index_order(project), function(index) {
    if (index %in% pdc_contact_indices) {
      return(note(paste0(index, "(", project$weights[[index]], ")"), catalog$description[match(index, catalog$id)]))
    }
    desc <- catalog$description[match(index, catalog$id)]
    if (index %in% names(project$properties)) desc <- "custom property (section `property` below)"
    note(index, desc)
  }), use.names = FALSE)
  groups <- pdc_catalog_r("group")
  invariants <- pdc_catalog_r("invariant")
  gdesc <- groups$description[match(project$groups, groups$id)]
  gdesc[project$groups %in% names(project$custom_groups)] <- "custom group (section `group` below)"
  lines <- c(
    "# ProtDCal project, annotated dialect of the protdcal R package.",
    "# Read with pdc_project_read(); write the strict ProtDCal 4.0 file with",
    "# pdc_project_write(project, path, dialect = \"protdcal4\").",
    "",
    if (!is.null(project$mode)) c("engine:", sprintf("  mode = %s", project$mode), ""),
    "directory:", paste0("  ", project$directory), "",
    "indices:", paste0("  ", index_lines), "",
    "groups:", paste0("  ", note(project$groups, gdesc)), "",
    "invariants:", paste0("  ", note(project$invariants, invariants$description[match(project$invariants, invariants$id)])), "",
    "modifier:", paste0("  ", project$modifier), "",
    if (length(project$functions)) c("functions:", paste0("  ", project$functions), ""),
    "parameters:",
    sprintf("  t_cont = %s", pdc_number_text(s$t_cont)), sprintf("  s_cont = %s", pdc_number_text(s$s_cont)),
    sprintf("  percent_area = %s", pdc_number_text(s$percent_area)), sprintf("  dHSG = %s", pdc_number_text(s$dHSG)),
    sprintf("  n = %s", pdc_number_text(s$n)), sprintf("  bins = %d", s$bins), "",
    "options:",
    sprintf("  decimals = %d", s$decimals), sprintf("  geometric_zero = %d", s$geometric_zero),
    sprintf("  harmonic_zero = %d", s$harmonic_zero), sprintf("  input = %s", project$input),
    sprintf("  output_order = %s", if (s$output_order) "true" else "false"))
  for (name in names(project$properties)) {
    v <- project$properties[[name]]
    lines <- c(lines, "", sprintf("property %s:", name), paste0("  ", names(v), " = ", pdc_number_text(unname(v))))
  }
  for (name in names(project$custom_groups)) {
    r <- project$custom_groups[[name]]
    lines <- c(lines, "", sprintf("group %s:", name), paste0("  ", r[, 1L], "-", r[, 2L]))
  }
  lines
}

#' @rdname pdc_project
#' @export
pdc_project_write <- function(project, path, dialect = c("protdcal4", "annotated")) {
  if (!inherits(project, "pdc_project")) pdc_project_error("`project` must be a pdc_project.")
  dialect <- match.arg(dialect)
  pdc_require_scalar_character(path, "path")
  if (!dir.exists(dirname(path))) pdc_abort("Destination directory does not exist.", class = "protdcal_file_error", path = path)
  lines <- if (dialect == "protdcal4") pdc_project_strict_lines(project) else pdc_project_annotated_lines(project)
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeLines(enc2utf8(lines), con, sep = "\n", useBytes = TRUE)
  invisible(path)
}

# ---- Template --------------------------------------------------------------

#' @rdname pdc_project
#' @export
pdc_project_template <- function(path = NULL, input = c("fasta", "pdb"), tae = TRUE) {
  input <- match.arg(input)
  catalog <- pdc_index_catalog()
  keep <- if (input == "fasta") !catalog$structure else rep(TRUE, nrow(catalog))
  if (!tae) keep <- keep & catalog$family != "tae"
  groups <- pdc_catalog_r("group")
  groups <- groups$id[if (input == "fasta") !groups$structure else rep(TRUE, nrow(groups))]
  project <- pdc_project(indices = catalog$id[keep], groups = groups, invariants = pdc_catalog_r("invariant")$id,
                         functions = if (input == "pdb") pdc_project_functions else character(), input = input)
  weights <- setdiff(pdc_contact_weights(), "None")
  guide <- c(
    "# ===========================================================================",
    "# Comprehensive ProtDCal project template",
    "# ===========================================================================",
    "# Every descriptor available for this input type is selected. Make your",
    "# selection by deleting lines or commenting them out with '#'.",
    "#",
    "# Guidelines",
    "# * One item per line; anything after '#' is a comment; blank lines are ignored.",
    "# * The descriptors are all combinations index x group x invariant, with the",
    "#   one modifier of the project. Check the count before running:",
    "#     pdc_project_summary(pdc_project_read(\"this_file.proj\"))",
    "# * Indices: built-in properties, TAE properties (Breneman), thermodynamic and",
    "#   topographic indices. Contact indices (names starting with w) take a weight",
    "#   in parentheses: None (unweighted) or a residue property:",
    paste0("#     ", strwrap(paste(weights, collapse = " "), 70)),
    "#   Repeat a contact index to use several weights, e.g. wNc(None) and wNc(HP).",
    "# * Modifier: NO (none), AC<k> or GR<k> (autocorrelation or gravitational at",
    "#   distance k), KH<m> (Kier-Hall subgraphs up to m residues), IB",
    "#   (Ivanciuc-Balaban) or ES (electrotopological state). One per project.",
    "# * Information invariants MI, SI, TI use `bins` bins; groups INT and SUP use",
    "#   the surface percentage `percent_area`.",
    "# * Custom properties: add a section `property NAME:` with the 20 values",
    "#   (A = 1.0, R = 2.0, ...) and list NAME under indices. Custom groups: add",
    "#   `group NAME:` with ranges of positions (3-10, 25-40) and list NAME under groups.",
    "# * engine: mode = corrected (default) or legacy (reproduces ProtDCal 4.0).",
    "#   Only the R engine reads this section; the strict 4.0 file omits it.",
    "# * Small changes in many lines: build the project in R with pdc_project()",
    "#   instead, then write it with pdc_project_write().",
    "# ===========================================================================",
    "")
  lines <- c(guide, "engine:", "  mode = corrected", "", pdc_project_annotated_lines(project)[-(1:4)])
  if (is.null(path)) return(lines)
  pdc_require_scalar_character(path, "path")
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeLines(lines, con, sep = "\n", useBytes = TRUE)
  invisible(path)
}

# ---- IDL -------------------------------------------------------------------

#' @rdname pdc_project
#' @export
pdc_idl_read <- function(path, properties = character(), groups = character()) {
  pdc_require_scalar_character(path, "path")
  if (!file.exists(path) || dir.exists(path)) pdc_abort(sprintf("IDL file does not exist: %s", path), class = "protdcal_file_error", path = path)
  lines <- sub("^\ufeff", "", readLines(path, warn = FALSE, encoding = "UTF-8"))
  tags <- trimws(sub("#.*$", "", lines))
  tags <- tags[nzchar(tags)]
  if (!length(tags)) pdc_project_error("The IDL file contains no descriptor.", path = path)
  if (anyDuplicated(tags)) pdc_abort("IDL descriptor tags must be unique.", class = "protdcal_duplicate_descriptor",
                                     tags = unique(tags[duplicated(tags)]))
  pdc_parse_descriptors(tags, properties, groups)
  tags
}

#' @rdname pdc_project
#' @export
pdc_idl_write <- function(tags, path) {
  pdc_require_scalar_character(path, "path")
  if (!is.character(tags) || !length(tags) || anyNA(tags) || anyDuplicated(tags)) {
    pdc_project_error("`tags` must be unique descriptor tags.")
  }
  shaped <- grepl("^[^_[:space:]]+(_[^_[:space:]]+){3}$", tags)
  if (!all(shaped)) pdc_project_error(sprintf("Not a descriptor tag: %s.", tags[!shaped][[1L]]))
  if (!dir.exists(dirname(path))) pdc_abort("Destination directory does not exist.", class = "protdcal_file_error", path = path)
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeLines(tags, con, sep = "\n", useBytes = TRUE)
  invisible(path)
}

#' @rdname pdc_project
#' @export
pdc_project_to_idl <- function(project, path, mode = NULL) {
  tags <- setdiff(pdc_project_descriptors(project, mode), project$functions)
  if (length(project$functions)) {
    warning("Functions are not descriptor tags and are left out of the IDL file.", call. = FALSE)
  }
  pdc_idl_write(tags, path)
}
