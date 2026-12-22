# Calculation driver of the R engine.

pdc_custom_name_ok <- function(x) grepl("^[A-Za-z][A-Za-z0-9]{0,31}\\z", x, perl = TRUE)

pdc_check_custom_properties <- function(properties, mode) {
  if (!is.list(properties) || (length(properties) && is.null(names(properties)))) {
    pdc_abort("`properties` must be a named list of residue values.", class = "protdcal_invalid_resource")
  }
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
    if (mode == "legacy" && any(value == -9999)) {
      # ProtDCal 4.0 leaves such residues out of sums (D026); not reproduced.
      pdc_abort(sprintf("Custom property `%s` contains -9999, which legacy mode cannot reproduce (D026).", name),
                class = "protdcal_invalid_resource")
    }
    out[[name]] <- stats::setNames(as.double(value), key)[pdc_aa1]
  }
  out
}

pdc_check_custom_groups <- function(groups) {
  if (!is.list(groups) || (length(groups) && is.null(names(groups)))) {
    pdc_abort("`groups` must be a named list of position ranges.", class = "protdcal_invalid_resource")
  }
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

# Calculation context: mode, corrections and settings shared by all proteins.
pdc_context <- function(mode, corrections, properties, groups, settings) {
  mode <- pdc_resolve_mode(mode)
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
  c(list(mode = mode, fix = pdc_resolve_corrections(mode, corrections),
         properties = pdc_check_custom_properties(properties, mode), groups = pdc_check_custom_groups(groups)),
    lapply(defaults, unlist))
}

pdc_default_settings <- function() {
  list(geometric_zero = 0L, harmonic_zero = 0L, t_cont = 4, s_cont = 8, percent_area = 5, dHSG = 9.4, n = 3)
}

# Compile tags into the unique columns, groups and invariants they need.
pdc_compile_request <- function(tags, ctx) {
  if (anyDuplicated(tags)) {
    pdc_abort("Descriptor tags must be unique.", class = "protdcal_duplicate_descriptor", tags = unique(tags[duplicated(tags)]))
  }
  parsed <- pdc_parse_descriptors(tags, names(ctx$properties), names(ctx$groups))
  base_key <- paste(parsed$index, ifelse(is.na(parsed$weight), "", parsed$weight), sep = "|")
  column_key <- paste(base_key, parsed$modifier, ifelse(is.na(parsed$modifier_parameter), "", parsed$modifier_parameter), sep = "|")
  group_key <- paste(parsed$group, ifelse(is.na(parsed$group_parameter), "", parsed$group_parameter), sep = "|")
  spec_key <- paste(parsed$invariant, ifelse(is.na(parsed$bins), "", parsed$bins), sep = "|")
  bases <- parsed[!duplicated(base_key), c("index", "weight", "family"), drop = FALSE]
  bases$key <- base_key[!duplicated(base_key)]
  columns <- parsed[!duplicated(column_key), c("modifier", "modifier_parameter"), drop = FALSE]
  columns$base <- match(base_key[!duplicated(column_key)], bases$key)
  columns$key <- column_key[!duplicated(column_key)]
  groups <- parsed[!duplicated(group_key), c("group", "group_parameter"), drop = FALSE]
  groups$key <- group_key[!duplicated(group_key)]
  specs <- parsed[!duplicated(spec_key), c("invariant", "bins"), drop = FALSE]
  specs$key <- spec_key[!duplicated(spec_key)]
  list(tags = tags, parsed = parsed, bases = bases, columns = columns, groups = groups, specs = specs,
       column = match(column_key, columns$key), group = match(group_key, groups$key), spec = match(spec_key, specs$key),
       structure = any(parsed$structure), legacy_order = !ctx$fix[["D017"]] && "K" %in% parsed$invariant)
}

# All descriptors of one protein, as a numeric vector in request order.
pdc_evaluate_protein <- function(protein, req, ctx) {
  if (req$structure && is.null(protein$structure)) {
    pdc_abort(sprintf("Protein `%s` has no structure, but structure descriptors or groups were requested.", protein$id),
              class = "protdcal_input_error", id = protein$id)
  }
  if (pdc_chain_doubled(protein, ctx)) protein <- pdc_double_protein(protein)
  protein$cache <- new.env(parent = emptyenv())
  n <- length(protein$residues)
  base <- matrix(NA_real_, n, nrow(req$bases))
  for (b in seq_len(nrow(req$bases))) {
    base[, b] <- pdc_index_values(protein, req$bases$index[[b]], req$bases$weight[[b]], req$bases$family[[b]], ctx)
  }
  values <- matrix(NA_real_, n, nrow(req$columns))
  modifier_key <- paste(req$columns$modifier, req$columns$modifier_parameter)
  for (key in unique(modifier_key)) {
    cols <- which(modifier_key == key)
    first <- cols[[1L]]
    # A doubled protein (D032) is modified copy by copy, as in ProtDCal 4.0.
    blocks <- if (is.null(protein$structure$residue_count)) list(seq_len(n)) else split(seq_len(n), rep(1:2, each = n / 2))
    for (rows in blocks) {
      values[rows, cols] <- pdc_apply_modifier(base[rows, req$columns$base[cols], drop = FALSE], req$columns$modifier[[first]],
                                               req$columns$modifier_parameter[[first]], ctx)
    }
  }
  out <- rep(NA_real_, length(req$tags))
  for (g in seq_len(nrow(req$groups))) {
    wanted <- which(req$group == g)
    rows <- pdc_group_rows(protein, req$groups$group[[g]], req$groups$group_parameter[[g]], ctx, req$legacy_order)
    cols <- unique(req$column[wanted])
    specs <- unique(req$spec[wanted])
    result <- pdc_aggregate(values[rows, cols, drop = FALSE], req$specs[specs, , drop = FALSE], ctx)
    out[wanted] <- result[cbind(match(req$spec[wanted], specs), match(req$column[wanted], cols))]
  }
  out <- c(out, pdc_protein_functions(protein, req$functions, ctx))
  out[!is.finite(out)] <- NA_real_
  out
}

pdc_evaluate_chunk <- function(proteins, req, ctx) {
  rows <- lapply(proteins, pdc_evaluate_protein, req = req, ctx = ctx)
  matrix(unlist(rows, use.names = FALSE), ncol = length(req$tags) + length(req$functions), byrow = TRUE)
}

# Contiguous chunks of similar total length, in input order.
pdc_chunks <- function(proteins, count) {
  sizes <- vapply(proteins, function(p) length(p$residues), numeric(1))
  count <- max(1L, min(count, length(proteins)))
  breaks <- cumsum(sizes) / sum(sizes)
  index <- pmin(count, floor(breaks * count - 1e-9) + 1L)
  unname(split(seq_along(proteins), index))
}

pdc_parallel_map <- function(chunks, proteins, req, ctx, workers, cluster) {
  run <- function(chunk) pdc_evaluate_chunk(proteins[chunk], req, ctx)
  if (is.null(cluster) && workers <= 1L) return(lapply(chunks, run))
  own <- is.null(cluster)
  if (own) {
    cluster <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
  }
  path <- getNamespaceInfo("protdcal", "path")
  dev <- isNamespaceLoaded("pkgload") && pkgload::is_dev_package("protdcal")
  # Worker functions get the global environment: a closure over this frame
  # would send every protein with every task.
  setup <- function(path, dev) {
    if (dev) pkgload::load_all(path, quiet = TRUE, export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    else loadNamespace("protdcal")
    NULL
  }
  task <- function(part, req, ctx) utils::getFromNamespace("pdc_evaluate_chunk", "protdcal")(part, req, ctx)
  environment(setup) <- environment(task) <- globalenv()
  parallel::clusterCall(cluster, setup, path, dev)
  parallel::clusterApply(cluster, lapply(chunks, function(chunk) proteins[chunk]), task, req = req, ctx = ctx)
}

#' Calculate ProtDCal descriptors with the R engine
#'
#' Calculates protein descriptors without Java. Every descriptor tag has the
#' form `INDEX_MODIFIER_GROUP_INVARIANT` of ProtDCal (see
#' [pdc_parse_descriptors()] and [pdc_catalog_r()]); a project gives the
#' combinations of indices, groups and invariants to calculate.
#'
#' `mode = "corrected"` (the default) corrects the confirmed errors of
#' ProtDCal 4.0: the GLN/GLU values of `IP`, `Pa`, `Pb` and `Z1`-`Z3`, the
#' skewness `S` and the kurtosis `K` (now the standard sample statistics G1
#' and G2), and integer overflow. `mode = "legacy"` reproduces ProtDCal 4.0,
#' errors included; undefined results are then -9999 as in its output files.
#' See [pdc_corrections()].
#'
#' @param x Sequences (named character vector), FASTA or PDB files, a
#'   directory, or proteins from [pdc_read_pdb()].
#' @param descriptors Character vector of descriptor tags, or `NULL` when a
#'   project is given.
#' @param project A project from [pdc_project()] or [pdc_project_read()], or
#'   the path of a `.proj` file. Its settings are used unless `settings`
#'   overrides them.
#' @param mode `"corrected"` or `"legacy"`.
#' @param corrections Named logical vector to switch single corrections on or
#'   off (see [pdc_corrections()]).
#' @param properties Named list of custom residue properties: 20 values each,
#'   named by one- or three-letter residue codes.
#' @param groups Named list of custom groups: two-column matrices of position
#'   ranges (from, to).
#' @param settings Named list of calculation settings: `geometric_zero`,
#'   `harmonic_zero` (0, 1 or 2), and the structure parameters `t_cont`,
#'   `s_cont`, `percent_area`, `dHSG` and `n`.
#' @param workers Number of parallel worker processes; each calculates all
#'   descriptors of its share of the proteins.
#' @param cluster Optional cluster from [parallel::makeCluster()]; overrides
#'   `workers`.
#' @return A data frame with the protein identifier in column `id` and one
#'   column per descriptor, in the requested order. Attributes record the mode
#'   and the corrections applied.
#' @export
pdc_calculate <- function(x, descriptors = NULL, project = NULL, mode = "corrected", corrections = NULL,
                          properties = list(), groups = list(), settings = list(), workers = 1L, cluster = NULL) {
  if (is.null(descriptors) == is.null(project)) {
    pdc_abort("Give either `descriptors` or `project`.", class = "protdcal_invalid_argument")
  }
  if (!is.null(project)) {
    if (is.character(project)) project <- pdc_project_read(project, properties = properties, custom_groups = groups)
    # A project read by the JAR wrapper's reader is read again by the R engine's.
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
    if (missing(mode) && !is.null(project$mode)) mode <- project$mode
    descriptors <- setdiff(pdc_project_descriptors(project, mode), project$functions)
  }
  if (!is.numeric(workers) || length(workers) != 1L || is.na(workers) || workers < 1) {
    pdc_abort("`workers` must be a positive whole number.", class = "protdcal_invalid_argument", argument = "workers")
  }
  ctx <- pdc_context(mode, corrections, properties, groups, settings)
  req <- pdc_compile_request(descriptors, ctx)
  # Project functions are protein-level columns after the descriptors, in the
  # order of ProtDCal 4.0; they need a structure (NA, or -9999, for sequences).
  req$functions <- if (is.null(project)) character() else as.character(project$functions)
  if (ctx$mode == "legacy" && any(req$functions %in% pdc_functions_unreproduced)) {
    pdc_warn(sprintf("The R engine cannot reproduce the ProtDCal 4.0 values of %s; legacy mode gives -9999 (see D049 in ENGINE_DISCREPANCIES.md).",
                     paste(intersect(req$functions, pdc_functions_unreproduced), collapse = ", ")),
             class = "protdcal_function_unavailable")
  }
  proteins <- pdc_as_proteins(x)
  count <- if (is.null(cluster)) as.integer(workers) else length(cluster)
  chunks <- pdc_chunks(proteins, if (count > 1L) 4L * count else 1L)
  parts <- pdc_parallel_map(chunks, proteins, req, ctx, as.integer(workers), cluster)
  values <- do.call(rbind, parts)
  values <- values[order(unlist(chunks)), , drop = FALSE]
  if (!ctx$fix[["D026"]]) values[is.na(values)] <- -9999
  result <- data.frame(id = names(proteins), stringsAsFactors = FALSE)
  result <- cbind(result, as.data.frame(values, stringsAsFactors = FALSE))
  names(result) <- c("id", req$tags, req$functions)
  rownames(result) <- NULL
  attr(result, "mode") <- ctx$mode
  attr(result, "corrections") <- ctx$fix
  result
}
