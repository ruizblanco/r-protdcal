# The R engine as a plugin of the shared front end (R/core-engine.R): the
# calculation context, the compiled request and the per-protein evaluation.

# The R engine; `corrections` switches open corrections on (help: pdc_engine).
pdc_engine_r <- function(corrections = NULL) {
  structure(list(corrections = pdc_resolve_corrections(corrections)), class = c("pdc_engine_r", "pdc_engine"))
}

print.pdc_engine_r <- function(x, ...) {
  on <- names(x$corrections)[x$corrections]
  cat("<ProtDCal R engine>\n")
  cat("Confirmed errors of ProtDCal 4.0 and 4.5 corrected; open corrections switched on:",
      if (length(on)) paste(on, collapse = ", ") else "none", "\n")
  if (!length(x$corrections)) cat("No correction is open: every decided correction is applied.\n")
  invisible(x)
}

pdc_plugin_prepare.pdc_engine_r <- function(engine, request, proteins) {
  # The request is already validated.
  ctx <- c(list(fix = engine$corrections, properties = request$properties, groups = request$groups), request$settings)
  req <- pdc_compile_request(request$tags, ctx, request$parsed)
  req$functions <- request$functions
  list(req = req, ctx = ctx)
}

pdc_plugin_run.pdc_engine_r <- function(engine, job, proteins) pdc_evaluate_chunk(proteins, job$req, job$ctx)

# Starting a chunk costs nothing; more chunks than workers balance the load.
pdc_plugin_chunks.pdc_engine_r <- function(engine, workers, proteins) if (workers > 1L) 4L * workers else 1L

pdc_plugin_describe.pdc_engine_r <- function(engine, job, runs) {
  list(engine = "r", package_version = getNamespaceVersion("protdcal")[[1L]], corrections = engine$corrections,
       constants = pdc_constants_provenance())
}

# Calculation context: corrections, custom resources and settings shared by
# all proteins.
pdc_context <- function(corrections, properties, groups, settings) {
  c(list(fix = pdc_resolve_corrections(corrections),
         properties = pdc_check_custom_properties(properties), groups = pdc_check_custom_groups(groups)),
    pdc_check_settings(settings))
}

# Compile tags into the unique columns, groups and invariants they need.
pdc_compile_request <- function(tags, ctx, parsed = NULL) {
  if (anyDuplicated(tags)) {
    pdc_abort("Descriptor tags must be unique.", class = "protdcal_duplicate_descriptor", tags = unique(tags[duplicated(tags)]))
  }
  if (is.null(parsed)) parsed <- pdc_parse_descriptors(tags, names(ctx$properties), names(ctx$groups))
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
       structure = any(parsed$structure))
}

# All descriptors of one protein, as a numeric vector in request order.
pdc_evaluate_protein <- function(protein, req, ctx) {
  if (req$structure && is.null(protein$structure)) {
    pdc_abort(sprintf("Protein `%s` has no structure, but structure descriptors or groups were requested.", protein$id),
              class = "protdcal_input_error", id = protein$id)
  }
  protein$cache <- new.env(parent = emptyenv())
  n <- length(protein$residues)
  base <- matrix(NA_real_, n, nrow(req$bases))
  for (b in seq_len(nrow(req$bases))) {
    base[, b] <- pdc_index_values(protein, req$bases$index[[b]], req$bases$weight[[b]], req$bases$family[[b]], ctx)
  }
  values <- matrix(NA_real_, n, nrow(req$columns))
  modifier_key <- paste(req$columns$modifier, req$columns$modifier_parameter)
  chains <- pdc_chain_runs(protein$chain)
  for (key in unique(modifier_key)) {
    cols <- which(modifier_key == key)
    first <- cols[[1L]]
    x <- base[, req$columns$base[cols], drop = FALSE]
    # Each chain separately (D058).
    for (rows in chains) {
      values[rows, cols] <- pdc_apply_modifier(x[rows, , drop = FALSE], req$columns$modifier[[first]],
                                               req$columns$modifier_parameter[[first]], ctx)
    }
  }
  out <- rep(NA_real_, length(req$tags))
  for (g in seq_len(nrow(req$groups))) {
    wanted <- which(req$group == g)
    rows <- pdc_group_rows(protein, req$groups$group[[g]], req$groups$group_parameter[[g]], ctx)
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
