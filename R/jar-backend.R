# The JAR engine as a plugin of the shared front end (R/core-engine.R).
#
# The adapter only translates: the request of the shared front end becomes a
# plan of the JAR wrapper (R/jar-plan.R), which is executed and verified by the
# wrapper's own code (R/jar-workspace.R, R/jar-run.R). The wrapper's rules are
# kept whole: its fail-closed allowlist of descriptor tags, its validation of
# resources, its fingerprint of the JAR and of Java, and its checks of the
# output table. Values are those of ProtDCal 4.5, the same as 4.0, errors
# included; -9999 is
# returned as NA.

# The JAR engine (help: pdc_engine_r). `decimals = -1` asks for unrounded
# values; `tokens = TRUE` keeps the numbers as the JAR printed them.
pdc_engine_jar <- function(jar = NULL, java = NULL, decimals = -1L, timeout = 600L, memory_mb = 1024L, tokens = FALSE) {
  engine <- if (inherits(jar, "protdcal_engine")) jar else pdc_engine(jar)
  if (!is.null(java)) pdc_require_scalar_character(java, "java")
  if (!is.logical(tokens) || length(tokens) != 1L || is.na(tokens)) {
    pdc_abort("`tokens` must be TRUE or FALSE.", class = "protdcal_invalid_argument", argument = "tokens")
  }
  structure(list(jar = engine$jar, java = java, decimals = pdc_plan_integer(decimals, "decimals", -1L, 15L),
                 timeout = pdc_plan_integer(timeout, "timeout", 1L, 604800L),
                 memory_mb = pdc_plan_integer(memory_mb, "memory_mb", 64L, 1048576L), tokens = tokens),
            class = c("pdc_engine_jar", "pdc_engine"))
}

print.pdc_engine_jar <- function(x, ...) {
  cat("<ProtDCal JAR engine: values of ProtDCal 4.5 (the same as 4.0)>\n")
  cat("JAR:", x$jar, "\n")
  invisible(x)
}

# Custom properties of the shared request (one-letter names) in the form of the
# wrapper (three-letter names).
pdc_jar_properties <- function(properties) {
  lapply(properties, function(value) stats::setNames(unname(value[pdc_aa1]), pdc_aa3))
}

pdc_jar_sequences <- function(proteins) {
  vapply(proteins, function(protein) paste(protein$residues, collapse = ""), character(1))
}

pdc_plugin_prepare.pdc_engine_jar <- function(engine, request, proteins) {
  if (length(request$functions)) {
    pdc_engine_error(engine, "The JAR engine does not calculate project functions; use the R engine.")
  }
  structured <- vapply(proteins, function(protein) !is.null(protein$structure), logical(1))
  if (request$structure || any(structured)) {
    pdc_engine_error(engine, "The JAR engine calculates from sequences only; use the R engine for structures.")
  }
  # Everything is checked once, before any work: the engine fingerprint, the
  # resources and the allowlist of tags. The chunks rebuild the same plan with
  # their own sequences.
  job <- list(fingerprint = pdc_fingerprint_engine(pdc_engine(engine$jar), engine$java), tags = request$tags,
              properties = pdc_jar_properties(request$properties), groups = request$groups,
              geometric_zero = request$settings$geometric_zero, harmonic_zero = request$settings$harmonic_zero,
              residues = isTRUE(request$residues))
  pdc_jar_plan(engine, job, pdc_jar_sequences(proteins))
  job
}

pdc_jar_plan <- function(engine, job, sequences) {
  pdc_build_plan(sequences, list(tags = job$tags), job$fingerprint, engine$decimals, job$geometric_zero,
                 job$harmonic_zero, job$properties, job$groups, engine$timeout, engine$memory_mb)
}

pdc_plugin_run.pdc_engine_jar <- function(engine, job, proteins) {
  plan <- pdc_jar_plan(engine, job, pdc_jar_sequences(proteins))
  # The kurtosis warning is given once for the whole calculation (describe).
  result <- withCallingHandlers(pdc_run_plan(plan, sentinel = "na"),
                                protdcal_kurtosis_warning = function(w) invokeRestart("muffleWarning"))
  values <- as.matrix(result$data[, -1L, drop = FALSE])
  dimnames(values) <- NULL
  if (isTRUE(job$residues)) {
    # The engine's residue table: unmodified values, one column INDEX_NO per
    # index (IDL run).
    attr(values, "residues") <- as.matrix(result$residues[, -(1:3), drop = FALSE])
  }
  if (isTRUE(engine$tokens)) attr(values, "tokens") <- unname(result$raw_tokens)
  structure(values, provenance = result$provenance)
}

# Each chunk starts a Java virtual machine: one chunk per worker.
pdc_plugin_chunks.pdc_engine_jar <- function(engine, workers, proteins) workers

# The JAR's values depend on the JAR, the two libraries a command-line run
# loads and the decimals it prints; the libraries of the graphical interface
# may be absent.
pdc_plugin_identity.pdc_engine_jar <- function(engine, job) {
  files <- job$fingerprint$files
  list(engine = "jar", files = files[setdiff(names(files), pdc_jar_gui_libraries)], decimals = engine$decimals)
}

# Each run reserves at most its Java heap.
pdc_plugin_memory.pdc_engine_jar <- function(engine, job) engine$memory_mb

pdc_plugin_describe.pdc_engine_jar <- function(engine, job, runs) {
  pdc_warn_kurtosis(job$tags)
  first <- runs[[1L]]
  list(engine = "jar", package_version = getNamespaceVersion("protdcal")[[1L]], catalog_version = first$catalog_version,
       fingerprint = job$fingerprint, settings = list(decimals = engine$decimals, geometric_zero = job$geometric_zero,
                                                     harmonic_zero = job$harmonic_zero),
       resources = first$resources, limits = first$limits,
       runs = lapply(runs, function(run) run[c("input_sha256", "output_sha256", "residue_sha256", "started",
                                               "elapsed_seconds")]))
}
