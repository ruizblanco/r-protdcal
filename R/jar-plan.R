# Internal execution plan. A plan holds only validated, typed
# values; every byte the engine reads is generated from it (R/jar-workspace.R).
# Rules come from NATIVE_CONTRACT.md and apply to the characterized JAR only.

pdc_plan_schema <- 1L
pdc_characterized_jars <- "ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c"
pdc_max_bins <- 10000L
# The engine reads custom property values by position, in this order.
pdc_property_order <- c("ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
                        "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL")
# Names the JAR defines beyond the package catalog. A custom property with such
# a name would silently be replaced by the built-in one.
pdc_reserved_names <- paste0("^(molecule|energy|population|voltae|surfarea|wtcd|vs|dg.*|",
                             "(sik|sig|siep|ep|pip|fuk|lapl)(min|max|avg|ia|a?[0-9]+)?)$")

pdc_plan_error <- function(message, class = "protdcal_invalid_plan", ...) {
  pdc_abort(message, class = unique(c(class, "protdcal_invalid_plan")), ...)
}

pdc_plan_integer <- function(value, name, lower, upper) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || value %% 1 != 0 ||
      value < lower || value > upper) {
    pdc_plan_error(sprintf("`%s` must be one whole number from %d to %d.", name, lower, upper), argument = name)
  }
  as.integer(value)
}

pdc_plan_strings <- function(value, name) {
  if (!is.character(value) || !length(value) || anyNA(value) || any(!nzchar(value))) {
    pdc_plan_error(sprintf("`%s` must be a nonempty character vector.", name), argument = name)
  }
  as.vector(value)
}

pdc_plan_sequences <- function(sequences) {
  ids <- names(sequences)
  values <- pdc_plan_strings(sequences, "sequences")
  if (is.null(ids) || anyNA(ids) || any(!grepl("^[!-~]([ -~]*[!-~])?\\z", ids, perl = TRUE, useBytes = TRUE))) {
    pdc_plan_error("Protein identifiers must be nonblank printable ASCII without tabs or padding.",
                   class = "protdcal_invalid_sequences")
  }
  if (anyDuplicated(ids)) {
    # The engine would repeat the first record's numbers for each duplicate.
    pdc_plan_error("Protein identifiers must be unique.", class = "protdcal_invalid_sequences",
                   ids = unique(ids[duplicated(ids)]))
  }
  bad <- !grepl("^[ACDEFGHIKLMNPQRSTVWY]+\\z", values, perl = TRUE, useBytes = TRUE)
  if (any(bad)) {
    pdc_plan_error("Sequences may contain only the 20 standard uppercase residue letters.",
                   class = "protdcal_invalid_sequences", ids = ids[bad])
  }
  stats::setNames(values, ids)
}

pdc_plan_custom_names <- function(resources) {
  names <- unlist(lapply(resources, base::names), use.names = FALSE)
  sizes <- lengths(resources)
  if (length(names) != sum(sizes)) pdc_plan_error("Custom properties and groups must be named.")
  known <- tolower(c(pdc_registry()$id, names))
  if (any(!grepl("^[A-Za-z0-9]{1,32}\\z", names, perl = TRUE)) ||
      # An IDL run takes any index starting with a lowercase w for a weighted 3D
      # contact index and aborts at the first protein.
      any(grepl("^[0-9w]", base::names(resources$properties))) ||
      anyDuplicated(known[known %in% tolower(names)]) || any(grepl(pdc_reserved_names, tolower(names)))) {
    pdc_plan_error(paste("Custom names must be unique, contain only ASCII letters and digits, and differ from",
                         "every built-in name; property names cannot start with a digit or a lowercase w."),
                   class = "protdcal_invalid_resource", names = names)
  }
  invisible(NULL)
}

pdc_plan_property <- function(value) {
  if (!is.numeric(value) || length(value) != 20L || any(!is.finite(value)) ||
      !setequal(names(value), pdc_property_order)) {
    pdc_plan_error("A custom property needs 20 finite values named by three-letter residue code.",
                   class = "protdcal_invalid_resource")
  }
  # The engine drops residues with this value from every calculation.
  if (any(value == -9999)) {
    pdc_plan_error("A custom property cannot contain -9999, the engine's code for an undefined value.",
                   class = "protdcal_invalid_resource")
  }
  value <- value[pdc_property_order]
  stats::setNames(as.double(value), pdc_property_order)
}

pdc_plan_group <- function(value) {
  if (is.data.frame(value)) value <- as.matrix(value)
  if (!is.numeric(value) || !is.matrix(value) || ncol(value) != 2L || nrow(value) < 1L ||
      any(!is.finite(value)) || any(value %% 1 != 0) || any(value < 1) || any(value > 1e6) ||
      any(value[, 1L] > value[, 2L])) {
    pdc_plan_error("A custom group needs a two-column matrix of sequence positions with from <= to.",
                   class = "protdcal_invalid_resource")
  }
  value <- value[order(value[, 1L]), , drop = FALSE]
  if (any(value[-1L, 1L] <= value[-nrow(value), 2L])) {
    pdc_plan_error("The ranges of a custom group must not overlap.", class = "protdcal_invalid_resource")
  }
  matrix(as.integer(value), ncol = 2L, dimnames = list(NULL, c("from", "to")))
}

pdc_plan_resources <- function(properties, groups) {
  if (!is.list(properties) || !is.list(groups) || is.data.frame(properties) || is.data.frame(groups)) {
    pdc_plan_error("`properties` and `groups` must be named lists.", class = "protdcal_invalid_resource")
  }
  resources <- list(properties = properties, groups = groups)
  pdc_plan_custom_names(resources)
  # Rebuild from names and values so that no other attribute is carried along.
  list(properties = stats::setNames(lapply(unname(properties), pdc_plan_property), as.character(names(properties))),
       groups = stats::setNames(lapply(unname(groups), pdc_plan_group), as.character(names(groups))))
}

# Raise the most specific error for a tag that is not on the allowlist.
pdc_refuse_tag <- function(tag) {
  pdc_require_engine_idl_forms(pdc_parse_tag(tag))
  pdc_plan_error("The characterized engine does not calculate this descriptor for sequence input.",
                 class = "protdcal_unsupported_descriptor", tag = tag)
}

# Allowlist check. PCRE patterns end in \z because `$` also matches before a
# final newline. Any tag the engine would drop must be refused before launch:
# a dropped tag also corrupts its neighbours (an undefined index overwrites the
# preceding modifier; a silently dropped tag mislabels later MI/SI/TI columns).
pdc_plan_tags <- function(tags, resources) {
  tags <- pdc_plan_strings(tags, "tags")
  if (anyDuplicated(tags)) {
    pdc_abort("Descriptor tags must be unique.", class = "protdcal_duplicate_descriptor",
              tags = unique(tags[duplicated(tags)]))
  }
  shaped <- pdc_jar_shaped(tags)
  if (!all(shaped)) pdc_refuse_tag(tags[!shaped][[1L]])
  ok <- pdc_jar_accepts(tags, names(resources$properties), names(resources$groups))
  if (!all(ok)) pdc_refuse_tag(tags[!ok][[1L]])
  tags
}

pdc_jar_shaped <- function(tags) grepl("^[!-^`-~]+(_[!-^`-~]+){3}\\z", tags, perl = TRUE, useBytes = TRUE)

# Whether the JAR engine calculates each tag, given the names of the custom
# properties and groups: the allowlist that pdc_plan_tags() enforces.
pdc_jar_accepts <- function(tags, properties = character(), groups = character()) {
  accepted <- logical(length(tags))
  shaped <- pdc_jar_shaped(tags)
  if (!any(shaped)) return(accepted)
  field <- matrix(unlist(strsplit(tags[shaped], "_", fixed = TRUE)), nrow = 4L)
  ids <- pdc_jar_usable_ids
  residue <- field[3L, ] %in% ids("group", "residue")
  builtin <- field[1L, ] %in% ids("index", "sequence")
  plain <- setdiff(ids("invariant", "aggregation"), c("MI", "SI", "TI"))
  binned <- grepl("^(MI|SI|TI)[1-9][0-9]{0,4}\\z", field[4L, ], perl = TRUE)
  binned[binned] <- as.integer(substring(field[4L, binned], 3L)) <= pdc_max_bins
  gaps <- pdc_fasta_unavailable_index_group
  dropped <- builtin & field[2L, ] == "NO" &
    ((residue & field[1L, ] != "W(U)" & !field[4L, ] %in% c("N1", "N2", "N3")) |
       paste(field[1L, ], field[3L, ]) %in% paste(gaps$index, gaps$group))
  accepted[shaped] <- (builtin | field[1L, ] %in% properties) &
    field[2L, ] %in% ids("modifier", c("none", "electrotopological")) &
    (residue | field[3L, ] %in% ids("group", c("property", "whole_protein")) | field[3L, ] %in% groups) &
    (field[4L, ] %in% plain | binned) & !dropped
  accepted
}

# A request is either exact tags (IDL) or one combinatorial project. Returns the
# normalized request and the exact ordered columns it must produce.
pdc_plan_request <- function(request, resources) {
  if (!is.list(request) || is.null(names(request)) || anyDuplicated(names(request))) {
    pdc_plan_error("`request` must be a named list.")
  }
  if (identical(names(request), "tags")) {
    tags <- pdc_plan_tags(request$tags, resources)
    return(list(request = list(tags = tags), descriptors = tags))
  }
  fields <- c("indices", "groups", "invariants", "modifier", "bins")
  if (!setequal(names(request), fields)) {
    pdc_plan_error("`request` must contain either `tags` or indices, groups, invariants, modifier and bins.")
  }
  project <- list(indices = pdc_plan_strings(request$indices, "indices"),
                  groups = pdc_plan_strings(request$groups, "groups"),
                  invariants = pdc_plan_strings(request$invariants, "invariants"),
                  modifier = pdc_plan_strings(request$modifier, "modifier"),
                  bins = pdc_plan_integer(request$bins, "bins", 1L, pdc_max_bins))
  if (length(project$modifier) != 1L) pdc_plan_error("A project uses exactly one modifier.")
  pdc_require_ids(project$invariants, "invariant")
  # The engine lists custom properties after the built-in indices.
  custom <- project$indices %in% names(resources$properties)
  project$indices <- c(project$indices[!custom], project$indices[custom])
  suffix <- ifelse(project$invariants %in% c("MI", "SI", "TI"), project$bins, "")
  grid <- expand.grid(invariant = paste0(project$invariants, suffix), group = project$groups,
                      index = project$indices, stringsAsFactors = FALSE)
  tags <- paste(grid$index, project$modifier, grid$group, grid$invariant, sep = "_")
  list(request = project, descriptors = pdc_plan_tags(tags, resources))
}

pdc_plan_engine <- function(engine) {
  is_sha <- function(x) grepl("^[0-9a-f]{64}\\z", x, perl = TRUE)
  text <- function(x) is.character(x) && !anyNA(x) && is.null(attributes(x))
  if (!is.list(engine) || !identical(names(engine), c("root", "files", "java", "java_sha256", "java_version", "platform")) ||
      !all(vapply(engine, text, logical(1)) | names(engine) == "files") ||
      any(lengths(engine[names(engine) != "files"]) != 1L) || !is_sha(engine$java_sha256) ||
      !is.character(engine$files) || anyNA(engine$files) || !all(is_sha(engine$files)) ||
      is.null(names(engine$files)) || anyDuplicated(names(engine$files)) ||
      any(grepl("(^/|\\\\|:|%|(^|/)\\.\\.?(/|$))", names(engine$files))) ||
      sum(names(engine$files) == "ProtDCal.jar") != 1L) {
    pdc_plan_error("The engine fingerprint is malformed.", class = "protdcal_invalid_engine")
  }
  if (!engine$files[["ProtDCal.jar"]] %in% pdc_characterized_jars) {
    pdc_plan_error("This ProtDCal JAR has not been characterized; its behavior is unknown.",
                   class = "protdcal_uncharacterized_engine", sha256 = engine$files[["ProtDCal.jar"]])
  }
  engine
}

# Fingerprint of everything that is executed. Resource files beside the JAR are
# irrelevant: the engine reads them from the workspace, where they are generated.
pdc_fingerprint_engine <- function(engine, java = NULL) {
  report <- pdc_doctor(engine, java = java)
  failed <- report$checks[report$checks$status != "ok" & !startsWith(report$checks$check, "resource:"), , drop = FALSE]
  if (nrow(failed)) {
    pdc_plan_error(paste("The engine is not usable:", paste(failed$check, failed$detail, sep = ": ", collapse = "; ")),
                   class = "protdcal_invalid_engine")
  }
  files <- report$files[!startsWith(report$files$role, "resource:"), , drop = FALSE]
  names <- sub("^classpath:", "", files$role)
  names[files$role == "jar"] <- basename(report$jar)
  if (!identical(names[files$role == "jar"], "ProtDCal.jar")) {
    pdc_plan_error("The engine file must be named ProtDCal.jar.", class = "protdcal_invalid_engine")
  }
  java <- if (file.exists(report$java)) report$java else unname(Sys.which(report$java))
  java <- normalizePath(java, winslash = "/", mustWork = TRUE)
  pdc_plan_engine(list(root = dirname(report$jar), files = stats::setNames(files$sha256, names), java = java,
                       java_sha256 = pdc_sha256(java), java_version = pdc_java_version(report$java_result),
                       platform = R.version$platform))
}

pdc_java_version <- function(result) {
  text <- paste(result$stdout, result$stderr, sep = "\n")
  trimws(gsub("[\r\n]+", "\n", text))
}

pdc_build_plan <- function(sequences, request, engine, decimals, geometric_zero, harmonic_zero,
                           properties, groups, timeout, memory_mb) {
  resources <- pdc_plan_resources(properties, groups)
  request <- pdc_plan_request(request, resources)
  structure(list(
    schema = pdc_plan_schema, catalog = pdc_catalog_version,
    sequences = pdc_plan_sequences(sequences), request = request$request, descriptors = request$descriptors,
    settings = list(decimals = pdc_plan_integer(decimals, "decimals", -1L, 15L),
                    geometric_zero = pdc_plan_integer(geometric_zero, "geometric_zero", 0L, 2L),
                    harmonic_zero = pdc_plan_integer(harmonic_zero, "harmonic_zero", 0L, 2L)),
    resources = resources, engine = pdc_plan_engine(engine),
    limits = list(timeout = pdc_plan_integer(timeout, "timeout", 1L, 604800L),
                  memory_mb = pdc_plan_integer(memory_mb, "memory_mb", 64L, 1048576L))
  ), class = "protdcal_plan")
}

# `timeout` is in seconds. `request` is list(tags = ) or
# list(indices, groups, invariants, modifier, bins).
pdc_plan <- function(sequences, request, engine, java = NULL, decimals = 3L, geometric_zero = 0L,
                     harmonic_zero = 0L, properties = list(), groups = list(),
                     timeout = 600L, memory_mb = 1024L) {
  pdc_build_plan(sequences, request, pdc_fingerprint_engine(engine, java), decimals, geometric_zero,
                 harmonic_zero, properties, groups, timeout, memory_mb)
}

# Rebuild the plan from its own fields. Anything edited, added, deserialized
# from another version, or not in normal form is refused.
pdc_validate_plan <- function(plan) {
  if (!inherits(plan, "protdcal_plan") || !is.list(plan) || !identical(plan[["schema"]], pdc_plan_schema)) {
    pdc_plan_error("The object is not a ProtDCal plan of this schema version.")
  }
  plain <- unclass(plan)
  rebuilt <- pdc_build_plan(
    plain[["sequences"]], plain[["request"]], plain[["engine"]], plain[["settings"]][["decimals"]],
    plain[["settings"]][["geometric_zero"]], plain[["settings"]][["harmonic_zero"]],
    plain[["resources"]][["properties"]], plain[["resources"]][["groups"]],
    plain[["limits"]][["timeout"]], plain[["limits"]][["memory_mb"]])
  if (!identical(plan, rebuilt)) pdc_plan_error("The plan was modified after it was created.")
  rebuilt
}
