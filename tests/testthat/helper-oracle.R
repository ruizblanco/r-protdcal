# Reference oracle: runs the configured ProtDCal JAR (4.5; 4.0 gives the same
# values) in a disposable
# workspace and returns its numbers at full precision. It is used to measure
# the native R engine against the JAR (where no correction applies) and by the
# extraction scripts in data-raw/. It is test and development tooling only:
# the native engine never needs Java.
#
# Requires PROTDCAL_TEST_JAVA, and PROTDCAL_TEST_JAR or the companion package
# protdcaljar. Not part of the package API.

# PROTDCAL_TEST_JAR, else the JAR of the companion package protdcaljar.
oracle_jar <- function() {
  jar <- Sys.getenv("PROTDCAL_TEST_JAR", unset = "")
  if (nzchar(jar)) jar else system.file("java", "ProtDCal.jar", package = "protdcaljar")
}

oracle_available <- function() {
  jar <- oracle_jar()
  java <- Sys.getenv("PROTDCAL_TEST_JAVA", unset = "")
  nzchar(jar) && nzchar(java) && file.exists(jar) && file.exists(java)
}

oracle_env <- function() {
  if (!oracle_available()) {
    if (identical(tolower(Sys.getenv("PROTDCAL_TEST_REQUIRED", "false")), "true")) {
      stop("PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA must point to the reference engine")
    }
    if (exists("skip", mode = "function")) skip("Reference engine not configured")
    stop("Reference engine not configured")
  }
  list(jar = normalizePath(oracle_jar(), winslash = "/"),
       java = normalizePath(Sys.getenv("PROTDCAL_TEST_JAVA"), winslash = "/"))
}

oracle_parameter_lines <- function(params = list()) {
  values <- list(t_cont = "4.0", s_cont = "8.0", n = "3.0", percentArea = "5.0", dHSG = "9.4", k = "5",
                 intervals = "50", subGraphNumber = "3", windexID = "-1", decimalNumbers = "-1",
                 geometricMeanOption = "0", armonicMeanOption = "0", outputOrder = "1")
  stopifnot(all(names(params) %in% names(values)))
  values[names(params)] <- lapply(params, as.character)
  c("[Parameter]", paste0(names(values), "=", unlist(values)))
}

oracle_write <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), path)
}

oracle_workspace <- function(env) {
  root <- tempfile("pdc-oracle-")
  dir.create(root)
  src <- dirname(env$jar)
  file.copy(env$jar, file.path(root, "ProtDCal.jar"))
  dir.create(file.path(root, "lib"))
  file.copy(list.files(file.path(src, "lib"), full.names = TRUE), file.path(root, "lib"))
  for (d in c("input", "idl", "projects", "out")) dir.create(file.path(root, d))
  normalizePath(root, winslash = "/")
}

# Parse a raw-precision ProtDCal table into a numeric matrix (rows = proteins).
oracle_read_table <- function(path) {
  lines <- sub("\r$", "", readLines(path, warn = FALSE))
  fields <- strsplit(lines, "\t", fixed = TRUE)
  header <- fields[[1L]]
  if (length(fields) < 2L) {
    return(matrix(numeric(), 0L, length(header) - 1L, dimnames = list(NULL, header[-1L])))
  }
  if (any(lengths(fields) != length(header))) stop("Ragged oracle table: ", path)
  body <- do.call(rbind, fields[-1L])
  tokens <- body[, -1L, drop = FALSE]
  values <- suppressWarnings(matrix(as.numeric(gsub(",", "", tokens, fixed = TRUE)), nrow(tokens)))
  dimnames(values) <- list(body[, 1L], header[-1L])
  values
}

oracle_fasta_lines <- function(sequences) {
  as.vector(rbind(paste0(">", names(sequences)), unname(sequences)))
}

oracle_exec <- function(env, root, args, timeout = 600) {
  processx::run(env$java, c("-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US",
                            "-Xmx2g", "-jar", file.path(root, "ProtDCal.jar"), args),
                wd = root, timeout = timeout, error_on_status = FALSE, windows_hide_window = TRUE,
                cleanup_tree = TRUE)
}

oracle_resources <- function(root, params, properties, groups) {
  oracle_write(oracle_parameter_lines(params), file.path(root, "parameter.cfg"))
  prop <- "NombreIDX ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL"
  for (name in names(properties)) prop <- c(prop, paste(name, paste(format(properties[[name]], digits = 17), collapse = " ")))
  oracle_write(prop, file.path(root, "PropertyIndices.idx"))
  gdm <- character()
  for (name in names(groups)) {
    ranges <- groups[[name]]
    gdm <- c(gdm, paste("RangeGroup", name), "", vapply(ranges, paste, character(1), collapse = " "), "END Group")
  }
  oracle_write(c(gdm, "FINISH"), file.path(root, "groups.gdm"))
}

# Run named IDL tag lists (list(name = tags)) over FASTA sequences or PDB files.
# `pdb` is a character vector of PDB file paths (copied into input/).
oracle_idl <- function(tags, sequences = NULL, pdb = NULL, params = list(), properties = list(),
                       groups = list(), keep = FALSE) {
  env <- oracle_env()
  root <- oracle_workspace(env)
  if (!keep) on.exit(unlink(root, recursive = TRUE), add = TRUE)
  if (!is.list(tags)) tags <- list(a = tags)
  oracle_resources(root, params, properties, groups)
  if (!is.null(sequences)) {
    oracle_write(oracle_fasta_lines(sequences), file.path(root, "input", "in.fasta"))
    format <- "fasta"
  } else {
    file.copy(pdb, file.path(root, "input", basename(pdb)))
    format <- "pdb"
  }
  for (name in names(tags)) oracle_write(tags[[name]], file.path(root, "idl", paste0(name, ".idl")))
  run <- oracle_exec(env, root, c("-f", format, "-i", file.path(root, "input"), "-x", file.path(root, "idl"),
                                  "-o", file.path(root, "out")))
  paths <- file.path(root, "out", names(tags), paste0(names(tags), "_Prot.txt"))
  raw <- lapply(stats::setNames(paths, names(tags)), function(path) if (file.exists(path)) readLines(path, warn = FALSE) else NULL)
  # A malformed table (the JAR can write ragged rows) gives NULL; `raw` keeps the lines.
  tables <- lapply(stats::setNames(paths, names(tags)), function(path) {
    if (!file.exists(path) || file.size(path) == 0) return(NULL)
    tryCatch(oracle_read_table(path), error = function(e) NULL)
  })
  list(tables = tables, raw = raw, stdout = run$stdout, stderr = run$stderr, status = run$status,
       root = if (keep) root else NULL)
}

# Run one project. `project` is a list with indices, groups, invariants and
# optional parameters (8 values), options (6 values), user_defined, weights
# (named list: index -> weights).
oracle_project <- function(project, sequences = NULL, pdb = NULL, properties = list(), groups = list(),
                           keep = FALSE, extra_sections = character()) {
  env <- oracle_env()
  root <- oracle_workspace(env)
  if (!keep) on.exit(unlink(root, recursive = TRUE), add = TRUE)
  oracle_resources(root, list(), properties, groups)
  if (!is.null(sequences)) {
    oracle_write(oracle_fasta_lines(sequences), file.path(root, "input", "in.fasta"))
  } else {
    file.copy(pdb, file.path(root, "input", basename(pdb)))
  }
  csv <- function(x) paste0(paste(x, collapse = ","), ",")
  parameters <- if (is.null(project$parameters)) c("4.0", "8.0", "5.0", "9.4", "3.0", "50", "5", "3") else project$parameters
  options <- if (is.null(project$options)) {
    c("-1", "0", "0", "-1", if (is.null(sequences)) "pdb" else "fasta", "true")
  } else project$options
  lines <- c("directory:", file.path(root, "input"), "indices:", csv(project$indices))
  for (index in names(project$weights)) lines <- c(lines, paste0(index, ":"), csv(project$weights[[index]]))
  if (length(project$user_defined)) lines <- c(lines, "user-defined:", csv(project$user_defined))
  lines <- c(lines, extra_sections, "groups:", csv(project$groups), "invariants:", csv(project$invariants),
             "parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):", paste(parameters, collapse = ","),
             "options(decimals,geometricMeanType,harmonicMeanType,windexID,datasetType,outputOrder):",
             paste(options, collapse = ","))
  oracle_write(lines, file.path(root, "projects", "p.proj"))
  run <- oracle_exec(env, root, c("-p", file.path(root, "projects"), "-o", file.path(root, "out")))
  path <- file.path(root, "out", "p", "p_Prot.txt")
  list(table = if (file.exists(path) && file.size(path) > 0) oracle_read_table(path) else NULL,
       stdout = run$stdout, stderr = run$stderr, status = run$status, root = if (keep) root else NULL)
}

# Runs the lines of a .proj file in the JAR; the `directory:` value is
# replaced by the workspace input directory.
oracle_project_lines <- function(lines, sequences = NULL, pdb = NULL, properties = list(), groups = list()) {
  env <- oracle_env()
  root <- oracle_workspace(env)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  oracle_resources(root, list(), properties, groups)
  if (!is.null(sequences)) {
    oracle_write(oracle_fasta_lines(sequences), file.path(root, "input", "in.fasta"))
  } else {
    file.copy(pdb, file.path(root, "input", basename(pdb)))
  }
  lines[which(lines == "directory:") + 1L] <- file.path(root, "input")
  oracle_write(lines, file.path(root, "projects", "p.proj"))
  run <- oracle_exec(env, root, c("-p", file.path(root, "projects"), "-o", file.path(root, "out")))
  path <- file.path(root, "out", "p", "p_Prot.txt")
  list(table = if (file.exists(path) && file.size(path) > 0) oracle_read_table(path) else NULL,
       stdout = run$stdout, stderr = run$stderr, status = run$status)
}
