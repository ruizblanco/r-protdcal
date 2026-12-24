# Shared helpers for native (real-engine) tests. These run only fixed, small,
# sequence-only inputs and are test-only; they are not the package execution API.
# processx timeouts are in SECONDS. Some malformed tags make the engine loop
# forever, so this bound is what keeps the suite from hanging.
native_timeout_seconds <- 120

# The JAR under test: PROTDCAL_TEST_JAR, else the one of the companion package.
native_jar_path <- function() {
  jar <- Sys.getenv("PROTDCAL_TEST_JAR", unset = "")
  if (nzchar(jar)) jar else system.file("java", "ProtDCal.jar", package = "protdcaljar")
}

native_environment <- function() {
  jar <- native_jar_path()
  java <- Sys.getenv("PROTDCAL_TEST_JAVA", unset = "")
  required <- identical(tolower(Sys.getenv("PROTDCAL_TEST_REQUIRED", "false")), "true")
  if (!nzchar(jar) || !nzchar(java)) {
    if (required) stop("PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA must be configured")
    skip("Native engine integration requires PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA")
  }
  if (!file.exists(jar) || !file.exists(java)) stop("Configured native engine or Java executable does not exist")
  list(jar = normalizePath(jar, winslash = "/"), java = normalizePath(java, winslash = "/"))
}

stage_native_fixture <- function(env) {
  report <- pdc_doctor(pdc_engine(env$jar), java = env$java)
  if (!report$available) stop(paste(report$checks$detail[report$checks$status != "ok"], collapse = "; "))
  root <- tempfile("pdc native integration ")
  dir.create(root)
  for (dir in c("input", "projects", "idl", "project-output", "idl-output")) {
    if (!dir.create(file.path(root, dir))) stop("Failed to create test directory")
  }
  resources <- c("parameter.cfg", "groups.gdm", "PropertyIndices.idx")
  source_root <- dirname(env$jar)
  classpath <- report$manifest$classpath[file.exists(file.path(source_root, report$manifest$classpath))]
  for (relative in c(basename(env$jar), classpath, resources)) {
    source <- if (identical(relative, basename(env$jar))) env$jar else file.path(source_root, relative)
    target <- file.path(root, relative)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(source, target, overwrite = TRUE)) stop(paste("Could not stage", relative))
  }
  if (!file.copy(test_path("fixtures", "minimal.fasta"), file.path(root, "input", "minimal.fasta"))) stop("Could not stage FASTA")
  project <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  if (!identical(project[[1L]], "directory:")) stop("Unexpected project fixture format")
  project[[2L]] <- normalizePath(file.path(root, "input"), winslash = "/")
  writeLines(project, file.path(root, "projects", "minimal.proj"), useBytes = TRUE)
  if (!file.copy(test_path("fixtures", "minimal.idl"), file.path(root, "idl", "minimal.idl"))) stop("Could not stage IDL")
  idl_path <- file.path(root, "idl", "minimal.idl")
  writeLines(c(readLines(idl_path, warn = FALSE), "Mw_NO_PRT_N1"), idl_path, useBytes = TRUE)
  list(root = normalizePath(root, winslash = "/"), java = env$java,
       jar = file.path(root, basename(env$jar)))
}

# The harness runs a fixture file on the JAR only if the JAR plan accepts what
# it requests, as the package does: the file is read by the shared reader and
# its request passes the plan's allowlist.
native_fixture_gate <- function(path, mode) {
  if (identical(mode, "project")) {
    p <- pdc_project_read(path)
    pdc_plan_request(list(indices = p$indices, groups = p$groups, invariants = p$invariants,
                          modifier = p$modifier, bins = p$settings$bins), list())
  } else {
    tags <- trimws(readLines(path, warn = FALSE))
    pdc_plan_tags(tags[nzchar(tags)], list())
  }
  invisible(path)
}

native_fixture_run <- function(stage, mode, launch = processx::run) {
  if (identical(mode, "project")) {
    project_path <- file.path(stage$root, "projects", "minimal.proj")
    native_fixture_gate(project_path, "project")
    args <- c("-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US", "-jar", stage$jar,
              "-p", file.path(stage$root, "projects"), "-o", file.path(stage$root, "project-output"))
  } else if (identical(mode, "idl")) {
    idl_path <- file.path(stage$root, "idl", "minimal.idl")
    native_fixture_gate(idl_path, "idl")
    args <- c("-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US", "-jar", stage$jar, "-f", "fasta",
              "-i", file.path(stage$root, "input"), "-x", file.path(stage$root, "idl"),
              "-o", file.path(stage$root, "idl-output"))
  } else {
    stop("Unknown native test mode")
  }
  launch(stage$java, args = args, wd = stage$root, timeout = native_timeout_seconds,
         error_on_status = FALSE, windows_hide_window = TRUE, cleanup_tree = TRUE)
}

native_matrix_run <- function(stage, indices = NULL, groups = NULL, invariants = NULL, name = "matrix") {
  index_catalog <- pdc_registry("index")
  if (is.null(indices)) indices <- index_catalog$id[index_catalog$category == "sequence" & index_catalog$validation_status != "engine_unavailable"]
  group_catalog <- pdc_registry("group")
  if (is.null(groups)) groups <- group_catalog$id[!group_catalog$category %in% "structure"]
  if (is.null(invariants)) invariants <- pdc_registry("invariant")$id
  source <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  if (!identical(source[[1L]], "directory:")) stop("Unexpected project fixture format")
  source[[2L]] <- normalizePath(file.path(stage$root, "input"), winslash = "/")
  source[[4L]] <- paste0(paste(indices, collapse = ","), ",")
  source[[6L]] <- paste0(paste(groups, collapse = ","), ",")
  source[[8L]] <- paste0(paste(invariants, collapse = ","), ",")
  project_dir <- file.path(stage$root, paste0(name, "-projects"))
  output_dir <- file.path(stage$root, paste0(name, "-output"))
  dir.create(project_dir)
  dir.create(output_dir)
  writeLines(source, file.path(project_dir, paste0(name, ".proj")), useBytes = TRUE)
  pdc_project_read(file.path(project_dir, paste0(name, ".proj")))
  result <- processx::run(stage$java,
                          args = c("-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US",
                                   "-jar", stage$jar, "-p", project_dir, "-o", output_dir),
                          wd = stage$root, timeout = native_timeout_seconds, error_on_status = FALSE,
                          windows_hide_window = TRUE, cleanup_tree = TRUE)
  list(result = result, indices = indices, groups = groups, invariants = invariants,
       output_dir = output_dir)
}

read_native_protein_file <- function(directory) {
  files <- list.files(directory, pattern = "_Prot\\.txt$", full.names = TRUE, recursive = TRUE)
  if (length(files) != 1L) stop(paste("Expected one protein output; found", length(files)))
  files[[1L]]
}

native_fixture_number <- function(value) {
  value <- as.character(value)
  if (any(!grepl("^-?([0-9]+|[0-9]{1,3}(,[0-9]{3})+)(\\.[0-9]+)?$", value))) {
    stop("Unexpected ProtDCal numeric token")
  }
  as.numeric(gsub(",", "", value, fixed = TRUE))
}


# ---------------------------------------------------------------------------
# Contract-characterization helpers (used by test-jar-native-contract.R).
# Observations are scoped to the JAR fingerprint below and to the fixtures used.
# ---------------------------------------------------------------------------
native_characterized_jar_sha256 <- "ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c"

native_contract_environment <- function() {
  env <- native_environment()
  actual <- digest::digest(env$jar, algo = "sha256", file = TRUE)
  if (!identical(actual, native_characterized_jar_sha256)) {
    message <- paste("The configured JAR differs from the characterized build;",
                     "re-characterize the contract before trusting these tests:", actual)
    if (identical(tolower(Sys.getenv("PROTDCAL_TEST_REQUIRED", "false")), "true")) stop(message)
    skip(message)
  }
  env
}

native_bytes <- function(lines) charToRaw(paste0(paste(lines, collapse = "\n"), "\n"))

# Disposable workspace holding the engine, its resources and optional inputs.
# `fasta` and `idl` may be character lines or raw bytes; `files` maps relative
# paths under input/ to lines or raw bytes.
native_workspace <- function(env, fasta = NULL, idl = NULL, files = list(), resources = TRUE) {
  report <- pdc_doctor(pdc_engine(env$jar), java = env$java)
  if (!report$available) stop(paste(report$checks$detail[report$checks$status != "ok"], collapse = "; "))
  root <- tempfile("pdc contract ")
  dir.create(root)
  for (dir in c("input", "projects", "idl", "out")) dir.create(file.path(root, dir))
  source_root <- dirname(env$jar)
  # Libraries of the graphical interface may be absent (pdc_jar_gui_libraries).
  classpath <- report$manifest$classpath[file.exists(file.path(source_root, report$manifest$classpath))]
  engine_files <- c(basename(env$jar), classpath,
                    if (resources) c("parameter.cfg", "groups.gdm", "PropertyIndices.idx"))
  for (relative in engine_files) {
    source <- if (identical(relative, basename(env$jar))) env$jar else file.path(source_root, relative)
    target <- file.path(root, relative)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(source, target)) stop(paste("Could not stage", relative))
  }
  put <- function(path, value) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeBin(if (is.raw(value)) value else native_bytes(value), path)
  }
  if (!is.null(fasta)) put(file.path(root, "input", "in.fasta"), fasta)
  if (!is.null(idl)) put(file.path(root, "idl", "a.idl"), idl)
  for (name in names(files)) put(file.path(root, "input", name), files[[name]])
  list(root = normalizePath(root, winslash = "/"), java = env$java,
       jar = file.path(normalizePath(root, winslash = "/"), basename(env$jar)))
}

native_exec <- function(ws, args, wd = ws$root, locale = c("-Duser.language=en", "-Duser.country=US"),
                        timeout = native_timeout_seconds) {
  processx::run(ws$java,
                args = c("-Djava.awt.headless=true", locale, "-jar", ws$jar, args),
                wd = wd, timeout = timeout, error_on_status = FALSE,
                windows_hide_window = TRUE, cleanup_tree = TRUE)
}

native_idl_args <- function(ws, extra = NULL) {
  c("-f", "fasta", "-i", file.path(ws$root, "input"), "-x", file.path(ws$root, "idl"),
    "-o", file.path(ws$root, "out"), extra)
}

native_run_idl <- function(ws, extra = NULL, wd = ws$root, ...) native_exec(ws, native_idl_args(ws, extra), wd, ...)

native_write_project <- function(ws, indices = "Mw", groups = "PRT", invariants = "N1",
                                 options = "3,0,0,-1,fasta,true", input = file.path(ws$root, "input"),
                                 name = "p") {
  lines <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  lines[[2L]] <- input
  lines[[4L]] <- paste0(paste(indices, collapse = ","), ",")
  lines[[6L]] <- paste0(paste(groups, collapse = ","), ",")
  lines[[8L]] <- paste0(paste(invariants, collapse = ","), ",")
  lines[[12L]] <- options
  writeLines(lines, file.path(ws$root, "projects", paste0(name, ".proj")), useBytes = TRUE)
  invisible(file.path(ws$root, "projects", paste0(name, ".proj")))
}

native_run_project <- function(ws, extra = NULL, project_dir = file.path(ws$root, "projects"),
                               output_dir = file.path(ws$root, "out"), wd = ws$root) {
  native_exec(ws, c("-p", project_dir, "-o", output_dir, extra), wd)
}

native_nonblank <- function(text) {
  lines <- sub("\r$", "", strsplit(text, "\n", fixed = TRUE)[[1L]])
  lines[nzchar(trimws(lines))]
}

# Locate the protein table and per-run log written for a named IDL/project.
native_outputs <- function(ws, name = "a") {
  directory <- file.path(ws$root, "out", name)
  prot <- file.path(directory, paste0(name, "_Prot.txt"))
  log <- file.path(directory, paste0(name, ".log"))
  list(directory = directory,
       prot = if (file.exists(prot)) prot else NA_character_,
       prot_size = if (file.exists(prot)) file.size(prot) else NA_real_,
       log = if (file.exists(log)) native_nonblank(paste(readLines(log, warn = FALSE), collapse = "\n")) else NA_character_)
}

native_header <- function(path) {
  strsplit(sub("\r$", "", readLines(path, n = 1L, warn = FALSE)), "\t", fixed = TRUE)[[1L]]
}

native_read <- function(path, ...) read_pdc_protein_output(path, "us", ...)

native_banner <- function(result) grepl("concluded correctly", result$stdout, fixed = TRUE)

# ---------------------------------------------------------------------------
# Parameter/context characterization (test-jar-native-parameters.R).
# ---------------------------------------------------------------------------
native_parameter_defaults <- c(
  t_cont = "4.0", s_cont = "8.0", n = "3.0", percentArea = "5.0", dHSG = "9.4", k = "5",
  intervals = "50", subGraphNumber = "3", windexID = "-1", decimalNumbers = "3",
  geometricMeanOption = "0", armonicMeanOption = "0", outputOrder = "1")

native_parameter_file <- function(changes = character()) {
  values <- native_parameter_defaults
  stopifnot(all(names(changes) %in% names(values)))
  values[names(changes)] <- changes
  c("[Parameter]", paste0(names(values), "=", values))
}

# Raw tokens keyed by protein id. Rows with missing cells return "ragged"
# rather than being silently recycled.
native_raw_table <- function(path) {
  fields <- strsplit(sub("\r$", "", readLines(path, warn = FALSE)), "\t", fixed = TRUE)
  if (length(fields) < 2L) return(NULL)
  if (any(lengths(fields) != length(fields[[1L]]))) return("ragged")
  table <- do.call(rbind, fields[-1L])
  dimnames(table) <- list(table[, 1L], fields[[1L]])
  table[, -1L, drop = FALSE]
}

native_numbers <- function(table, row) {
  stats::setNames(native_fixture_number(table[row, ]), colnames(table))
}

# Run several IDLs (named list of tags) or projects (named list of
# native_write_project arguments plus optional `parameters` line and
# `user_defined` properties) in ONE JVM and a fresh workspace.
# `resources` replaces staged resource files.
native_batch <- function(env, fasta, idls = NULL, projects = NULL,
                         parameters = native_parameter_file(), resources = list()) {
  ws <- native_workspace(env, fasta = fasta)
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  resources <- c(list(parameter.cfg = parameters), resources)
  for (name in names(resources)) writeBin(native_bytes(resources[[name]]), file.path(ws$root, name))
  if (is.null(projects)) {
    runs <- names(idls)
    for (name in runs) writeBin(native_bytes(idls[[name]]), file.path(ws$root, "idl", paste0(name, ".idl")))
    result <- native_run_idl(ws)
  } else {
    runs <- names(projects)
    for (name in runs) {
      spec <- projects[[name]]
      extra <- names(spec) %in% c("parameters", "user_defined")
      path <- do.call(native_write_project, c(list(ws = ws, name = name), spec[!extra]))
      lines <- readLines(path)
      if (!is.null(spec$parameters)) lines[[10L]] <- spec$parameters
      if (!is.null(spec$user_defined)) {
        lines <- append(lines, c("user-defined:", paste0(spec$user_defined, ",")), after = 4L)
      }
      writeLines(lines, path, useBytes = TRUE)
    }
    result <- native_run_project(ws)
  }
  paths <- vapply(stats::setNames(runs, runs), function(name) native_outputs(ws, name)$prot, character(1))
  read <- function(reader) lapply(paths, function(path) if (is.na(path)) NULL else reader(path))
  list(result = result, stderr = native_nonblank(result$stderr),
       lines = read(function(path) readLines(path, warn = FALSE)), tables = read(native_raw_table))
}

# The JAR wrapper called directly, without the front end: a plan from a tags
# or project request, executed and verified by pdc_run_plan(). The contract
# tests use it for what the front end does not show: the project mode, the
# engine's -9999 and the full provenance of one run.
jar_run <- function(sequences, tags = NULL, project = NULL, engine, java = NULL, decimals = 3, geometric_zero = 0,
                    harmonic_zero = 0, properties = list(), groups = list(), sentinel = "preserve", timeout = 600,
                    memory_mb = 1024) {
  stopifnot(xor(is.null(tags), is.null(project)))
  request <- if (is.null(project)) list(tags = tags) else utils::modifyList(list(modifier = "NO", bins = 50L), project)
  pdc_run_plan(pdc_plan(sequences, request, engine, java = java, decimals = decimals, geometric_zero = geometric_zero,
                        harmonic_zero = harmonic_zero, properties = properties, groups = groups, timeout = timeout,
                        memory_mb = memory_mb), sentinel)
}
