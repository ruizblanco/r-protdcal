# Isolated workspace and bounded launch for a validated plan.

# Shortest decimal text that reads back as the same double.
pdc_number_text <- function(x) {
  short <- sprintf("%.15g", x)
  ifelse(as.numeric(short) == x, short, sprintf("%.17g", x))
}

pdc_request_file <- function(plan) if (is.null(plan$request$tags)) "request/request.proj" else "request/request.idl"

# Every input file as lines, generated only from typed plan fields. Paths are
# relative to the workspace, so its location never reaches the engine's files.
pdc_render_inputs <- function(plan) {
  settings <- plan$settings
  csv <- function(x) paste0(paste(x, collapse = ","), ",")
  request <- plan$request$tags
  if (is.null(request)) {
    project <- plan$request
    custom <- project$indices %in% names(plan$resources$properties)
    request <- c(
      "directory:", "input", "indices:", csv(project$indices[!custom]),
      if (any(custom)) c("user-defined:", csv(project$indices[custom])),
      "groups:", csv(project$groups), "invariants:", csv(project$invariants),
      "parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):", sprintf("4.0,8.0,5.0,9.4,3.0,%d,5,3", project$bins),
      "options(decimals,geometricMeanType,harmonicMeanType,windexID,datasetType,outputOrder):",
      # Field 2 drives the geometric and field 3 the harmonic mean (D002).
      sprintf("%d,%d,%d,%d,fasta,true", settings$decimals, settings$geometric_zero, settings$harmonic_zero,
              c(NO = -1L, ES = 4L)[[project$modifier]]))
  }
  groups <- unlist(lapply(names(plan$resources$groups), function(name) {
    range <- plan$resources$groups[[name]]
    c(paste("RangeGroup", name), "", sprintf("%d 0 %d 0", range[, "from"], range[, "to"]), "END Group")
  }))
  properties <- vapply(names(plan$resources$properties), function(name) {
    paste(c(name, pdc_number_text(plan$resources$properties[[name]])), collapse = " ")
  }, character(1), USE.NAMES = FALSE)
  files <- list(
    "input/sequences.fasta" = as.vector(rbind(paste0(">", names(plan$sequences)), unname(plan$sequences))),
    "parameter.cfg" = c(
      "[Parameter]", "t_cont=4.0", "s_cont=8.0", "n=3.0", "percentArea=5.0", "dHSG=9.4", "k=5", "intervals=50",
      "subGraphNumber=3", "windexID=-1", sprintf("decimalNumbers=%d", settings$decimals),
      sprintf("geometricMeanOption=%d", settings$geometric_zero),
      sprintf("armonicMeanOption=%d", settings$harmonic_zero), "outputOrder=1"),
    "PropertyIndices.idx" = c(paste(c("NAME", pdc_property_order), collapse = " "), properties),
    "groups.gdm" = c(groups, "FINISH"))
  files[[pdc_request_file(plan)]] <- request
  lapply(files, function(lines) charToRaw(paste0(paste(lines, collapse = "\n"), "\n")))
}

pdc_workspace_error <- function(message, ...) pdc_abort(message, class = "protdcal_workspace_error", ...)

pdc_stage_workspace <- function(plan, root) {
  if (!dir.create(root, mode = "0700", showWarnings = FALSE)) {
    pdc_workspace_error("Could not create a new private workspace.", path = root)
  }
  inputs <- pdc_render_inputs(plan)
  files <- c(names(inputs), names(plan$engine$files))
  for (dir in setdiff(unique(c(dirname(files), "output")), ".")) {
    if (!dir.create(file.path(root, dir), recursive = TRUE, showWarnings = FALSE)) {
      pdc_workspace_error("Could not create a workspace directory.", path = dir)
    }
  }
  for (name in names(inputs)) writeBin(inputs[[name]], file.path(root, name))
  copied <- file.copy(file.path(plan$engine$root, names(plan$engine$files)),
                      file.path(root, names(plan$engine$files)), copy.mode = FALSE)
  if (!all(copied)) {
    pdc_workspace_error("Could not copy the engine into the workspace.", files = names(plan$engine$files)[!copied])
  }
  invisible(root)
}

# Last check before launch: the directory holds exactly the planned files, with
# exactly the planned bytes, and the output directory is empty.
pdc_verify_workspace <- function(plan, root) {
  inputs <- pdc_render_inputs(plan)
  engine <- plan$engine$files
  expected <- c(names(inputs), names(engine))
  found <- list.files(root, all.files = TRUE, recursive = TRUE, include.dirs = TRUE, no.. = TRUE)
  if (!setequal(found, c(expected, setdiff(unique(c(dirname(expected), "output")), ".")))) {
    pdc_workspace_error("The workspace contains missing or unexpected files.", files = found)
  }
  for (name in names(inputs)) {
    path <- file.path(root, name)
    if (!identical(readBin(path, "raw", n = file.size(path)), inputs[[name]])) {
      pdc_workspace_error("A generated input file changed before launch.", file = name)
    }
  }
  actual <- vapply(file.path(root, names(engine)), pdc_sha256, character(1), USE.NAMES = FALSE)
  if (!identical(actual, unname(engine))) {
    pdc_workspace_error("The engine files do not match the plan's fingerprint.", files = names(engine)[actual != engine])
  }
  invisible(NULL)
}

pdc_verify_java <- function(plan) {
  engine <- plan$engine
  same <- tryCatch({
    identical(R.version$platform, engine$platform) && identical(pdc_sha256(engine$java), engine$java_sha256) &&
      identical(pdc_java_version(pdc_java_probe(engine$java, 30000)), engine$java_version)
  }, error = function(e) FALSE)
  if (!same) {
    pdc_plan_error("The Java runtime or platform differs from the one recorded in the plan.",
                   class = "protdcal_invalid_engine")
  }
  invisible(NULL)
}

# The complete command; there is no way to add arguments. The engine computes
# in one thread: the serial garbage collector gives the same values with a
# quarter of the CPU time of the default parallel one, so that runs on
# parallel workers do not compete for cores (docs/ARCHITECTURE.md, section 3).
pdc_java_arguments <- function(plan) {
  mode <- if (is.null(plan$request$tags)) c("-p", "request") else c("-f", "fasta", "-i", "input", "-x", "request")
  c("-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US",
    sprintf("-Xmx%dm", plan$limits$memory_mb), "-XX:+UseSerialGC", "-jar", "ProtDCal.jar", mode, "-o", "output")
}

# These variables would add JVM options or classes behind the plan's back.
pdc_java_environment <- function(env = Sys.getenv()) {
  env <- stats::setNames(as.character(env), names(env))
  env[grepl("^[A-Za-z_]", names(env)) &
        !toupper(names(env)) %in% c("JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS", "JDK_JAVA_OPTIONS", "CLASSPATH")]
}

# processx kills the process tree on timeout, error and interrupt.
pdc_launch <- function(command, args, wd, env, timeout) {
  processx::run(command, args = args, wd = wd, env = env, timeout = timeout, error_on_status = FALSE,
                windows_hide_window = TRUE, cleanup_tree = TRUE)
}

# Windows can hold file locks briefly after a process ends, hence the retries.
pdc_remove_workspace <- function(root) {
  for (wait in c(0, 0.1, 0.5, 2)) {
    Sys.sleep(wait)
    unlink(root, recursive = TRUE, force = TRUE, expand = FALSE)
    if (!dir.exists(root)) return(invisible(TRUE))
  }
  warning(structure(class = c("protdcal_cleanup_warning", "warning", "condition"),
                    list(message = paste("Could not remove the temporary workspace:", root), call = NULL, path = root)))
  invisible(FALSE)
}

# Run a plan and return the raw result. Nothing here says the numbers are
# usable: the engine exits 0 on failure, and output reconciliation follows in jar-run.R.
pdc_execute_plan <- function(plan, launch = pdc_launch, parent = tempdir()) {
  plan <- pdc_validate_plan(plan)
  root <- tempfile("pdc-run-", tmpdir = parent)
  on.exit(pdc_remove_workspace(root), add = TRUE)
  pdc_stage_workspace(plan, root)
  pdc_verify_java(plan)
  pdc_verify_workspace(plan, root)
  result <- tryCatch(
    launch(command = plan$engine$java, args = pdc_java_arguments(plan), wd = root,
           env = pdc_java_environment(), timeout = plan$limits$timeout),
    error = function(e) {
      pdc_abort(paste("Java could not be run:", conditionMessage(e)), class = "protdcal_launch_error", parent = e)
    })
  if (isTRUE(result$timeout)) {
    pdc_abort(sprintf("The engine was stopped after the %d-second limit.", plan$limits$timeout),
              class = "protdcal_timeout", stdout = result$stdout, stderr = result$stderr)
  }
  files <- list.files(file.path(root, "output"), recursive = TRUE, all.files = TRUE)
  read <- function(name) {
    path <- file.path(root, "output", name)
    readBin(path, "raw", n = file.size(path))
  }
  structure(list(plan = plan, status = result$status, stdout = result$stdout, stderr = result$stderr,
                 files = stats::setNames(lapply(files, read), files), verified = FALSE),
            class = "protdcal_raw_run")
}
