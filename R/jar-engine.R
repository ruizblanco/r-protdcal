#' Describe a ProtDCal installation
#'
#' This constructor records a path but does not execute or validate the JAR.
#' Run [pdc_doctor()] for read-only diagnostics. Engine compatibility and
#' descriptor correctness are not established by either function.
#' @param jar Path to `ProtDCal.jar`; by default the one of the companion
#'   package protdcaljar.
#' @return An object of class `protdcal_engine`.
#' @export
pdc_engine <- function(jar = NULL) {
  if (is.null(jar)) jar <- pdc_bundled_jar()
  pdc_require_scalar_character(jar, "jar")
  jar <- normalizePath(jar, winslash = "/", mustWork = FALSE)
  structure(list(jar = jar, exists = file.exists(jar) && !dir.exists(jar)),
            class = "protdcal_engine")
}

# ProtDCal is distributed in the companion package protdcaljar: the JAR, the
# two libraries command-line runs load, and the resource files.
pdc_bundled_jar <- function(path = system.file("java", "ProtDCal.jar", package = "protdcaljar")) {
  if (!nzchar(path)) {
    pdc_abort(paste("ProtDCal is not installed. Install the companion package with",
                    "install.packages(\"protdcaljar\", repos = c(\"https://ruizblanco.r-universe.dev\",",
                    "\"https://cloud.r-project.org\")) or remotes::install_github(\"ruizblanco/protdcaljar\"),",
                    "or give the path of ProtDCal.jar.",
                    "The R engine, pdc_engine_r(), needs neither ProtDCal nor Java."),
              class = "protdcal_missing_engine")
  }
  normalizePath(path, winslash = "/")
}

# Libraries named in the manifest of ProtDCal 4.5 that serve only its
# graphical interface (help system, charts, look and feel). Command-line runs
# never load them: the tables are byte-identical without them, so they may be
# absent. When present they are fingerprinted like the others.
pdc_jar_gui_libraries <- c("lib/jcommon-1.0.15.jar", "lib/jfreechart-1.0.12.jar", "lib/jh.jar", "lib/jhall.jar",
                           "lib/jhbasic.jar", "lib/jsearch.jar", "lib/liquidlnf.jar", "lib/AbsoluteLayout.jar")

pdc_sha256 <- function(path) {
  digest::digest(path, algo = "sha256", file = TRUE, serialize = FALSE)
}

pdc_read_manifest <- function(jar) {
  listing <- utils::unzip(jar, list = TRUE)
  if (!is.data.frame(listing) || sum(listing$Name == "META-INF/MANIFEST.MF") != 1L) {
    stop("JAR must contain exactly one manifest.", call. = FALSE)
  }
  size <- listing$Length[listing$Name == "META-INF/MANIFEST.MF"]
  if (is.na(size) || size > 1024 * 1024) stop("JAR manifest is too large.", call. = FALSE)
  con <- unz(jar, "META-INF/MANIFEST.MF", open = "rb")
  on.exit(close(con), add = TRUE)
  content <- readBin(con, what = "raw", n = 1024 * 1024 + 1L)
  if (length(content) != size || any(content == as.raw(0))) stop("Invalid manifest content.", call. = FALSE)
  lines <- sub("\r$", "", strsplit(rawToChar(content), "\n", fixed = TRUE)[[1L]])
  # The JAR specification folds long header values onto space-prefixed lines.
  headers <- character()
  for (line in lines) {
    if (!nzchar(line)) break
    if (startsWith(line, " ")) {
      if (!length(headers)) stop("Invalid manifest continuation.", call. = FALSE)
      headers[[length(headers)]] <- paste0(headers[[length(headers)]], substring(line, 2L))
    } else {
      headers <- c(headers, line)
    }
  }
  if (any(!grepl("^[A-Za-z0-9][A-Za-z0-9_-]*: ", headers))) {
    stop("Invalid manifest header.", call. = FALSE)
  }
  names <- sub(": .*", "", headers)
  if (anyDuplicated(tolower(names))) stop("Duplicate manifest header.", call. = FALSE)
  values <- sub("^[^:]+: ", "", headers)
  names(values) <- tolower(names)
  main_class <- unname(values["main-class"])
  if (length(main_class) != 1L || is.na(main_class) || !nzchar(main_class)) {
    stop("JAR manifest has no Main-Class.", call. = FALSE)
  }
  classpath <- unname(values["class-path"])
  if (is.na(classpath) || !nzchar(classpath)) {
    classpath <- character()
  } else {
    classpath <- strsplit(classpath, " +")[[1L]]
  }
  if (anyDuplicated(classpath) || any(grepl("(^/|\\\\|:|%|(^|/)\\.\\.?(/|$))", classpath))) {
    stop("Manifest class path contains duplicate or unsafe entries.", call. = FALSE)
  }
  list(main_class = main_class, classpath = classpath)
}

# `timeout` is in milliseconds; processx expects seconds.
pdc_java_probe <- function(java, timeout) {
  processx::run(java, args = "-version", error_on_status = FALSE, env = pdc_java_environment(),
                timeout = timeout / 1000, windows_hide_window = TRUE, cleanup_tree = TRUE)
}

#' Diagnose a ProtDCal installation
#'
#' Reads and hashes the JAR, its relative manifest class-path entries (those of
#' the graphical interface may be absent), and three
#' configuration resources beside it, and runs only `java -version`. Does not
#' execute the JAR or modify the installation. `available` means these checks
#' passed, not that the engine is compatible or its results are correct. Review
#' `execution_verified` before treating any engine as ready for calculations.
#' @param engine A `protdcal_engine` object.
#' @param java Optional Java executable; by default resolve `java` on `PATH`.
#' @param timeout Java version probe timeout in milliseconds.
#' @return A `protdcal_diagnostics` list with checks, SHA-256 fingerprints,
#'   Java version output, and an explicitly false execution-verification flag.
#' @export
pdc_doctor <- function(engine, java = NULL, timeout = 10000) {
  if (!inherits(engine, "protdcal_engine") || !is.list(engine)) {
    pdc_abort("`engine` must be a protdcal_engine object.", class = "protdcal_invalid_argument")
  }
  pdc_require_scalar_character(engine$jar, "engine$jar")
  if (!is.null(java)) pdc_require_scalar_character(java, "java")
  pdc_require_scalar_numeric(timeout, "timeout")
  if (timeout <= 0) pdc_abort("`timeout` must be positive.", class = "protdcal_invalid_argument")

  jar <- normalizePath(engine$jar, winslash = "/", mustWork = FALSE)
  root <- dirname(jar)
  checks <- data.frame(check = character(), status = character(), detail = character(), stringsAsFactors = FALSE)
  files <- data.frame(role = character(), path = character(), sha256 = character(), stringsAsFactors = FALSE)
  add_check <- function(check, status, detail) {
    checks <<- rbind(checks, data.frame(check = check, status = status, detail = detail, stringsAsFactors = FALSE))
  }
  fingerprint <- function(role, path) {
    if (!file.exists(path) || dir.exists(path)) {
      add_check(role, "error", paste("Missing file:", path))
      return(invisible(NULL))
    }
    hash <- tryCatch(pdc_sha256(path), error = function(e) e)
    if (inherits(hash, "error")) {
      add_check(role, "error", paste("Cannot read file:", conditionMessage(hash)))
      return(invisible(NULL))
    }
    files <<- rbind(files, data.frame(role = role, path = normalizePath(path, winslash = "/"),
                                     sha256 = hash, stringsAsFactors = FALSE))
    add_check(role, "ok", "SHA-256 recorded")
  }

  fingerprint("jar", jar)
  manifest <- NULL
  if (file.exists(jar) && !dir.exists(jar)) {
    manifest <- tryCatch(pdc_read_manifest(jar), error = function(e) e)
    if (inherits(manifest, "error")) {
      add_check("manifest", "error", conditionMessage(manifest))
      manifest <- NULL
    } else {
      add_check("manifest", "ok", paste("Main-Class:", manifest$main_class))
      for (entry in manifest$classpath) {
        dependency <- file.path(root, entry)
        resolved <- normalizePath(dependency, winslash = "/", mustWork = FALSE)
        prefix <- paste0(normalizePath(root, winslash = "/", mustWork = FALSE), "/")
        if (.Platform$OS.type == "windows") {
          resolved <- tolower(resolved)
          prefix <- tolower(prefix)
        }
        if (!startsWith(resolved, prefix)) {
          add_check(paste0("classpath:", entry), "error", "Resolved path leaves engine directory")
        } else if (entry %in% pdc_jar_gui_libraries && !file.exists(dependency)) {
          add_check(paste0("classpath:", entry), "ok", "Absent; used only by the graphical interface")
        } else {
          fingerprint(paste0("classpath:", entry), dependency)
        }
      }
    }
  }
  for (resource in c("parameter.cfg", "groups.gdm", "PropertyIndices.idx")) {
    fingerprint(paste0("resource:", resource), file.path(root, resource))
  }

  java_path <- if (is.null(java)) unname(Sys.which("java")) else java
  java_result <- NULL
  if (!nzchar(java_path)) {
    add_check("java", "error", "Java executable not found on PATH")
  } else {
    java_result <- tryCatch(pdc_java_probe(java_path, timeout), error = function(e) e)
    if (inherits(java_result, "error")) {
      add_check("java", "error", conditionMessage(java_result))
      java_result <- NULL
    } else if (isTRUE(java_result$timeout) || is.na(java_result$status) || java_result$status != 0L) {
      add_check("java", "error", "Java version probe timed out or returned a nonzero status")
    } else {
      output <- paste(java_result$stdout, java_result$stderr, sep = "\n")
      if (!grepl('(^|[\r\n])(openjdk|java) (version )?"?[0-9]', output, ignore.case = TRUE)) {
        add_check("java", "error", "Version output was not recognized as Java")
      } else {
        add_check("java", "ok", trimws(output))
      }
    }
  }
  structure(list(available = nrow(checks) > 0L && all(checks$status == "ok"),
                 execution_verified = FALSE, engine_compatibility = "unverified",
                 jar = jar, java = java_path, java_result = java_result,
                 manifest = manifest, files = files, checks = checks),
            class = "protdcal_diagnostics")
}
