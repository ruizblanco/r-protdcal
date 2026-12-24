# Fixed constants of the R engine, read from inst/constants/r-engine.yml when
# the package is loaded. The file is the only place where they are set; the
# code reads them with pdc_constant("section", "name").

pdc_constants_store <- new.env(parent = emptyenv())

pdc_constants_file <- function() system.file("constants", "r-engine.yml", package = "protdcal")

# Read and check a constants file; returns the store's contents.
pdc_read_constants <- function(path) {
  if (!nzchar(path) || !file.exists(path)) {
    pdc_abort("The constants file of the R engine (constants/r-engine.yml) is missing.", class = "protdcal_constants_error")
  }
  bad <- function(what) pdc_abort(sprintf("Constants file %s: %s.", path, what), class = "protdcal_constants_error")
  # YAML 1.1 reads N, Y, n, y, yes, no, ... as booleans: the file has none,
  # so they stay text (the residue codes N and Y).
  keep <- function(x) x
  raw <- yaml::read_yaml(path, handlers = list("bool#yes" = keep, "bool#no" = keep))
  text <- function(x) if (is.null(x)) "" else as.character(x)
  if (!identical(as.integer(raw$format), 1L)) bad("`format` must be 1")
  if (length(raw$version) != 1L) bad("`version` is missing")
  if (!is.list(raw$constants) || !length(raw$constants)) bad("`constants` is missing")
  values <- list()
  rows <- list()
  for (section in names(raw$constants)) {
    entries <- raw$constants[[section]]
    if (!is.list(entries) || is.null(names(entries))) bad(sprintf("section `%s` has no constants", section))
    for (name in names(entries)) {
      key <- paste(section, name, sep = "/")
      entry <- entries[[name]]
      if (!is.list(entry) || is.null(entry$value)) bad(sprintf("`%s` has no value", key))
      v <- entry$value
      if (is.list(v) && !is.null(names(v))) {
        # A map, keyed by residue type (all 20) or by element.
        if (!all(vapply(v, function(e) is.numeric(e) && length(e) == 1L, logical(1)))) {
          bad(sprintf("`%s` must map each key to one number", key))
        }
        by <- text(entry$by)
        if (identical(by, "residue")) {
          if (length(v) != 20L || !setequal(names(v), pdc_aa1)) {
            bad(sprintf("`%s` must give a number for each of the 20 residue types", key))
          }
          v <- v[pdc_aa1]
        } else if (!identical(by, "element")) {
          bad(sprintf("`%s` is a map: `by` must be `residue` or `element`", key))
        }
        v <- stats::setNames(vapply(v, as.double, numeric(1)), names(v))
      } else if (is.list(v)) {
        v <- unlist(v, use.names = FALSE)
      }
      if (is.numeric(v)) {
        v <- if (is.null(names(v))) as.double(v) else stats::setNames(as.double(v), names(v))
        if (!length(v) || any(!is.finite(v))) bad(sprintf("`%s` must be finite numbers", key))
      } else if (!is.character(v) || !length(v)) {
        bad(sprintf("`%s` must be numbers or names", key))
      }
      # Constants from a fit: `factor` or `intercept`, one per value.
      fitted <- if (is.null(entry$fitted)) character() else unlist(entry$fitted, use.names = FALSE)
      if (length(fitted) && (!is.numeric(v) || !is.null(names(v)) || length(fitted) != length(v) ||
                             !all(fitted %in% c("factor", "intercept")))) {
        bad(sprintf("`%s`: `fitted` must give `factor` or `intercept` for each value", key))
      }
      values[[key]] <- v
      rows[[key]] <- data.frame(constant = key, unit = text(entry$unit), fitted = paste(fitted, collapse = ", "),
                                source = text(entry$source), stringsAsFactors = FALSE)
    }
  }
  table <- do.call(rbind, unname(rows))
  table$value <- unname(values)
  list(values = values, table = table[, c("constant", "value", "unit", "fitted", "source")], path = path,
       version = as.character(raw$version), date = text(raw$date),
       sha256 = digest::digest(path, algo = "sha256", file = TRUE))
}

pdc_load_constants <- function(path = pdc_constants_file()) {
  read <- pdc_read_constants(path)
  for (name in names(read)) assign(name, read[[name]], envir = pdc_constants_store)
  invisible(read)
}

# One constant: pdc_constant("water", "kw") or pdc_constant("water/kw").
# Residue tables come back named by one-letter code, in the order of pdc_aa1.
pdc_constant <- function(...) {
  key <- paste(c(...), collapse = "/")
  if (is.null(pdc_constants_store$values)) pdc_load_constants()
  value <- pdc_constants_store$values[[key]]
  if (is.null(value)) pdc_abort(sprintf("Unknown constant `%s` of the R engine.", key), class = "protdcal_constants_error")
  value
}

# Unfolded areas of the residue types (D066): total, nonpolar or polar, of a
# residue with bonded neighbours on both sides (`internal`), without the
# preceding one (`chain_start`), without the following one (`chain_end`) or
# without either (`isolated`).
pdc_unfolded_areas <- function(part = c("total", "nonpolar", "polar"),
                               end = c("internal", "chain_start", "chain_end", "isolated")) {
  part <- match.arg(part)
  end <- match.arg(end)
  one <- function(component) pdc_constant("unfolded_state", if (end == "internal") component else paste0(component, "_", end))
  if (part == "total") one("nonpolar") + one("polar") else one(part)
}

# Provenance of the constants in use, recorded with every R engine result.
pdc_constants_provenance <- function() {
  if (is.null(pdc_constants_store$values)) pdc_load_constants()
  list(version = pdc_constants_store$version, sha256 = pdc_constants_store$sha256)
}

pdc_constants <- function(section = NULL) {
  if (is.null(pdc_constants_store$values)) pdc_load_constants()
  table <- pdc_constants_store$table
  if (!is.null(section)) {
    if (!is.character(section) || length(section) != 1L || is.na(section)) {
      pdc_abort("`section` must be one string.", class = "protdcal_invalid_argument", argument = "section")
    }
    sections <- sub("/.*$", "", table$constant)
    if (!section %in% sections) {
      pdc_abort(sprintf("Unknown section `%s`; the sections are %s.", section, paste(unique(sections), collapse = ", ")),
                class = "protdcal_invalid_argument")
    }
    table <- table[sections == section, , drop = FALSE]
  }
  rownames(table) <- NULL
  structure(table, file = pdc_constants_store$path, version = pdc_constants_store$version,
            sha256 = pdc_constants_store$sha256)
}

.onLoad <- function(libname, pkgname) {
  pdc_load_constants()
  invisible()
}
