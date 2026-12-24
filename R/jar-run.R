# Public sequence-only runner (checkpoint C04): a table is returned only after
# the output has been reconciled with the plan (NATIVE_CONTRACT.md section 12).

pdc_run_table <- "request/request_Prot.txt"
pdc_run_log <- "request/request.log"
# ProtDCal 4.5 always writes the residue table as well (NATIVE_CONTRACT.md,
# section 13): one column per index, with the residue values of an IDL run
# unmodified (labelled INDEX_NO) and those of a project with the project's
# modifier (INDEX_<modifier>).
pdc_run_residues <- "request/request_AA.txt"

# Every failure carries the raw run, so that nothing has to be repeated to
# diagnose it. No failure returns a table.
pdc_run_error <- function(run, message, class, ...) {
  pdc_abort(paste(message, "No table is returned; the raw run is in the `run` field of this condition."),
            class = c(class, "protdcal_run_error"), run = run, ...)
}

# Nonblank lines of engine text, whatever bytes it holds.
pdc_text_lines <- function(text, trim = TRUE) {
  if (is.raw(text)) text <- rawToChar(text[text != as.raw(0L)])
  text <- iconv(paste(text, collapse = "\n"), "UTF-8", "UTF-8", sub = "byte")
  lines <- strsplit(text, "[\r\n]+")[[1L]]
  lines <- lines[nzchar(trimws(lines))]
  if (trim) trimws(lines) else lines
}

# A success message proves nothing, but its absence, a nonzero status or any
# message on stderr or in the run log always means failure.
pdc_check_engine_messages <- function(run) {
  out <- pdc_text_lines(run$stdout)
  messages <- c(pdc_text_lines(run$stderr), pdc_text_lines(run$files[[pdc_run_log]]))
  expected <- c("Parameters configuration has been loaded correctly.",
                sprintf("%d proteins will be processed....", length(run$plan$sequences)),
                "*** Calculations for these configurations concluded correctly ***")
  missing <- setdiff(expected, out)
  if (isTRUE(run$status == 0L) && !length(messages) && !length(missing)) return(invisible(NULL))
  if (any(grepl("OutOfMemoryError", messages, fixed = TRUE))) {
    pdc_run_error(run, sprintf("The engine ran out of memory (limit %d MB). Increase `memory_mb` or run fewer sequences.",
                               run$plan$limits$memory_mb),
                  class = c("protdcal_out_of_memory", "protdcal_engine_failure"), messages = messages)
  }
  reason <- if (length(messages)) {
    paste("it reported:", messages[[1L]])
  } else if (!isTRUE(run$status == 0L)) {
    sprintf("it ended with status %s without a message, as when it is stopped from outside.", format(run$status))
  } else {
    paste("its messages lack the line:", missing[[1L]])
  }
  pdc_run_error(run, paste("The engine failed:", reason), class = "protdcal_engine_failure", messages = messages)
}

# Compare the table with the plan to explain a refusal by the strict reader.
pdc_output_differences <- function(plan, bytes) {
  rows <- lapply(pdc_text_lines(bytes, trim = FALSE), pdc_split_tsv)
  header <- if (length(rows)) rows[[1L]][-1L] else character()
  ids <- vapply(rows[-1L], `[[`, character(1), 1L)
  list(missing_descriptors = setdiff(plan$descriptors, header),
       unexpected_descriptors = setdiff(header, plan$descriptors),
       missing_ids = setdiff(names(plan$sequences), ids),
       unexpected_ids = setdiff(ids, names(plan$sequences)),
       malformed_ids = ids[lengths(rows[-1L]) != length(header) + 1L])
}

# The residue table must be whole: a two-line banner, a header, and one row per
# residue, in input order, named <id>_A_<residue>_<position>.
pdc_check_residue_table <- function(run) {
  bytes <- run$files[[pdc_run_residues]]
  refuse <- function(reason) {
    pdc_run_error(run, paste("The residue table is", reason), class = c("protdcal_incomplete_output", "protdcal_output_error"))
  }
  if (any(bytes == as.raw(0L)) || !identical(utils::tail(bytes, 2L), charToRaw("\r\n"))) refuse("cut or damaged.")
  # The banner and header end in LF, the rows in CRLF.
  lines <- strsplit(rawToChar(bytes), "\r?\n")[[1L]]
  sequences <- run$plan$sequences
  residues <- strsplit(unname(sequences), "", fixed = TRUE)
  expected <- unlist(Map(function(id, letters) {
    paste(id, "A", pdc_aa3[match(letters, pdc_aa1)], seq_along(letters), sep = "_")
  }, names(sequences), residues), use.names = FALSE)
  if (length(lines) != length(expected) + 3L || !startsWith(lines[[1L]], "****") || !startsWith(lines[[3L]], "AA\t")) {
    refuse(sprintf("incomplete: %d rows for %d residues.", max(0L, length(lines) - 3L), length(expected)))
  }
  rows <- strsplit(lines[-(1:3)], "\t", fixed = TRUE)
  width <- length(strsplit(lines[[3L]], "\t", fixed = TRUE)[[1L]])
  ids <- vapply(rows, `[[`, character(1), 1L)
  if (!identical(ids, expected) || any(lengths(rows) != width)) refuse("incomplete or out of order.")
  invisible(NULL)
}

# The residue table as numbers: one row per residue (protein, position and
# residue type) and one column per index of the request, named as the engine
# names it. An IDL run gives consecutive tags of one index one column and
# unmodified values (INDEX_NO); a project gives one column per index with its
# modifier. Columns repeated by the IDL hold the same values and are given
# once. A header that differs from these rules is refused.
pdc_read_residue_table <- function(run, sentinel) {
  plan <- run$plan
  lines <- strsplit(rawToChar(run$files[[pdc_run_residues]]), "\r?\n")[[1L]]
  header <- pdc_split_tsv(lines[[3L]])[-1L]
  index <- sub("_.*$", "", plan$descriptors)
  expected <- if (identical(names(plan$request), "tags")) {
    paste0(rle(index)$values, "_NO")
  } else {
    paste(unique(index), plan$request$modifier, sep = "_")
  }
  if (!identical(header, expected)) {
    pdc_run_error(run, sprintf("The residue table has the columns %s instead of %s.", paste(header, collapse = ", "),
                               paste(expected, collapse = ", ")), class = "protdcal_output_error")
  }
  rows <- lapply(lines[-(1:3)], pdc_split_tsv)
  tokens <- matrix(unlist(lapply(rows, `[`, -1L), use.names = FALSE), ncol = length(header), byrow = TRUE)
  values <- tryCatch(matrix(pdc_parse_output_numbers(tokens, "us"), ncol = length(header)),
                     protdcal_output_error = function(e) {
                       pdc_run_error(run, paste("The residue table", conditionMessage(e)), class = "protdcal_output_error",
                                     parent = e)
                     })
  if (sentinel == "na") values[values == -9999] <- NA_real_
  keep <- !duplicated(header)
  letters <- strsplit(unname(plan$sequences), "", fixed = TRUE)
  out <- data.frame(id = rep(names(plan$sequences), lengths(letters)),
                    position = unlist(lapply(lengths(letters), seq_len), use.names = FALSE),
                    residue = unlist(letters, use.names = FALSE), stringsAsFactors = FALSE)
  out <- cbind(out, as.data.frame(values[, keep, drop = FALSE], stringsAsFactors = FALSE))
  names(out) <- c("id", "position", "residue", header[keep])
  out
}

pdc_check_table <- function(run, sentinel) {
  if (!setequal(names(run$files), c(pdc_run_table, pdc_run_log, pdc_run_residues))) {
    pdc_run_error(run, sprintf("The engine did not write exactly the expected files (found: %s).",
                               if (length(run$files)) paste(names(run$files), collapse = ", ") else "none"),
                  class = "protdcal_output_files")
  }
  pdc_check_residue_table(run)
  bytes <- run$files[[pdc_run_table]]
  path <- tempfile("pdc-table-")
  on.exit(unlink(path), add = TRUE)
  writeBin(bytes, path)
  tryCatch({
    # Rows are written one by one: a cut inside the last number of the last row
    # would otherwise look like a complete table.
    if (any(bytes == as.raw(0L)) || !identical(utils::tail(bytes, 2L), charToRaw("\r\n"))) {
      pdc_output_error("The output table is cut or damaged.")
    }
    read_pdc_protein_output(path, "us", expected_descriptors = run$plan$descriptors,
                            expected_ids = names(run$plan$sequences), expected_id_column = "FASTA_NAME",
                            sentinel = sentinel)
  }, protdcal_output_error = function(e) {
    found <- pdc_output_differences(run$plan, bytes)
    found <- found[lengths(found) > 0L]
    detail <- vapply(names(found), function(name) {
      sprintf(" %s: %s.", gsub("_", " ", name), paste(utils::head(found[[name]], 5L), collapse = ", "))
    }, character(1))
    incomplete <- any(c("missing_descriptors", "missing_ids", "malformed_ids") %in% names(found))
    pdc_run_error(run, paste0(conditionMessage(e), paste(detail, collapse = "")),
                  class = c(if (incomplete) "protdcal_incomplete_output", "protdcal_output_error"),
                  differences = found, parent = e)
  })
}

# ProtDCal's kurtosis depends on the order of the values and is not the
# standard statistic (docs/tables/legacy.Rmd). The values are returned unchanged;
# the warning only says that they are not what their name promises. It comes
# once per call, and only with a verified table.
pdc_warn_kurtosis <- function(descriptors) {
  kurtosis <- descriptors[sub(".*_", "", descriptors) == "K"]
  if (!length(kurtosis)) return(invisible(NULL))
  shown <- paste(utils::head(kurtosis, 3L), collapse = ", ")
  if (length(kurtosis) > 3L) shown <- sprintf("%s and %d more", shown, length(kurtosis) - 3L)
  message <- paste0(
    "The kurtosis `K` of ProtDCal 4.0 and 4.5 is not a kurtosis (", shown, "). The engine sums squared running totals ",
    "instead of fourth powers, so the value grows with about the square of the group size, depends on the order ",
    "of residue types, and hardly reflects the shape of the distribution; groups of more than 1,292 residues are further ",
    "corrupted by integer overflow. The values are returned as the engine calculated them. See ?pdc_run.")
  warning(structure(class = c("protdcal_kurtosis_warning", "protdcal_warning", "warning", "condition"),
                    list(message = message, call = NULL, descriptors = kurtosis)))
  invisible(NULL)
}

pdc_provenance <- function(run, started, elapsed) {
  plan <- run$plan
  sha <- function(x) digest::digest(x, algo = "sha256", serialize = FALSE)
  list(package_version = as.character(utils::packageVersion("protdcal")), catalog_version = plan$catalog,
       engine = plan$engine, request = plan$request, descriptors = plan$descriptors, settings = plan$settings,
       resources = plan$resources, limits = plan$limits,
       input_sha256 = vapply(pdc_render_inputs(plan), sha, character(1)),
       output_sha256 = sha(run$files[[pdc_run_table]]), residue_sha256 = sha(run$files[[pdc_run_residues]]),
       started = started, elapsed_seconds = elapsed)
}

# `...` reaches pdc_execute_plan() and exists for tests only.
pdc_run_plan <- function(plan, sentinel = "preserve", ...) {
  if (!is.character(sentinel) || length(sentinel) != 1L || !sentinel %in% c("preserve", "na")) {
    pdc_abort("`sentinel` must be `preserve` or `na`.", class = "protdcal_invalid_argument", argument = "sentinel")
  }
  started <- Sys.time()
  run <- pdc_execute_plan(plan, ...)
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  pdc_check_engine_messages(run)
  table <- pdc_check_table(run, sentinel)
  pdc_warn_kurtosis(run$plan$descriptors)
  structure(list(data = table$data, raw_tokens = table$raw_tokens, sentinel_mask = table$sentinel_mask,
                 sentinel = sentinel, residues = pdc_read_residue_table(run, sentinel),
                 provenance = pdc_provenance(run, started, elapsed)),
            class = "protdcal_result")
}

pdc_run_request <- function(tags, project) {
  if (is.null(tags) == is.null(project)) {
    pdc_plan_error("Supply either `tags` or `project`, not both.", argument = "tags")
  }
  if (is.null(project)) return(list(tags = tags))
  if (!is.list(project) || is.null(names(project))) {
    pdc_plan_error("`project` must be a named list.", argument = "project")
  }
  defaults <- list(modifier = "NO", bins = 50L)
  c(project, defaults[setdiff(names(defaults), names(project))])
}

#' Calculate sequence descriptors with an external ProtDCal engine
#'
#' The help page is maintained by hand in man/pdc_run.Rd.
#' @export
pdc_run <- function(sequences, tags = NULL, project = NULL, engine = pdc_engine(), java = NULL, decimals = 3,
                    geometric_zero = 0, harmonic_zero = 0, properties = list(), groups = list(),
                    sentinel = "preserve", timeout = 600, memory_mb = 1024) {
  if (is.character(properties)) properties <- pdc_jar_properties(pdc_read_properties(properties))
  plan <- pdc_plan(sequences, pdc_run_request(tags, project), engine, java = java, decimals = decimals,
                   geometric_zero = geometric_zero, harmonic_zero = harmonic_zero, properties = properties,
                   groups = groups, timeout = timeout, memory_mb = memory_mb)
  pdc_run_plan(plan, sentinel)
}

#' @export
print.protdcal_result <- function(x, ...) {
  cat(sprintf("<ProtDCal result: %d proteins x %d descriptors>\n", nrow(x$raw_tokens), ncol(x$raw_tokens)))
  cat(sprintf("Undefined values (-9999): %d%s\n", sum(x$sentinel_mask), if (x$sentinel == "na") ", shown as NA" else ""))
  cat("Table in $data; residue values in $residues; engine, settings and file fingerprints in $provenance.\n")
  invisible(x)
}
