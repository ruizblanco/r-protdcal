pdc_output_error <- function(message, ...) {
  pdc_abort(message, class = "protdcal_output_error", ...)
}

pdc_expected_names <- function(value, name) {
  if (is.null(value)) return(invisible(NULL))
  if (!is.character(value) || !length(value) || anyNA(value) ||
      any(!nzchar(trimws(value))) || anyDuplicated(value)) {
    pdc_abort(sprintf("`%s` must be a nonempty character vector of unique, nonblank values.", name),
              class = "protdcal_invalid_argument", argument = name)
  }
  invisible(NULL)
}

pdc_split_tsv <- function(line) {
  # Append a nonempty field so that strsplit retains any trailing empty field.
  fields <- strsplit(paste0(line, "\t__pdc_end__"), "\t", fixed = TRUE)[[1L]]
  fields[-length(fields)]
}

pdc_parse_output_numbers <- function(tokens, numeric_style) {
  number <- if (numeric_style == "us") {
    "(?:[0-9]{1,3}(?:,[0-9]{3})+|[0-9]+)"
  } else {
    "[0-9]+"
  }
  pattern <- paste0("^[+-]?(?:", number, "(?:\\.[0-9]+)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?$")
  valid <- grepl(pattern, tokens, perl = TRUE)
  if (any(!valid)) {
    pdc_output_error("Output contains invalid or ambiguous numeric tokens.", tokens = unique(tokens[!valid]))
  }
  values <- suppressWarnings(as.numeric(if (numeric_style == "us") gsub(",", "", tokens, fixed = TRUE) else tokens))
  if (any(!is.finite(values))) {
    pdc_output_error("Output contains numeric values outside the finite double range.")
  }
  values
}

#' Read a ProtDCal protein-level output table
#'
#' Read the tab-separated protein-level table without repairing descriptor
#' names, changing row order, or guessing numeric locale. This function parses
#' existing data only; it does not validate descriptor safety or approve a
#' configuration for execution. Schema comparisons are exact and ordered when
#' supplied. Fields are literal tab-separated text; CSV-style quoting and
#' embedded tabs or newlines are not supported. The whole table is loaded into
#' memory. The caller must select the numeric style used by the engine.
#'
#' @param path Path to a protein-level output table.
#' @param numeric_style Either `us` (decimal point and optional comma thousands
#'   separators) or `plain` (decimal point, no thousands separators). Scientific
#'   notation is supported. Other locale conventions are rejected.
#' @param expected_descriptors Optional exact, ordered descriptor names.
#' @param expected_ids Optional exact, ordered protein identifiers.
#' @param expected_id_column Optional exact name of the first column.
#' @param sentinel Either `preserve` (default) or `na`. The latter converts
#'   numeric -9999 to NA. Both modes return the original tokens and a sentinel
#'   mask because -9999 is potentially ambiguous.
#' @return A `protdcal_protein_output` list with `data`, `raw_tokens`,
#'   `sentinel_mask`, and `metadata`. No statistical imputation is performed.
#' @export
read_pdc_protein_output <- function(path, numeric_style,
                                    expected_descriptors = NULL,
                                    expected_ids = NULL,
                                    expected_id_column = NULL,
                                    sentinel = "preserve") {
  pdc_require_scalar_character(path, "path")
  if (!is.character(numeric_style) || length(numeric_style) != 1L ||
      is.na(numeric_style) || !numeric_style %in% c("us", "plain")) {
    pdc_abort("`numeric_style` must be `us` or `plain`.", class = "protdcal_invalid_argument")
  }
  if (!is.character(sentinel) || length(sentinel) != 1L ||
      is.na(sentinel) || !sentinel %in% c("preserve", "na")) {
    pdc_abort("`sentinel` must be `preserve` or `na`.", class = "protdcal_invalid_argument")
  }
  pdc_expected_names(expected_descriptors, "expected_descriptors")
  pdc_expected_names(expected_ids, "expected_ids")
  if (!is.null(expected_id_column)) pdc_require_scalar_character(expected_id_column, "expected_id_column")
  if (!file.exists(path) || dir.exists(path)) {
    pdc_abort(sprintf("Output file does not exist: %s", path), class = "protdcal_file_error", path = path)
  }
  con <- file(path, open = "rb")
  prefix <- tryCatch(readBin(con, what = "raw", n = 3L), finally = close(con))
  has_bom <- identical(prefix, as.raw(c(0xef, 0xbb, 0xbf)))
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(lines) < 2L || anyNA(lines) || any(!nzchar(lines))) {
    pdc_output_error("Output must contain a header and at least one nonblank data row.", path = path)
  }
  if (startsWith(lines[[1L]], "\ufeff")) lines[[1L]] <- substring(lines[[1L]], 2L)
  headers <- pdc_split_tsv(lines[[1L]])
  if (length(headers) < 2L || any(!nzchar(trimws(headers))) ||
      any(headers != trimws(headers)) || anyDuplicated(headers)) {
    pdc_output_error("Output headers must be unpadded and contain a unique identifier column and at least one unique descriptor.", path = path)
  }
  if (!is.null(expected_id_column) && !identical(headers[[1L]], expected_id_column)) {
    pdc_output_error("Output identifier column does not match the expected name.", path = path)
  }
  if (!is.null(expected_descriptors) && !identical(headers[-1L], expected_descriptors)) {
    pdc_output_error("Output descriptor schema does not exactly match the expected order and names.", path = path)
  }
  rows <- lapply(lines[-1L], pdc_split_tsv)
  if (any(lengths(rows) != length(headers))) {
    pdc_output_error("Output contains a row with an unexpected number of fields.", path = path)
  }
  table <- do.call(rbind, rows)
  ids <- table[, 1L]
  if (any(!nzchar(trimws(ids))) || any(ids != trimws(ids)) || anyDuplicated(ids)) {
    pdc_output_error("Output protein identifiers must be nonblank, unpadded, and unique.", path = path)
  }
  if (!is.null(expected_ids) && !identical(unname(ids), expected_ids)) {
    pdc_output_error("Output protein identifiers do not exactly match the expected order and names.", path = path)
  }
  tokens <- table[, -1L, drop = FALSE]
  dimnames(tokens) <- list(NULL, headers[-1L])
  values <- matrix(pdc_parse_output_numbers(as.vector(tokens), numeric_style),
                   nrow = nrow(tokens), ncol = ncol(tokens), dimnames = dimnames(tokens))
  sentinel_mask <- values == -9999
  if (sentinel == "na") values[sentinel_mask] <- NA_real_
  data <- data.frame(ids, values, check.names = FALSE, stringsAsFactors = FALSE)
  names(data) <- headers
  structure(list(data = data, raw_tokens = tokens, sentinel_mask = sentinel_mask,
                 metadata = list(path = normalizePath(path, winslash = "/"),
                                 numeric_style = numeric_style, sentinel = sentinel, utf8_bom = has_bom,
                                 descriptor_schema_checked = !is.null(expected_descriptors),
                                 id_schema_checked = !is.null(expected_ids),
                                 id_column_checked = !is.null(expected_id_column),
                                 execution_approved = FALSE)),
            class = "protdcal_protein_output")
}
