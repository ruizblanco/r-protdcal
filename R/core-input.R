# Protein input for the R engine: sequences and FASTA files. Structures are
# read by R/core-pdb.R into the same kind of object.
#
# A protein is a list with
#   id        identifier (FASTA header after ">", or PDB file name)
#   residues  one-letter codes, in sequence order
#   chain     chain label of every residue ("" for sequences)
#   structure NULL for sequences; atoms and residue geometry for structures

pdc_protein <- function(id, residues, chain = rep("", length(residues)), structure = NULL) {
  structure(list(id = id, residues = residues, chain = chain, structure = structure), class = "pdc_protein")
}

pdc_sequence_error <- function(message, ids = NULL) {
  pdc_abort(message, class = c("protdcal_invalid_sequences", "protdcal_input_error"), ids = ids)
}

pdc_check_ids <- function(ids) {
  if (is.null(ids) || anyNA(ids) || any(!grepl("^[!-~]([ -~]*[!-~])?\\z", ids, perl = TRUE, useBytes = TRUE))) {
    pdc_sequence_error("Protein identifiers must be non-empty printable ASCII text without tabs or surrounding spaces.")
  }
  if (anyDuplicated(ids)) {
    pdc_sequence_error("Protein identifiers must be unique.", ids = unique(ids[duplicated(ids)]))
  }
  invisible(ids)
}

# A named character vector of sequences, checked for both engines: unique
# printable identifiers and the 20 standard residues in upper case.
pdc_check_sequences <- function(sequences) {
  if (!is.character(sequences) || !length(sequences) || anyNA(sequences)) {
    pdc_sequence_error("Sequences must be a non-empty named character vector.")
  }
  pdc_check_ids(names(sequences))
  bad <- !grepl("^[ACDEFGHIKLMNPQRSTVWY]+\\z", sequences, perl = TRUE, useBytes = TRUE)
  if (any(bad)) {
    pdc_sequence_error(paste("Sequences may contain only the 20 standard residues in upper case",
                             "(X, B, Z, U and lower case are not accepted)."), ids = names(sequences)[bad])
  }
  invisible(sequences)
}

# Named character vector of sequences -> list of proteins.
pdc_proteins_from_sequences <- function(sequences) {
  pdc_check_sequences(sequences)
  proteins <- lapply(seq_along(sequences), function(i) {
    pdc_protein(names(sequences)[[i]], strsplit(sequences[[i]], "", fixed = TRUE)[[1L]])
  })
  structure(proteins, names = names(sequences), class = "pdc_proteins")
}

#' Read sequences from FASTA files
#'
#' Each record's identifier is its header line after `>`, verbatim, as in
#' ProtDCal. Sequences may be wrapped over several lines.
#'
#' @param paths FASTA files, or one directory whose `.fasta`, `.fa`, `.faa`
#'   and `.txt` files are read in alphabetical order.
#' @return A named character vector of sequences.
#' @export
pdc_read_fasta <- function(paths) {
  if (!is.character(paths) || !length(paths) || anyNA(paths)) {
    pdc_abort("`paths` must name FASTA files or one directory.", class = "protdcal_invalid_argument")
  }
  if (length(paths) == 1L && dir.exists(paths)) {
    paths <- sort(list.files(paths, pattern = "\\.(fasta|fa|faa|txt)$", ignore.case = TRUE, full.names = TRUE))
  }
  missing <- paths[!file.exists(paths) | dir.exists(paths)]
  if (length(missing)) pdc_abort(sprintf("FASTA file not found: %s", missing[[1L]]), class = "protdcal_file_error")
  ids <- character()
  sequences <- character()
  for (path in paths) {
    lines <- sub("\r$", "", readLines(path, warn = FALSE))
    lines <- lines[nzchar(trimws(lines))]
    header <- startsWith(lines, ">")
    if (length(lines) && !header[[1L]]) {
      pdc_sequence_error(sprintf("%s does not start with a FASTA header line.", path))
    }
    record <- cumsum(header)
    for (r in unique(record)) {
      block <- lines[record == r]
      ids <- c(ids, substring(block[[1L]], 2L))
      sequences <- c(sequences, paste(gsub("[[:space:]]", "", block[-1L]), collapse = ""))
    }
  }
  empty <- !nzchar(sequences)
  if (any(empty)) pdc_sequence_error("FASTA records without a sequence.", ids = ids[empty])
  stats::setNames(sequences, ids)
}

# Any supported input -> pdc_proteins.
pdc_as_proteins <- function(x) {
  if (inherits(x, "pdc_proteins")) return(x)
  if (inherits(x, "pdc_protein")) return(structure(list(x), names = x$id, class = "pdc_proteins"))
  if (is.character(x) && !is.null(names(x))) return(pdc_proteins_from_sequences(x))
  if (is.character(x)) {
    is_pdb <- grepl("\\.(pdb|ent)$", x, ignore.case = TRUE) | (length(x) == 1L && dir.exists(x) &&
      length(list.files(x, pattern = "\\.(pdb|ent)$", ignore.case = TRUE)) > 0L)
    if (all(is_pdb)) return(pdc_read_pdb(x))
    if (!any(is_pdb)) return(pdc_proteins_from_sequences(pdc_read_fasta(x)))
  }
  pdc_abort(paste("Input must be a named character vector of sequences, FASTA files, PDB files,",
                  "a directory, or proteins read with pdc_read_pdb()."), class = "protdcal_invalid_argument")
}
