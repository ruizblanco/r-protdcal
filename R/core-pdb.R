# PDB input for the R engine.
#
# What is read: ATOM records of the first model (HETATM records, waters and
# ligands, are ignored); for alternate locations the first one listed in each
# residue; the
# secondary structure from HELIX, SHEET and TURN records. The protein
# identifier is the file name, as in ProtDCal 4.0 output tables.

pdc_pdb_error <- function(message, path, ...) {
  pdc_abort(message, class = c("protdcal_invalid_structure", "protdcal_input_error"), path = path, ...)
}

pdc_pdb_field <- function(lines, first, last) substring(lines, first, last)

pdc_pdb_atoms <- function(lines, path) {
  end <- grep("^ENDMDL", lines)
  if (length(end)) lines <- lines[seq_len(end[[1L]])]
  atoms <- lines[startsWith(lines, "ATOM  ")]
  if (!length(atoms)) pdc_pdb_error("The PDB file contains no ATOM records.", path)
  atoms <- formatC(atoms, width = -80L)
  alt <- pdc_pdb_field(atoms, 17L, 17L)
  res_key <- pdc_pdb_field(atoms, 22L, 27L)
  name <- trimws(pdc_pdb_field(atoms, 13L, 16L))
  # Alternate locations: every residue keeps its atoms without one and those
  # of the first location listed in the residue (one conformer per residue,
  # whether or not its first atom has a location), each atom once.
  located <- alt != " "
  chosen <- alt[located][match(res_key, res_key[located])]
  keep <- !located | alt == chosen
  keep <- keep & !duplicated(ifelse(keep, paste(res_key, name), NA_character_), incomparables = NA_character_)
  atoms <- atoms[keep]
  df <- data.frame(
    name = trimws(pdc_pdb_field(atoms, 13L, 16L)),
    res_name = trimws(pdc_pdb_field(atoms, 18L, 20L)),
    chain = pdc_pdb_field(atoms, 22L, 22L),
    res_seq = suppressWarnings(as.integer(pdc_pdb_field(atoms, 23L, 26L))),
    icode = pdc_pdb_field(atoms, 27L, 27L),
    x = suppressWarnings(as.numeric(pdc_pdb_field(atoms, 31L, 38L))),
    y = suppressWarnings(as.numeric(pdc_pdb_field(atoms, 39L, 46L))),
    z = suppressWarnings(as.numeric(pdc_pdb_field(atoms, 47L, 54L))),
    element = toupper(trimws(pdc_pdb_field(atoms, 77L, 78L))),
    stringsAsFactors = FALSE)
  if (anyNA(df$res_seq) || anyNA(df$x) || anyNA(df$y) || anyNA(df$z)) {
    pdc_pdb_error("ATOM records with unreadable residue numbers or coordinates.", path)
  }
  # Element from the atom name when columns 77-78 do not hold one: they are
  # empty, or hold the record serial of old files (1FNF1885).
  missing <- !grepl("^[A-Z]{1,2}$", df$element)
  df$element[missing] <- substr(gsub("[^A-Z]", "", toupper(df$name[missing])), 1L, 1L)
  df
}

# Residue ranges of HELIX, SHEET and TURN records as (chain, seq, icode) keys.
pdc_pdb_ss_ranges <- function(lines) {
  spec <- list(
    H = list(tag = "^HELIX ", c1 = 20L, s1 = c(22L, 25L), i1 = 26L, c2 = 32L, s2 = c(34L, 37L), i2 = 38L),
    E = list(tag = "^SHEET ", c1 = 22L, s1 = c(23L, 26L), i1 = 27L, c2 = 33L, s2 = c(34L, 37L), i2 = 38L),
    T = list(tag = "^TURN  ", c1 = 20L, s1 = c(21L, 24L), i1 = 25L, c2 = 31L, s2 = c(32L, 35L), i2 = 36L))
  out <- list()
  for (type in names(spec)) {
    s <- spec[[type]]
    rec <- formatC(grep(s$tag, lines, value = TRUE), width = -80L)
    if (!length(rec)) next
    out[[type]] <- data.frame(
      type = type,
      chain1 = substring(rec, s$c1, s$c1), seq1 = as.integer(substring(rec, s$s1[1L], s$s1[2L])), icode1 = substring(rec, s$i1, s$i1),
      chain2 = substring(rec, s$c2, s$c2), seq2 = as.integer(substring(rec, s$s2[1L], s$s2[2L])), icode2 = substring(rec, s$i2, s$i2),
      stringsAsFactors = FALSE)
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Secondary-structure records resolved to residue rows. ProtDCal 4.0 builds
# each group by concatenating the ranges of its records (a residue listed in
# two SHEET records counts twice) and skips a record whose first or last
# residue does not exist. Records of a blank chain never match in 4.0 (D033);
# here they do.
pdc_pdb_ss_records <- function(residues, ranges) {
  empty <- data.frame(type = character(), from = integer(), to = integer())
  if (is.null(ranges)) return(empty)
  key <- paste(residues$chain, residues$res_seq, residues$icode)
  from <- match(paste(ranges$chain1, ranges$seq1, ranges$icode1), key)
  to <- match(paste(ranges$chain2, ranges$seq2, ranges$icode2), key)
  ok <- !is.na(from) & !is.na(to) & from <= to
  data.frame(type = ranges$type[ok], from = from[ok], to = to[ok], stringsAsFactors = FALSE)
}

pdc_pdb_dihedral <- function(p1, p2, p3, p4) {
  b1 <- p2 - p1
  b2 <- p3 - p2
  b3 <- p4 - p3
  cross <- function(a, b) cbind(a[, 2] * b[, 3] - a[, 3] * b[, 2], a[, 3] * b[, 1] - a[, 1] * b[, 3], a[, 1] * b[, 2] - a[, 2] * b[, 1])
  n1 <- cross(b1, b2)
  n2 <- cross(b2, b3)
  m1 <- cross(n1, b2 / sqrt(rowSums(b2^2)))
  x <- rowSums(n1 * n2)
  y <- rowSums(m1 * n2)
  -atan2(y, x) * 180 / pi
}

pdc_read_pdb_file <- function(path) {
  lines <- readLines(path, warn = FALSE)
  atoms <- pdc_pdb_atoms(lines, path)
  key <- paste(atoms$chain, atoms$res_seq, atoms$icode, sep = "\r")
  first <- !duplicated(key)
  residues <- atoms[first, c("res_name", "chain", "res_seq", "icode")]
  atoms$residue <- match(key, key[first])
  code <- pdc_aa1[match(residues$res_name, pdc_aa3)]
  if (anyNA(code)) {
    pdc_pdb_error(sprintf("Non-standard residues in ATOM records: %s.", paste(unique(residues$res_name[is.na(code)]), collapse = ", ")),
                  path)
  }
  ss <- pdc_pdb_ss_records(residues, pdc_pdb_ss_ranges(lines))
  coord <- function(atom) {
    rows <- match(seq_len(nrow(residues)), atoms$residue[atoms$name == atom])
    m <- as.matrix(atoms[atoms$name == atom, c("x", "y", "z")])[rows, , drop = FALSE]
    rownames(m) <- NULL
    m
  }
  backbone <- list(N = coord("N"), CA = coord("CA"), C = coord("C"), O = coord("O"))
  rownames(atoms) <- NULL
  pdc_protein(basename(path), code, residues$chain,
              structure = list(atoms = atoms, residue_number = residues$res_seq, icode = residues$icode,
                               secondary = ss, backbone = backbone))
}

#' @export
pdc_read_pdb <- function(paths) {
  if (!is.character(paths) || !length(paths) || anyNA(paths)) {
    pdc_abort("`paths` must name PDB files or one directory.", class = "protdcal_invalid_argument")
  }
  if (length(paths) == 1L && dir.exists(paths)) {
    paths <- sort(list.files(paths, pattern = "\\.(pdb|ent)$", ignore.case = TRUE, full.names = TRUE))
    if (!length(paths)) pdc_abort("The directory contains no PDB files.", class = "protdcal_file_error")
  }
  missing <- !file.exists(paths)
  if (any(missing)) pdc_abort(sprintf("File not found: %s", paths[missing][[1L]]), class = "protdcal_file_error")
  proteins <- lapply(paths, pdc_read_pdb_file)
  ids <- vapply(proteins, `[[`, "", "id")
  pdc_check_ids(ids)
  structure(stats::setNames(proteins, ids), class = "pdc_proteins")
}
