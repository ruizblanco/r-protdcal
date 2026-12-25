# Check the downloaded structures of the fitting datasets against the thesis
# tables, and compare the R engine's values with the values the thesis lists.
#
# Run from the package root after fetch-structures.R and recover-segments.R
# (about 40 minutes with 5 workers; set the number of workers with the first
# argument):
#   Rscript data-raw/fitting/check-structures.R 5
#
# 1. For every dataset entry: models, chains and residues of the file, and the
#    chain whose length matches the thesis. Entries named with a domain or a
#    chain (1DIV_N, 1BNI_A, ...) use that chain when it is one; a domain uses
#    the residue range recovered by recover-segments.R (segments.csv, status
#    "range"), or has none (status "segment"). Column `fit` marks the rows
#    used by the fits: not a segment without a range, and a chain no more
#    than 6 residues longer than the thesis's length (a longer chain means
#    the thesis used a domain of it; a shorter one, unresolved residues).
#    Written to data-raw/fitting/structures/entries.csv.
# 2. The chosen chain (or range) of every usable entry, first model, is
#    written to data-raw/fitting/structures/chains/<entry>.pdb (git-ignored).
#    Modified amino acids (HETATM records named in MODRES records, such as
#    selenomethionine) become ATOM records of their parent amino acid, with
#    the parent's heavy atoms only (decision D072).
# 3. The R engine, with the constants file at unit values (fitted factors 1,
#    intercepts 0; fitting-helpers.R), calculates the per-protein terms the
#    thesis tables list, DGel under both normalizations (D073); written to
#    data-raw/fitting/structures/r-engine-terms.csv. No constant is fitted
#    here.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
source(file.path("data-raw", "fitting", "fitting-helpers.R"))
args <- commandArgs(TRUE)
workers <- if (length(args)) as.integer(args[[1L]]) else 4L
root <- file.path("data-raw", "fitting")
raw <- file.path(root, "structures", "raw")
chains_dir <- file.path(root, "structures", "chains")
dir.create(chains_dir, recursive = TRUE, showWarnings = FALSE)

read_table <- function(name) utils::read.csv(file.path(root, "thesis", name), stringsAsFactors = FALSE)
a3 <- read_table("annex03-cd4-folding-rate.csv")
a4 <- read_table("annex04-cd5-folding-rate-external.csv")
a8 <- read_table("annex08-cd2-reduced-model.csv")
a10 <- read_table("annex10-cd3-stability-external.csv")
entries <- rbind(
  data.frame(dataset = "CD-1", entry = read_table("annex02-cd1-hydrophobic.csv")$pdb, length = NA_integer_),
  data.frame(dataset = "CD-2", entry = a8$pdb, length = a8$length),
  data.frame(dataset = "CD-3", entry = a10$pdb, length = a10$length),
  data.frame(dataset = "CD-4", entry = a3$pdb, length = a3$length),
  data.frame(dataset = "CD-5", entry = a4$pdb, length = a4$length))
entries$entry <- toupper(entries$entry)
entries$pdb <- substr(entries$entry, 1L, 4L)
entries$part <- ifelse(grepl("_", entries$entry), sub("^[^_]*_", "", entries$entry), "")

standard <- pdc_aa3
# Heavy atoms of the standard amino acids (backbone N, CA, C, O, OXT for all).
side <- list(ALA = "CB", ARG = c("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"), ASN = c("CB", "CG", "OD1", "ND2"),
             ASP = c("CB", "CG", "OD1", "OD2"), CYS = c("CB", "SG"), GLN = c("CB", "CG", "CD", "OE1", "NE2"),
             GLU = c("CB", "CG", "CD", "OE1", "OE2"), GLY = character(), HIS = c("CB", "CG", "ND1", "CD2", "CE1", "NE2"),
             ILE = c("CB", "CG1", "CG2", "CD1"), LEU = c("CB", "CG", "CD1", "CD2"), LYS = c("CB", "CG", "CD", "CE", "NZ"),
             MET = c("CB", "CG", "SD", "CE"), PHE = c("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"), PRO = c("CB", "CG", "CD"),
             SER = c("CB", "OG"), THR = c("CB", "OG1", "CG2"),
             TRP = c("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
             TYR = c("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"), VAL = c("CB", "CG1", "CG2"))
heavy <- lapply(side, function(x) c("N", "CA", "C", "O", "OXT", x))
# Parents of modified amino acids without a MODRES record in these files.
parent_fallback <- c(AME = "MET")

# HETATM records of modified amino acids (MODRES, residue by residue) become
# ATOM records of the parent: residue name replaced, atoms the parent does
# not have left out, the selenium of selenomethionine renamed SD (sulphur).
standardize <- function(lines) {
  modres <- lines[startsWith(lines, "MODRES")]
  key <- paste0(substr(modres, 17L, 17L), substr(modres, 19L, 23L))
  parent <- stats::setNames(trimws(substr(modres, 25L, 27L)), key)
  het <- which(startsWith(lines, "HETATM"))
  name3 <- trimws(substr(lines[het], 18L, 20L))
  p <- unname(parent[substr(lines[het], 22L, 27L)])
  p[is.na(p)] <- unname(parent_fallback[name3[is.na(p)]])
  ok <- !is.na(p) & p %in% names(heavy)
  het <- het[ok]; p <- p[ok]; name3 <- name3[ok]
  atom <- trimws(substr(lines[het], 13L, 16L))
  se <- name3 == "MSE" & atom == "SE"
  atom[se] <- "SD"
  keep <- vapply(seq_along(atom), function(i) atom[i] %in% heavy[[p[i]]], logical(1))
  x <- lines[het]
  substr(x, 1L, 6L) <- "ATOM  "
  substr(x, 18L, 20L) <- p
  substr(x[se], 13L, 16L) <- " SD "
  substr(x[se], 77L, 78L) <- " S"
  lines[het[keep]] <- x[keep]
  lines[setdiff(het, het[keep])] <- NA_character_
  lines[!is.na(lines)]
}

inspect <- function(id) {
  lines <- readLines(file.path(raw, paste0(id, ".pdb.gz")), warn = FALSE)
  models <- max(1L, sum(startsWith(lines, "MODEL ")))
  end <- grep("^ENDMDL", lines)
  first <- if (length(end)) lines[seq_len(end[[1L]])] else lines
  het <- first[startsWith(first, "HETATM")]
  first <- standardize(c(lines[startsWith(lines, "MODRES")], first))
  first <- first[!startsWith(first, "MODRES")]
  atom <- first[startsWith(first, "ATOM  ")]
  res <- substr(atom, 18L, 20L)
  ca <- atom[substr(atom, 13L, 16L) == " CA " & substr(atom, 17L, 17L) %in% c(" ", "A")]
  chain <- substr(ca, 22L, 22L)
  counts <- table(factor(chain, levels = unique(chain)))
  modified <- unique(substr(het[substr(het, 13L, 16L) == " CA "], 18L, 20L))
  method <- sub("^EXPDTA +", "", grep("^EXPDTA", lines, value = TRUE)[1L])
  # Residues (chain + number + insertion code) of ATOM records without a CA.
  key <- substr(atom, 22L, 27L)
  no_ca <- setdiff(unique(key), substr(ca, 22L, 27L))
  list(models = models, counts = counts, residue_names = split(trimws(res), substr(atom, 22L, 22L)),
       modified = setdiff(trimws(modified), c("", standard)), method = trimws(method), lines = first, no_ca = no_ca)
}

info <- lapply(stats::setNames(nm = unique(entries$pdb)), inspect)
segments <- utils::read.csv(file.path(root, "segments.csv"), stringsAsFactors = FALSE, colClasses = c(chain = "character"))
segments <- segments[segments$status == "recovered", ]
choose <- function(e) {
  x <- info[[e$pdb]]
  counts <- x$counts
  chain <- ""; status <- "ok"
  s <- segments[segments$entry == e$entry, ]
  # A range applies to the rows of its length (1LMB: 80 residues in CD-2,
  # the whole chain of 87 in CD-4).
  whole <- nrow(s) && !is.na(e$length) && abs(s$length - e$length) > 2L
  if (whole) s <- s[0L, ]
  if (nrow(s)) {
    chain <- s$chain
    status <- "range"
  } else if (nchar(e$part) == 1L && e$part %in% names(counts)) {
    chain <- e$part
  } else if (nzchar(e$part)) {
    status <- "segment"
  } else if (length(counts) == 1L) {
    chain <- names(counts)
  } else if (!is.na(e$length) && any(abs(counts - e$length) <= 2L)) {
    chain <- names(counts)[which.min(abs(counts - e$length))]
  } else {
    chain <- names(counts)[1L]
    status <- "first chain"
  }
  n <- if (nrow(s)) s$length else if (nzchar(chain)) unname(counts[chain]) else NA_integer_
  if (status == "ok" && !is.na(e$length) && abs(n - e$length) > 2L) status <- "length"
  fit <- nzchar(chain) && (status == "range" || is.na(e$length) || n <= e$length + 6L)
  # Nonstandard residues of the chosen chain (other chains may be DNA or RNA).
  nonstandard <- if (nzchar(chain)) setdiff(unique(x$residue_names[[chain]]), standard) else character()
  if (length(nonstandard)) status <- paste(status, "nonstandard")
  without_ca <- if (nzchar(chain)) sum(substr(x$no_ca, 1L, 1L) == chain) else NA_integer_
  data.frame(file = if (whole) paste0(e$entry, "_chain") else e$entry,
             chain = chain, residues = n, status = status, fit = fit && !length(nonstandard),
             range = if (nrow(s)) sprintf("%d-%d", s$first, s$last) else "", models = x$models, method = x$method,
             chains = paste(sprintf("%s:%d", ifelse(names(counts) == " ", "_", names(counts)), as.integer(counts)), collapse = " "),
             nonstandard = paste(nonstandard, collapse = " "), modified = paste(x$modified, collapse = " "),
             residues_without_ca = without_ca)
}
checked <- cbind(entries, do.call(rbind, lapply(split(entries, seq_len(nrow(entries))), choose)))
rownames(checked) <- NULL
utils::write.csv(checked, file.path(root, "structures", "entries.csv"), row.names = FALSE)
print(table(checked$dataset, checked$status))

# Chain files of the usable entries (same entry in two datasets: one file).
# Residues without a CA atom are left out: the R engine's distance terms
# need one per residue. Alternate locations are resolved here (the first one
# listed for every atom, column blanked), so that the chain files do not
# depend on the reader.
usable <- checked[nzchar(checked$chain) & !grepl("nonstandard", checked$status), ]
usable <- usable[!duplicated(usable$file), ]
for (k in seq_len(nrow(usable))) {
  x <- info[[usable$pdb[k]]]$lines
  keep <- startsWith(x, "ATOM  ") & substr(x, 22L, 22L) == usable$chain[k] &
    !substr(x, 22L, 27L) %in% info[[usable$pdb[k]]]$no_ca
  if (nzchar(usable$range[k])) {
    bounds <- as.integer(strsplit(usable$range[k], "-")[[1L]])
    number <- suppressWarnings(as.integer(substr(x, 23L, 26L)))
    keep <- keep & !is.na(number) & number >= bounds[1L] & number <= bounds[2L]
  }
  ss <- grepl("^(HELIX |SHEET |TURN  )", x)
  atoms <- x[keep]
  atoms <- atoms[!duplicated(paste(substr(atoms, 13L, 16L), substr(atoms, 22L, 27L)))]
  substr(atoms, 17L, 17L) <- " "
  writeLines(c(x[ss], atoms, "END"), file.path(chains_dir, paste0(usable$file[k], ".pdb")))
}

# R engine terms (no fit) at unit constants. Sums from the means (Ar) times
# the residues.
unit_constants()
el_norm <- engine_el_norm()
proj <- pdc_project(c("DGel", "DGLJ", "DGtor", "DA", "DAnp", "DGw", "Gw(F)", "Gw(U)", "lnFD"), invariants = "Ar",
                    functions = c("DGconf", "DGwat", "DGpack", "DGHBd"), input = "pdb")
files <- file.path(chains_dir, paste0(usable$file, ".pdb"))
# Results are cached by the MD5 of the chain file (structures/terms-cache.rds),
# so that a rerun calculates only new or changed chains and an interrupted
# run resumes; batches of 100 files, a batch that fails is calculated file by
# file, and a file that fails is reported in `error`. Entries record the
# electrostatic normalization of the package (entries without it predate the
# square of the mean radius); delete the cache after any other change of the
# package's terms.
cache_path <- file.path(root, "structures", "terms-cache.rds")
cache <- if (file.exists(cache_path)) readRDS(cache_path) else NULL
if (!is.null(cache) && is.null(cache$el_norm)) cache$el_norm <- "meansq"
cache <- cache[cache$el_norm == el_norm, ]
md5 <- unname(tools::md5sum(files))
one <- function(f, w) tryCatch(pdc_calculate(f, project = proj, workers = w), error = function(e) conditionMessage(e))
calculate <- function(batch) {
  x <- one(batch, workers)
  if (is.data.frame(x)) return(x)
  rows <- lapply(batch, one, w = 1L)
  template <- Filter(is.data.frame, rows)[[1L]][0, ]
  do.call(rbind, lapply(seq_along(batch), function(k) {
    if (is.data.frame(rows[[k]])) return(rows[[k]])
    message(basename(batch[k]), ": ", rows[[k]])
    template[1L, "id"] <- basename(batch[k])
    template
  }))
}
todo <- which(!md5 %in% cache$md5)
batches <- split(todo, ceiling(seq_along(todo) / 100))
for (b in seq_along(batches)) {
  x <- calculate(files[batches[[b]]])
  x$md5 <- md5[batches[[b]]]
  x$el_norm <- el_norm
  cache <- rbind(cache, x)
  saveRDS(cache, cache_path)
  message("batch ", b, " of ", length(batches), " done")
}
values <- cache[match(md5, cache$md5), ]
values$id <- basename(files)
usable$error <- ifelse(is.na(values$DGconf), "calculation failed", "")
n <- usable$residues
sum_of <- function(index) values[[paste0(index, "_NO_PRT_Ar")]] * n
ratio <- vapply(files, function(f) radius_ratio(pdc_read_pdb(f)[[1L]]$structure$backbone$CA), 1.0, USE.NAMES = FALSE)
el <- dgel_both(sum_of("DGel"), ratio, el_norm)
terms <- data.frame(file = usable$file, residues = n, radius_ratio = ratio,
                    DGconf = values$DGconf, DGel_meansq = el$meansq, DGel_sqmean = el$sqmean, DGLJ = sum_of("DGLJ"),
                    DGtor = sum_of("DGtor"),
                    DGHBd = values$DGHBd, DGpack = values$DGpack, DA = sum_of("DA"), DAnp = sum_of("DAnp"),
                    DGw = sum_of("DGw"), GwF = sum_of("Gw(F)"), GwU = sum_of("Gw(U)"), DGwat = values$DGwat,
                    mean_lnFD = values$lnFD_NO_PRT_Ar, error = usable$error)
utils::write.csv(terms, file.path(root, "structures", "r-engine-terms.csv"), row.names = FALSE)
cat(nrow(terms), "entries calculated\n")
