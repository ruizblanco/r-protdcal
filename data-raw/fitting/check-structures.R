# Check the downloaded structures of the fitting datasets against the thesis
# tables, and compare the R engine's values with the values the thesis lists.
#
# Run from the package root after fetch-structures.R (about 30 minutes with
# 4 workers; set the number of workers with the first argument):
#   Rscript data-raw/fitting/check-structures.R 4
#
# 1. For every dataset entry: models, chains and residues of the file, and the
#    chain whose length matches the thesis. Entries named with a domain or a
#    chain (1DIV_N, 1BNI_A, ...) use that chain when it is one; a domain needs
#    a residue range, which the thesis does not give (status "segment").
#    Written to data-raw/fitting/structures/entries.csv.
# 2. The chosen chain of every usable entry, first model, ATOM records, is
#    written to data-raw/fitting/structures/chains/<entry>.pdb (git-ignored).
# 3. The R engine, with the constants of the constants file (fitted factors
#    1, intercepts 0), calculates the per-protein terms the thesis tables
#    list; written to data-raw/fitting/structures/r-engine-terms.csv. No
#    constant is fitted here.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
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
inspect <- function(id) {
  lines <- readLines(file.path(raw, paste0(id, ".pdb.gz")), warn = FALSE)
  models <- max(1L, sum(startsWith(lines, "MODEL ")))
  end <- grep("^ENDMDL", lines)
  first <- if (length(end)) lines[seq_len(end[[1L]])] else lines
  atom <- first[startsWith(first, "ATOM  ")]
  het <- first[startsWith(first, "HETATM")]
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
choose <- function(e) {
  x <- info[[e$pdb]]
  counts <- x$counts
  chain <- ""; status <- "ok"
  if (nchar(e$part) == 1L && e$part %in% names(counts)) {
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
  n <- if (nzchar(chain)) unname(counts[chain]) else NA_integer_
  if (status == "ok" && !is.na(e$length) && abs(n - e$length) > 2L) status <- "length"
  # Nonstandard residues of the chosen chain (other chains may be DNA or RNA).
  nonstandard <- if (nzchar(chain)) setdiff(unique(x$residue_names[[chain]]), standard) else character()
  if (length(nonstandard)) status <- paste(status, "nonstandard")
  without_ca <- if (nzchar(chain)) sum(substr(x$no_ca, 1L, 1L) == chain) else NA_integer_
  data.frame(chain = chain, residues = n, status = status, models = x$models, method = x$method,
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
# need one per residue. Alternate locations are resolved here, keeping the
# first one listed for every atom and blanking the column: the package's
# reader drops the alternate atoms of a residue whose first atom has none
# (its CA included), which would leave gaps in 356 of these chains.
usable <- checked[nzchar(checked$chain) & !grepl("nonstandard", checked$status), ]
usable <- usable[!duplicated(usable$entry), ]
for (k in seq_len(nrow(usable))) {
  x <- info[[usable$pdb[k]]]$lines
  keep <- startsWith(x, "ATOM  ") & substr(x, 22L, 22L) == usable$chain[k] &
    !substr(x, 22L, 27L) %in% info[[usable$pdb[k]]]$no_ca
  ss <- grepl("^(HELIX |SHEET |TURN  )", x)
  atoms <- x[keep]
  atoms <- atoms[!duplicated(paste(substr(atoms, 13L, 16L), substr(atoms, 22L, 27L)))]
  substr(atoms, 17L, 17L) <- " "
  writeLines(c(x[ss], atoms, "END"), file.path(chains_dir, paste0(usable$entry[k], ".pdb")))
}

# R engine terms (no fit). Sums from the means (Ar) times the residues.
proj <- pdc_project(c("DGel", "DGLJ", "DGtor", "DA", "DAnp", "DGw", "Gw(F)", "Gw(U)", "lnFD"), invariants = "Ar",
                    functions = c("DGconf", "DGwat", "DGpack", "DGHBd"), input = "pdb")
files <- file.path(chains_dir, paste0(usable$entry, ".pdb"))
# Batches of 100 files, each saved to structures/terms-batches/ so that an
# interrupted run resumes; a batch that fails is calculated file by file, and
# a file that fails is reported in `error`. Delete the folder after changing
# the chain files or the package.
batch_dir <- file.path(root, "structures", "terms-batches")
dir.create(batch_dir, showWarnings = FALSE)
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
batches <- split(files, ceiling(seq_along(files) / 100))
values <- do.call(rbind, lapply(seq_along(batches), function(b) {
  saved <- file.path(batch_dir, sprintf("batch-%02d.rds", b))
  if (file.exists(saved)) return(readRDS(saved))
  x <- calculate(batches[[b]])
  saveRDS(x, saved)
  message("batch ", b, " of ", length(batches), " done")
  x
}))
usable$error <- ifelse(is.na(values$DGconf), "calculation failed", "")
n <- usable$residues
sum_of <- function(index) values[[paste0(index, "_NO_PRT_Ar")]] * n
terms <- data.frame(entry = usable$entry, residues = n,
                    DGconf = values$DGconf, DGel = sum_of("DGel"), DGLJ = sum_of("DGLJ"), DGtor = sum_of("DGtor"),
                    DGHBd = values$DGHBd, DGpack = values$DGpack, DA = sum_of("DA"), DAnp = sum_of("DAnp"),
                    DGw = sum_of("DGw"), GwF = sum_of("Gw(F)"), GwU = sum_of("Gw(U)"), DGwat = values$DGwat,
                    mean_lnFD = values$lnFD_NO_PRT_Ar, error = usable$error)
utils::write.csv(terms, file.path(root, "structures", "r-engine-terms.csv"), row.names = FALSE)
cat(nrow(terms), "entries calculated\n")
