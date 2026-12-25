# Recover the residue ranges of the CD-2 rows that are a part of a deposited
# chain (decision D068). The thesis gives their length but not their range.
# On whole chains the R engine reproduces the thesis's DGconf (annex 7) and
# the unscaled DGtor, DGel and DGLJ (annex 6): DGconf, DGtor and DGLJ to
# about 1e-5, DGel to about 1 %. The window whose DGconf, DGtor and DGLJ all
# match the annexes is the range the thesis used (one term alone can match
# by chance); DGel is reported as a check. A row whose best window misses
# one of the three terms by more than 0.1 % is marked "approximate" (left
# out of the fits).
#
# Run from the package root after fetch-structures.R:
#   Rscript data-raw/fitting/recover-segments.R 6
# Writes data-raw/fitting/segments.csv (entry, chain, first and last residue
# number, deviations of the best window and of the runner-up).

suppressMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(TRUE)
workers <- if (length(args)) as.integer(args[[1L]]) else 4L
root <- file.path("data-raw", "fitting")
read_table <- function(name) utils::read.csv(file.path(root, "thesis", name), stringsAsFactors = FALSE)
a6 <- read_table("annex06-cd2-gromos.csv")
a7 <- read_table("annex07-cd2-stability.csv")
a8 <- read_table("annex08-cd2-reduced-model.csv")

# Rows and chains: the domains of 1DIV, 1FNF and 1PHP, and 1LMB (80 residues
# in the thesis, 87 and 92 in its protein chains 3 and 4).
rows <- data.frame(entry = c("1DIV_N", "1DIV_C", "1FNF_9", "1FNF_10", "1PHP_N", "1PHP_C", "1LMB", "1LMB"),
                   chain = c("A", "A", "A", "A", "A", "A", "3", "4"))
rows$length <- a8$length[match(rows$entry, a8$pdb)]
target <- data.frame(entry = a7$pdb, DGconf = a7$dGconf,
                     DGtor = a6$raw_dGtor[match(a7$pdb, a6$pdb)], DGel = a6$raw_dGel[match(a7$pdb, a6$pdb)],
                     DGLJ = a6$fit_dGvdw[match(a7$pdb, a6$pdb)] / 63.981)

# ATOM records of one chain, first model, first alternate location of each
# residue, residues without CA left out (as the chain files of
# check-structures.R).
chain_lines <- function(pdb, chain) {
  x <- readLines(file.path(root, "structures", "raw", paste0(pdb, ".pdb.gz")), warn = FALSE)
  end <- grep("^ENDMDL", x)
  if (length(end)) x <- x[seq_len(end[[1L]])]
  a <- x[startsWith(x, "ATOM  ") & substr(x, 22L, 22L) == chain]
  a <- a[!duplicated(paste(substr(a, 13L, 16L), substr(a, 22L, 27L)))]
  substr(a, 17L, 17L) <- " "
  key <- substr(a, 22L, 27L)
  a[key %in% key[substr(a, 13L, 16L) == " CA "]]
}

proj <- pdc_project(c("DGtor", "DGel", "DGLJ"), invariants = "Ar", functions = "DGconf", input = "pdb")
tmp <- file.path(tempdir(), "segments")
out <- lapply(seq_len(nrow(rows)), function(k) {
  r <- rows[k, ]
  a <- chain_lines(substr(r$entry, 1L, 4L), r$chain)
  key <- substr(a, 22L, 27L)
  residues <- unique(key)
  n <- length(residues)
  windows <- do.call(rbind, lapply(intersect((r$length - 3L):(r$length + 3L), seq_len(n)), function(len)
    data.frame(start = seq_len(n - len + 1L), length = len)))
  dir <- file.path(tmp, paste0(r$entry, "_", r$chain))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(dir, sprintf("w%04d_%03d.pdb", windows$start, windows$length))
  for (w in seq_len(nrow(windows))) {
    keep <- key %in% residues[windows$start[w] - 1L + seq_len(windows$length[w])]
    writeLines(c(a[keep], "END"), files[w])
  }
  v <- pdc_calculate(files, project = proj, workers = workers)
  terms <- data.frame(DGconf = v$DGconf, DGtor = v$DGtor_NO_PRT_Ar * windows$length,
                      DGel = v$DGel_NO_PRT_Ar * windows$length, DGLJ = v$DGLJ_NO_PRT_Ar * windows$length)
  t <- unlist(target[target$entry == r$entry, names(terms)])
  dev <- sweep(as.matrix(terms), 2L, t, "/") - 1
  score <- apply(abs(dev[, c("DGconf", "DGtor", "DGLJ"), drop = FALSE]), 1L, max)
  o <- order(score)
  best <- o[1L]
  number <- function(i) as.integer(substr(residues[i], 2L, 5L))
  data.frame(entry = r$entry, chain = r$chain, first = number(windows$start[best]),
             last = number(windows$start[best] + windows$length[best] - 1L), length = windows$length[best],
             thesis_length = r$length, status = if (score[best] <= 1e-3) "recovered" else "approximate",
             dev_DGconf = signif(dev[best, "DGconf"], 3), dev_DGtor = signif(dev[best, "DGtor"], 3),
             dev_DGel = signif(dev[best, "DGel"], 3), dev_DGLJ = signif(dev[best, "DGLJ"], 3),
             max_dev = signif(score[best], 3), runner_up_max_dev = signif(score[o[2L]], 3), windows = nrow(windows))
})
segments <- do.call(rbind, out)
# One row per entry: the chain with the better DGconf.
segments <- segments[order(segments$entry, segments$max_dev), ]
segments <- segments[!duplicated(segments$entry), ]
segments <- segments[match(unique(rows$entry), segments$entry), ]
print(segments)
utils::write.csv(segments, file.path(root, "segments.csv"), row.names = FALSE)
