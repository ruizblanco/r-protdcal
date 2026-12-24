# Computation time of wCLQ against the other contact indices.
#
# wCLQ (cliquishness) looks at pairs of contacts of each residue. The R
# engine checks the pairs of the contacts of each residue, so its time grows
# with the square of the contacts per residue (set by s_cont); ProtDCal
# checks every pair of residues of the chain for each residue, so its time
# grows with the cube of the chain length (the other contact indices: the
# square).
#
# Test structures are one chain of 1, 2, 4 and 8 copies of 1BNI_A (108
# residues), 60 A apart and numbered consecutively, so that the contacts per
# residue stay those of 1BNI_A while the chain grows. The R engine is timed
# for the default s_cont (8 A) and for larger cut-offs on the longest chain;
# ProtDCal (IDL runs, with PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA set, see
# tests/testthat/helper-oracle.R) for the default only.
#
# Run from the package root (about 2 minutes with the JAR):
#   Rscript benchmarks/wclq-time.R

pkgload::load_all(".", quiet = TRUE)
source("tests/testthat/helper-oracle.R")

source_pdb <- "ProtDCal_v4.5/Datasets/Pdb_Protein_Format/1BNI_A.pdb"
lines <- readLines(source_pdb)
atom <- lines[grepl("^ATOM", lines)]
chain_of <- function(copies) {
  out <- character()
  for (k in seq_len(copies)) {
    l <- atom
    substr(l, 31, 38) <- sprintf("%8.3f", as.numeric(substr(l, 31, 38)) + 60 * (k - 1))
    substr(l, 22, 22) <- "A"
    substr(l, 23, 26) <- sprintf("%4d", as.integer(substr(l, 23, 26)) + 200L * (k - 1L))
    out <- c(out, l)
  }
  path <- file.path(tempdir(), sprintf("chain%d.pdb", copies))
  writeLines(c(out, "END"), path)
  path
}

tags <- c(wNc = "wNc(None)_NO_PRT_N1", wCO = "wCO(None)_NO_PRT_N1", wCLQ = "wCLQ(None)_NO_PRT_N1")
seconds <- function(expr) system.time(expr)[["elapsed"]]
copies <- c(1L, 2L, 4L, 8L)
paths <- vapply(copies, chain_of, "")
invisible(pdc_calculate(paths[[1L]], tags)) # load and warm up

cat("R engine, s_cont 8 A (seconds)\n")
r <- t(vapply(paths, function(p) vapply(tags, function(tag) min(replicate(2L, seconds(pdc_calculate(p, tag)))), 0), numeric(3)))
print(data.frame(residues = 108L * copies, r, row.names = NULL), digits = 2)

cat("\nR engine, longest chain, larger s_cont (seconds)\n")
s <- t(vapply(c(8, 12, 16, 20), function(cut) {
  contacts <- 2 * pdc_calculate(paths[[4L]], tags[["wNc"]], settings = list(s_cont = cut))[[2L]] / (108 * 8)
  c(s_cont = cut, contacts_per_residue = contacts,
    vapply(tags[c("wNc", "wCLQ")], function(tag) seconds(pdc_calculate(paths[[4L]], tag, settings = list(s_cont = cut))), 0))
}, numeric(4)))
print(as.data.frame(s), digits = 2)

if (nzchar(Sys.getenv("PROTDCAL_TEST_JAR"))) {
  cat("\nProtDCal 4.5, IDL runs, s_cont 8 A (seconds, Java start included)\n")
  j <- t(vapply(paths, function(p) vapply(tags, function(tag) seconds(oracle_idl(list(a = tag), pdb = p)), 0), numeric(3)))
  print(data.frame(residues = 108L * copies, j, row.names = NULL), digits = 2)
}
