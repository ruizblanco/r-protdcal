# Benchmark of the R engine: serial against parallel workers, and against the
# ProtDCal 4.0 JAR when it is configured (PROTDCAL_TEST_JAR, PROTDCAL_TEST_JAVA).
#
# Usage: Rscript benchmarks/r-engine.R [pdb_dir] [n_sequences]
# Writes a table to stdout. Timings are wall-clock seconds of one run each.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(trailingOnly = TRUE)
pdb_dir <- if (length(args) >= 1L) args[[1L]] else "ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Datasets/Pdb_Protein_Format"
n_seq <- if (length(args) >= 2L) as.integer(args[[2L]]) else 2000L

set.seed(1)
lengths <- pmax(30L, round(stats::rlnorm(n_seq, log(250), 0.5)))
sequences <- vapply(lengths, function(n) paste(sample(pdc_aa1, n, replace = TRUE), collapse = ""), "")
names(sequences) <- sprintf("s%05d", seq_len(n_seq))

catalog <- pdc_catalog_r("index")
seq_indices <- catalog$id[!catalog$structure & catalog$family != "tae"]
seq_tags <- pdc_project_descriptors(pdc_project(seq_indices, groups = c("PRT", "NPR", "ALR", "UFR", "ALA", "LYS"),
                                                invariants = c("N1", "N2", "Ar", "V", "MX", "MN", "I50", "MI", "S", "K")))
pdb_indices <- c(seq_indices[1:6], "A", "DA", "DAnp", "W(F)", "Gw(F)", "HBd", "DGel", "DGLJ", "DGtor", "lnFD", "Phi", "Psi")
pdb_tags <- c(pdc_project_descriptors(pdc_project(pdb_indices, groups = c("PRT", "HEX", "SHT", "RCL", "NPR"),
                                                  invariants = c("N1", "N2", "Ar", "V", "MX", "MN"), input = "pdb")),
              sprintf("%s(%s)_NO_PRT_N1", rep(c("wNc", "wCO", "wCLQ", "wFLC", "wR2"), each = 3), c("None", "HP", "Mw")))
pdbs <- list.files(pdb_dir, pattern = "\\.pdb$", full.names = TRUE)

time_it <- function(expr) unname(system.time(expr)[["elapsed"]])
rows <- list()
add <- function(input, engine, workers, seconds, n, tags) {
  rows[[length(rows) + 1L]] <<- data.frame(input = input, engine = engine, workers = workers, proteins = n,
                                           descriptors = tags, seconds = round(seconds, 2), stringsAsFactors = FALSE)
}

for (w in c(1L, 2L, 4L)) {
  add("FASTA", "R corrected", w, time_it(pdc_calculate(sequences, seq_tags, workers = w)), n_seq, length(seq_tags))
}
add("FASTA", "R legacy", 1L, time_it(pdc_calculate(sequences, seq_tags, mode = "legacy")), n_seq, length(seq_tags))
if (length(pdbs)) {
  for (w in c(1L, 2L, 4L)) {
    add("PDB", "R corrected", w, time_it(pdc_calculate(pdbs, pdb_tags, workers = w)), length(pdbs), length(pdb_tags))
  }
}

jar <- Sys.getenv("PROTDCAL_TEST_JAR")
if (nzchar(jar) && file.exists(jar)) {
  source("tests/testthat/helper-oracle.R")
  add("FASTA", "JAR 4.0 (IDL)", NA_integer_, time_it(oracle_idl(list(a = seq_tags), sequences = sequences)), n_seq, length(seq_tags))
  if (length(pdbs)) {
    # The oracle runs one structure per call; the sum over calls includes one
    # JVM start per structure.
    add("PDB", "JAR 4.0 (IDL, one JVM per file)", NA_integer_,
        time_it(for (p in pdbs) oracle_idl(list(a = c("A_NO_PRT_N1", pdb_tags)), pdb = p)), length(pdbs), length(pdb_tags) + 1L)
  }
}

print(do.call(rbind, rows), row.names = FALSE)
