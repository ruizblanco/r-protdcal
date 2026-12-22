# Parity matrix of the R engine (legacy mode) against the ProtDCal 4.0 JAR.
#
# Usage: Rscript benchmarks/parity-r-engine.R [out_dir]
# Needs PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA (see tests/testthat/helper-oracle.R)
# and the example structures of ProtDCal_v4_Cluster. Writes every compared
# value to <out_dir>/parity-values.csv and a summary per index and input to
# <out_dir>/parity-summary.csv, and prints the summary.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("tests/testthat/helper-oracle.R")
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else ".local/parity"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pdb_dir <- "ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Datasets/Pdb_Protein_Format"

set.seed(42)
sequences <- vapply(c(31, 47, 60, 85, 120, 150, 210, 333), function(n) paste(sample(pdc_aa1, n, replace = TRUE), collapse = ""), "")
names(sequences) <- sprintf("p%02d", seq_along(sequences))
invariants <- setdiff(pdc_catalog_r("invariant")$id, c("SI", "TI"))
catalog <- pdc_catalog_r("index")

batch_compare <- function(tags, sequences = NULL, pdb = NULL, input) {
  chunks <- split(tags, ceiling(seq_along(tags) / 400))
  out <- list()
  for (chunk in chunks) {
    lead <- if (is.null(pdb)) character() else "A_NO_PRT_N1"
    run <- oracle_idl(list(a = c(lead, chunk)), sequences = sequences, pdb = pdb)
    jar <- run$tables$a
    if (is.null(jar)) next
    x <- if (is.null(pdb)) sequences else pdb
    r <- suppressWarnings(pdc_calculate(x, chunk, mode = "legacy"))
    common <- intersect(chunk, colnames(jar))
    for (tag in common) {
      out[[length(out) + 1L]] <- data.frame(input = input, protein = r$id, tag = tag, jar = as.numeric(jar[, tag]),
                                            r = r[[tag]], stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

# Sequences: every non-TAE sequence index, ten TAE properties, every modifier,
# residue/property/whole-protein groups, every invariant.
seq_indices <- c(catalog$id[!catalog$structure & catalog$family != "tae"],
                 utils::head(catalog$id[catalog$family == "tae"], 10L))
modifiers <- c("NO", "AC2", "GR1", "KH2", "IB", "ES")
groups <- c("PRT", "NPR", "ALR", "UFR", "LYS", "GLY")
# Combinations that 4.0 leaves out (D022) would shift later labels (D010): the
# project expansion of legacy mode drops them.
seq_tags <- unlist(lapply(modifiers, function(m) {
  pdc_project_descriptors(pdc_project(seq_indices, groups = groups, invariants = invariants, modifier = m), mode = "legacy")
}))
values <- list(batch_compare(seq_tags, sequences = sequences, input = "sequence"))

# Structures: every structure index and sequence indices on structure groups,
# weights None/HP/Mw/TopDist, chain-A and doubled-chain examples.
pdbs <- file.path(pdb_dir, c("1UBQ.pdb", "1CSP.pdb", "1SHG.pdb", "1N88.pdb", "1BNI_A.pdb", "2CI2.pdb"))
pdbs <- pdbs[file.exists(pdbs)]
plain3d <- catalog$id[catalog$structure & !catalog$weighted & catalog$id != "Gc(F)"]
weighted3d <- catalog$id[catalog$structure & catalog$weighted]
w3d <- unlist(lapply(weighted3d, function(i) {
  w <- c("None", "HP", "Mw", if (i %in% pdc_pair_weighted_indices) "TopDist")
  paste0(i, "(", w, ")")
}))
inv3d <- c("N1", "N2", "Ar", "V", "MX", "MN")
pdb_tags <- c(as.vector(outer(paste0(plain3d, "_NO"), outer(c("PRT", "HEX", "SHT", "RCL", "INT5.0"), inv3d, paste, sep = "_"), paste, sep = "_")),
              as.vector(outer(paste0(c(plain3d, "Mw", "HP", "Gw(U)"), "_AC2"), outer("PRT", inv3d, paste, sep = "_"), paste, sep = "_")),
              as.vector(outer(paste0(w3d, "_NO"), outer(c("PRT", "HEX"), inv3d, paste, sep = "_"), paste, sep = "_")),
              as.vector(outer(c("Mw_NO", "HP_KH2", "Z1_IB"), outer(c("HEX", "SHT", "TRN", "RCL"), inv3d, paste, sep = "_"), paste, sep = "_")))
for (p in pdbs) values[[length(values) + 1L]] <- batch_compare(pdb_tags, pdb = p, input = basename(p))

values <- do.call(rbind, values)
rel <- abs(values$r - values$jar) / pmax(abs(values$jar), 1e-12)
rel[values$r == values$jar] <- 0
values$rel <- rel
utils::write.csv(values, file.path(out_dir, "parity-values.csv"), row.names = FALSE)

values$index <- sub("_.*$", "", values$tag)
values$kind <- ifelse(values$input == "sequence", "sequence", "structure")
summary <- do.call(rbind, lapply(split(values, list(values$kind, values$index), drop = TRUE), function(d) {
  data.frame(kind = d$kind[1L], index = d$index[1L], values = nrow(d), exact = mean(d$rel <= 1e-9),
             within_1e6 = mean(d$rel <= 1e-6), within_1pct = mean(d$rel <= 0.01), max_rel = max(d$rel), stringsAsFactors = FALSE)
}))
summary <- summary[order(summary$kind, -summary$exact, summary$index), ]
utils::write.csv(summary, file.path(out_dir, "parity-summary.csv"), row.names = FALSE)
options(width = 200)
print(summary, row.names = FALSE, digits = 4)
cat(sprintf("\nTotal: %d values; exact %.2f %%, within 1e-6 %.2f %%, within 1 %% %.2f %%\n", nrow(values),
            100 * mean(values$rel <= 1e-9), 100 * mean(values$rel <= 1e-6), 100 * mean(values$rel <= 0.01)))
