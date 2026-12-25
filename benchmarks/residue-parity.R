# Residue-level comparison of the R engine with ProtDCal 4.5, which writes the
# unmodified residue values of every index in <name>_AA.txt (NATIVE_CONTRACT.md
# section 13). Evidence behind docs/tables/legacy.Rmd.
#
# Needs PROTDCAL_TEST_JAR (ProtDCal 4.5) and PROTDCAL_TEST_JAVA, and the
# example structures of the ProtDCal distribution.
# Usage: Rscript benchmarks/residue-parity.R [out_dir]
# Writes <out_dir>/residue-values.csv (one row per structure, residue and
# index) and prints the share of exact residues per index and structure.
# DGel differs wherever GLN or GLU take part: the R engine has their ECI values
# in place (D018). DGel, DGLJ and DGtor carry the R engine's own fitted
# factors (D067) and DGel its normalization by <r>^2 (D045): they are
# compared after converting to ProtDCal's factors and normalization (column
# `r`; `r_engine` keeps the R engine's value). DA, DAnp, W(F), Gw(F), wSp use the
# unfolded areas of D066 and A, Gs(F) the corrected surface (D038).

suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("tests/testthat/helper-oracle.R")
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else ".local/residue-parity"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pdb_dir <- "ProtDCal_v4.5/Datasets/Pdb_Protein_Format"
pdbs <- file.path(pdb_dir, c("1UBQ.pdb", "1CSP.pdb", "1SHG.pdb", "1N88.pdb", "1BNI_A.pdb", "2CI2.pdb"))

# Index and weight.
indices <- list(c("DGc(F)", NA), c("A", NA), c("DA", NA), c("DAnp", NA), c("W(F)", NA), c("Gw(F)", NA), c("Gs(F)", NA), c("HBd", NA),
                c("wDHBd", "None"), c("DGel", NA), c("DGLJ", NA), c("DGtor", NA), c("lnFD", NA), c("Phi", NA), c("Psi", NA),
                c("wSp", "None"), c("wNc", "None"), c("wNc", "HP"), c("wCO", "None"), c("wLCO", "None"), c("wRWCO", "None"),
                c("wCTP", "None"), c("wCLQ", "None"), c("wFLC", "None"), c("wNLC", "None"), c("wR2", "None"), c("Mw", NA),
                c("HP", NA), c("Gw(U)", NA), c("W(U)", NA))
label <- vapply(indices, function(i) paste0(i[[1L]], if (!is.na(i[[2L]])) paste0("(", i[[2L]], ")") else ""), "")
catalog <- pdc_catalog("index"); catalog <- catalog[catalog$r, ]
ctx <- pdc_context()

read_residue_table <- function(path) {
  rows <- strsplit(readLines(path, warn = FALSE)[-(1:2)], "\t", fixed = TRUE)
  values <- do.call(rbind, lapply(rows[-1L], function(r) as.numeric(gsub(",", "", r[-1L], fixed = TRUE))))
  dimnames(values) <- list(vapply(rows[-1L], `[[`, "", 1L), rows[[1L]][-1L])
  values
}

all <- list()
for (pdb in pdbs[file.exists(pdbs)]) {
  run <- oracle_idl(list(a = paste0(label, "_NO_PRT_N1")), pdb = pdb, keep = TRUE)
  jar <- read_residue_table(file.path(run$root, "out", "a", "a_AA.txt"))
  unlink(run$root, recursive = TRUE)
  protein <- pdc_read_pdb(pdb)[[1L]]
  protein$cache <- new.env(parent = emptyenv())
  n <- length(protein$residues)
  # Chains other than A are listed twice by the JAR (D032): the first copy is compared.
  jar <- jar[seq_len(n), , drop = FALSE]
  for (k in seq_along(indices)) {
    r <- pdc_index_values(protein, indices[[k]][[1L]], indices[[k]][[2L]], catalog$family[catalog$id == indices[[k]][[1L]]], ctx)
    j <- jar[, paste0(label[[k]], "_NO")]
    ca <- protein$structure$backbone$CA
    radius <- sqrt(colSums((t(ca) - colMeans(ca))^2))
    factor <- c(DGel = 7.607573 / pdc_constant("electrostatics", "kel") * mean(radius)^2 / mean(radius^2),
                DGLJ = 63.9809 / pdc_constant("lennard_jones", "klj"),
                DGtor = 1.219202 / pdc_constant("torsion", "ktor"))[label[[k]]]
    all[[length(all) + 1L]] <- data.frame(pdb = basename(pdb), residue = rownames(jar), index = label[[k]], jar = j,
                                          r = if (is.na(factor)) r else r * factor, r_engine = r, stringsAsFactors = FALSE)
  }
}
values <- do.call(rbind, all)
values$exact <- abs(values$jar - values$r) <= 1e-9 * pmax(1, abs(values$jar)) | (is.na(values$r) & values$jar == -9999)
values$exact[is.na(values$exact)] <- FALSE
utils::write.csv(values, file.path(out_dir, "residue-values.csv"), row.names = FALSE)
share <- tapply(values$exact, list(values$index, values$pdb), function(x) round(100 * mean(x)))
print(share[label, , drop = FALSE])
