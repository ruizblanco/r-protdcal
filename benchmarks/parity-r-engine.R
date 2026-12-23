# Parity matrix of the R engine against the ProtDCal 4.5 JAR.
#
# Usage: Rscript benchmarks/parity-r-engine.R [out_dir]
# Needs PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA (see tests/testthat/helper-oracle.R)
# and the example structures of the ProtDCal distribution (ProtDCal_v4.5).
#
# Every compared value is labelled with the correction that explains a
# difference (column `correction`: D016/D017 for S and K, D001 for information
# content, D018 for the GLN/GLU properties and DGel (through ECI), D032-D034 for
# chains and secondary-structure records, D040 SUP, D050 wCLQ, D052 wRWCO,
# D038 the surface, D044 DGc(F), D048 wDHBd, D066 the unfolded areas (DA, DAnp, INT, wSp,
# the water indices W(F), Gw(F), DGw, and Gs(U), DGs), D067 the fitted
# factors set to 1 (DGLJ, DGtor, DGel and DGw, each with the correction it
# already had), and
# where the data trigger them D028 GR, D029 IB, D003 G of an all-zero group
# and D024 G with the JAR's magnitude and the other sign),
# or "none" when the R engine is meant to give the JAR's value. Undefined values agree (NA in R, -9999 in the JAR: D026).
# Writes every value to <out_dir>/parity-values.csv and a summary per index
# and input kind, over the values labelled "none", to
# <out_dir>/parity-summary.csv, and prints the summary.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("tests/testthat/helper-oracle.R")
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else ".local/parity"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pdb_dir <- "ProtDCal_v4.5/Datasets/Pdb_Protein_Format"

set.seed(42)
sequences <- vapply(c(31, 47, 60, 85, 120, 150, 210, 333), function(n) paste(sample(pdc_aa1, n, replace = TRUE), collapse = ""), "")
names(sequences) <- sprintf("p%02d", seq_along(sequences))
invariants <- setdiff(pdc_catalog_r("invariant")$id, c("SI", "TI"))
catalog <- pdc_catalog_r("index")

# Combinations that ProtDCal 4.0 leaves out of its output (D022). In an IDL
# run a left-out tag shifts the labels of the next columns (D010), so they
# are not sent to the JAR.
left_out_by_jar <- function(tags) {
  parsed <- pdc_parse_descriptors(tags)
  residue <- parsed$group %in% pdc_aa3
  (parsed$modifier == "NO" & parsed$index %in% c(names(pdc_residue_properties), "Gs(U)") & residue &
     !parsed$invariant %in% c("N1", "N2", "N3")) |
    (parsed$modifier == "NO" & parsed$index == "Gw(U)" & parsed$group %in% pdc_fasta_unavailable_index_group$group)
}

# Unmodified residue values of the index of a tag, for the data-dependent
# modifier corrections below.
label_ctx <- pdc_context()
residue_values <- function(protein, tag) {
  if (is.null(protein$cache)) protein$cache <- new.env(parent = emptyenv())
  req <- pdc_compile_request(paste0(sub("_.*$", "", tag), "_NO_PRT_N1"), label_ctx)
  pdc_index_values(protein, req$bases$index[[1L]], req$bases$weight[[1L]], req$bases$family[[1L]], label_ctx)
}
# D028: the JAR leaves x_i undivided in GR<k> when its neighbours sum to 1.
gr_unit_sum <- function(x, k) {
  n <- length(x)
  any(vapply(seq_len(n), function(i) {
    if (i + k > n && i - k < 1L) return(FALSE)
    s <- 0
    if (i + k <= n) s <- s + x[i + k]
    if (i - k >= 1L) s <- s + x[i - k]
    isTRUE(x[i] != 0 && x[i] * s == x[i])
  }, logical(1)))
}
# D029: a sum S of IB is 0 somewhere.
ib_zero_sum <- function(x) {
  a <- abs(x)
  isTRUE(any(a + c(0, a[-length(a)]) + c(a[-1L], 0) == 0))
}

# The correction that explains a difference for each tag of one input.
correction_of <- function(tags, protein) {
  parsed <- pdc_parse_descriptors(tags)
  out <- rep("none", length(tags))
  for (tag in tags[grepl("_(GR[0-9]+|IB)_", tags)]) {
    x <- residue_values(protein, tag)
    k <- suppressWarnings(as.integer(sub("^.*_GR([0-9]+)_.*$", "\\1", tag)))
    hit <- if (is.na(k)) ib_zero_sum(x) else gr_unit_sum(x, k)
    if (hit) out[tags == tag] <- if (is.na(k)) "D029" else "D028"
  }
  if (!is.null(protein$structure)) {
    records <- protein$structure$secondary
    ss <- c(HEX = "H", SHT = "E", TRN = "T")
    overlap <- vapply(ss, function(t) anyDuplicated(unlist(Map(seq.int, records$from[records$type == t],
                                                                  records$to[records$type == t]))) > 0, logical(1))
    affected <- names(ss)[overlap]
    if (length(affected)) affected <- c(affected, "RCL")
    out[parsed$group %in% affected] <- "D034"
    if (protein$chain[[1L]] == " ") out[parsed$group %in% c(names(ss), "RCL")] <- "D033"
  }
  out[parsed$group == "INT"] <- "D066"
  out[parsed$group == "SUP"] <- "D040"
  out[parsed$index == "wCLQ"] <- "D050"
  out[parsed$index == "wRWCO"] <- "D052"
  out[parsed$index %in% c("A", "Gs(F)")] <- "D038"
  out[parsed$index %in% c("DA", "DAnp", "DGs", "Gs(U)", "W(F)", "Gw(F)", "DGw", "wSp")] <- "D066"
  out[startsWith(parsed$index, "wDHBd")] <- "D048"
  out[parsed$invariant %in% c("MI", "SI", "TI")] <- "D001"
  out[parsed$index %in% c("IP", "Pa", "Pb", "Z1", "Z2", "Z3", "ECI", "Pt")] <- "D018"
  out[parsed$index %in% c("DGLJ", "DGtor")] <- "D067"
  # The JAR's DGc(F) is 0 for the first residue of each chain.
  out[parsed$index == "DGc(F)"] <- "D044"
  out[parsed$index == "DGel"] <- "D018/D067"
  out[parsed$index == "DGw"] <- "D066/D067"
  out[parsed$invariant %in% c("S", "K")] <- "D016/D017"
  if (!is.null(protein$structure) && !protein$chain[[1L]] %in% c("A", " ")) out[] <- "D032"
  out
}

batch_compare <- function(tags, sequences = NULL, pdb = NULL, input) {
  tags <- tags[!left_out_by_jar(tags)]
  chunks <- split(tags, ceiling(seq_along(tags) / 400))
  x <- if (is.null(pdb)) sequences else pdb
  proteins <- pdc_as_proteins(x)
  out <- list()
  for (chunk in chunks) {
    lead <- if (is.null(pdb)) character() else "A_NO_PRT_N1"
    jar <- oracle_idl(list(a = c(lead, chunk)), sequences = sequences, pdb = pdb)$tables$a
    if (is.null(jar)) next
    r <- pdc_calculate(x, chunk)
    common <- intersect(chunk, colnames(jar))
    for (i in seq_along(proteins)) {
      out[[length(out) + 1L]] <- data.frame(input = input, protein = r$id[[i]], tag = common,
                                            jar = as.numeric(jar[r$id[[i]], common]), r = unlist(r[i, common]),
                                            correction = correction_of(common, proteins[[i]]), stringsAsFactors = FALSE)
      # D003: G of an all-zero group is undefined in R and 0 in the JAR.
      d <- out[[length(out)]]
      out[[length(out)]]$correction[d$correction == "none" & grepl("_G$", d$tag) & is.na(d$r) & d$jar == 0] <- "D003"
      # D024: the sign of G is the majority's in R, the product's in the JAR.
      flip <- grepl("_G$", d$tag) & !is.na(d$r) & sign(d$r) == -sign(d$jar) &
        abs(abs(d$r) - abs(d$jar)) <= 1e-9 * pmax(1, abs(d$jar))
      out[[length(out)]]$correction[d$correction == "none" & flip] <- "D024"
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
seq_tags <- unlist(lapply(modifiers, function(m) {
  pdc_project_descriptors(pdc_project(seq_indices, groups = groups, invariants = invariants, modifier = m))
}))
values <- list(batch_compare(seq_tags, sequences = sequences, input = "sequence"))

# Structures: every structure index and sequence indices on structure groups,
# weights None/HP/Mw/TopDist, chain-A and other-chain examples.
pdbs <- file.path(pdb_dir, c("1UBQ.pdb", "1CSP.pdb", "1SHG.pdb", "1N88.pdb", "1BNI_A.pdb", "2CI2.pdb"))
pdbs <- pdbs[file.exists(pdbs)]
plain3d <- catalog$id[catalog$structure & !catalog$weighted]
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
rel[is.na(values$r) & values$jar == -9999] <- 0
rel[is.na(rel)] <- Inf
values$rel <- rel
rownames(values) <- NULL
utils::write.csv(values, file.path(out_dir, "parity-values.csv"), row.names = FALSE)

values$index <- sub("_.*$", "", values$tag)
values$kind <- ifelse(values$input == "sequence", "sequence", "structure")
comparable <- values[values$correction == "none", ]
summary <- do.call(rbind, lapply(split(comparable, list(comparable$kind, comparable$index), drop = TRUE), function(d) {
  data.frame(kind = d$kind[1L], index = d$index[1L], values = nrow(d), exact = mean(d$rel <= 1e-9),
             within_1e6 = mean(d$rel <= 1e-6), within_1pct = mean(d$rel <= 0.01), max_rel = max(d$rel), stringsAsFactors = FALSE)
}))
summary <- summary[order(summary$kind, -summary$exact, summary$index), ]
utils::write.csv(summary, file.path(out_dir, "parity-summary.csv"), row.names = FALSE)
options(width = 200)
print(summary, row.names = FALSE, digits = 4)
corrected <- values[values$correction != "none", ]
cat("\nValues explained by a correction (not in the summary):\n")
print(do.call(rbind, lapply(split(corrected, corrected$correction), function(d) {
  data.frame(correction = d$correction[1L], values = nrow(d), equal_anyway = mean(d$rel <= 1e-9), stringsAsFactors = FALSE)
})), row.names = FALSE, digits = 3)
cat(sprintf("\nComparable: %d of %d values; exact %.2f %%, within 1e-6 %.2f %%, within 1 %% %.2f %%\n", nrow(comparable),
            nrow(values), 100 * mean(comparable$rel <= 1e-9), 100 * mean(comparable$rel <= 1e-6), 100 * mean(comparable$rel <= 0.01)))
