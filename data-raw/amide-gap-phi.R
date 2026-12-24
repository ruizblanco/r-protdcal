# Backbone angle phi of the virtual previous C after a gap (D056).
#
# The amide hydrogen of a residue lies in the plane of N, CA and the C of the
# previous residue. After a gap that C is unknown, and so is the rotation of
# the hydrogen about N-CA: the R engine places the hydrogen as for a bonded
# residue, on a virtual previous C at a fixed phi (hydrogen_bond/gap_phi,
# pdc_virtual_previous_c()). This script chooses that phi.
#
# For every residue of the structures that is bonded to the previous one
# (proline excluded), the hydrogen placed on the real previous C is the
# reference (it is within about 1 degree of the hydrogens of NMR structures).
# The hydrogen placed on a virtual C is compared with it for phi from -180 to
# 179 degrees in steps of 1; the phi with the smallest median angle between
# the two N-H bonds is the constant. The angle depends only on how far the
# residue's own phi is from the chosen one, so the result is a central value
# of the phi of the residues, weighted towards where most of them are.
#
# The structures with amide hydrogens in the file (NMR structures) then check
# the placement after a gap against the real hydrogens: for every residue,
# 1, 3 and 10 preceding residues are taken as missing, and the hydrogen is
# placed on the virtual C at gap_phi of the constants file (R engine), on
# the C before the gap (ProtDCal) and on the residue's own N, CA and C with
# the template of a chain start.
#
# Run from the package root (a few seconds):
#   Rscript data-raw/amide-gap-phi.R [pdb directory]
# Prints the chosen phi, the error of the placement for it, and the check.

args <- commandArgs(trailingOnly = TRUE)
pdb_dir <- if (length(args) >= 1L) args[[1L]] else "ProtDCal_v4.5/Datasets/Pdb_Protein_Format"

pkgload::load_all(".", quiet = TRUE)

template <- pdc_constant("hydrogen_bond", "template_internal")
sets <- list()
for (path in list.files(pdb_dir, "\\.pdb$", full.names = TRUE)) {
  for (p in pdc_read_pdb(path)) {
    bb <- p$structure$backbone
    n <- nrow(bb$N)
    i <- which(pdc_residue_ends(p)$previous & p$residues[seq_len(n)] != "P")
    if (!length(i)) next
    s <- list(N = bb$N[i, , drop = FALSE], CA = bb$CA[i, , drop = FALSE], C = bb$C[i, , drop = FALSE],
              previous = bb$C[i - 1L, , drop = FALSE])
    s$phi <- pdc_pdb_dihedral(s$previous, s$N, s$CA, s$C)
    s$reference <- pdc_fit_amide_template(s$N, s$CA, s$previous, template)
    sets[[length(sets) + 1L]] <- s
  }
}
all <- lapply(c("N", "CA", "C", "previous", "reference"), function(k) do.call(rbind, lapply(sets, `[[`, k)))
names(all) <- c("N", "CA", "C", "previous", "reference")
phi <- unlist(lapply(sets, `[[`, "phi"))
ok <- stats::complete.cases(all$reference, all$C)
all <- lapply(all, function(m) m[ok, , drop = FALSE])
phi <- phi[ok]

angle <- function(h) {
  a <- h - all$N
  b <- all$reference - all$N
  acos(pmin(1, rowSums(a * b) / sqrt(rowSums(a^2) * rowSums(b^2)))) * 180 / pi
}

# The virtual C is at the requested phi.
check <- pdc_virtual_previous_c(all$N, all$CA, all$C, -60)
stopifnot(max(abs(pdc_pdb_dihedral(check, all$N, all$CA, all$C) + 60)) < 1e-8)

grid <- -180:179
error <- vapply(grid, function(p0) {
  stats::median(angle(pdc_fit_amide_template(all$N, all$CA, pdc_virtual_previous_c(all$N, all$CA, all$C, p0), template)))
}, numeric(1))
best <- grid[which.min(error)]
e <- angle(pdc_fit_amide_template(all$N, all$CA, pdc_virtual_previous_c(all$N, all$CA, all$C, best), template))

cat(sprintf("residues: %d; their phi: median %.1f, quartiles %.1f and %.1f\n", length(phi), stats::median(phi),
            stats::quantile(phi, 0.25), stats::quantile(phi, 0.75)))
cat(sprintf("gap_phi: %d degrees (median angle %.1f, 90th percentile %.1f, %.1f %% over 30 degrees)\n", best,
            stats::median(e), stats::quantile(e, 0.9), 100 * mean(e > 30)))

# Check on the real hydrogens: median angle (degrees) to the hydrogen of the
# file, by number of missing residues.
phi0 <- pdc_constant("hydrogen_bond", "gap_phi")
start <- pdc_constant("hydrogen_bond", "template_chain_start")
check <- NULL
for (path in list.files(pdb_dir, "\\.pdb$", full.names = TRUE)) {
  for (p in pdc_read_pdb(path)) {
    bb <- p$structure$backbone
    at <- p$structure$atoms
    n <- nrow(bb$N)
    k <- at$name %in% c("H", "HN")
    if (!any(k)) next
    real <- matrix(NA_real_, n, 3L)
    real[at$residue[k], ] <- as.matrix(at[k, c("x", "y", "z")])
    ends <- pdc_residue_ends(p)$previous
    for (missing in c(1L, 3L, 10L)) {
      i <- seq.int(missing + 2L, n)
      i <- i[p$residues[i] != "P" & stats::complete.cases(real[i, , drop = FALSE]) &
               vapply(i, function(r) all(ends[(r - missing):r]), TRUE)]
      N <- bb$N[i, , drop = FALSE]
      CA <- bb$CA[i, , drop = FALSE]
      C <- bb$C[i, , drop = FALSE]
      to_real <- function(h) {
        a <- h - N
        b <- real[i, , drop = FALSE] - N
        acos(pmin(1, rowSums(a * b) / sqrt(rowSums(a^2) * rowSums(b^2)))) * 180 / pi
      }
      check <- rbind(check, data.frame(
        missing = missing,
        r_engine = to_real(pdc_fit_amide_template(N, CA, pdc_virtual_previous_c(N, CA, C, phi0), template)),
        protdcal = to_real(pdc_fit_amide_template(N, CA, bb$C[i - missing - 1L, , drop = FALSE], template)),
        own_atoms = to_real(pdc_fit_amide_template(N, CA, C, start))))
    }
  }
}
check <- do.call(rbind, lapply(split(check, check$missing), function(d) {
  data.frame(missing = d$missing[[1L]], residues = nrow(d), r_engine = stats::median(d$r_engine),
             protdcal = stats::median(d$protdcal), own_atoms = stats::median(d$own_atoms))
}))
cat("Median angle (degrees) to the hydrogens of the file, by missing residues:\n")
print(check, digits = 3, row.names = FALSE)
