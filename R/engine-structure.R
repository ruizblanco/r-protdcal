# Structure indices and groups of the R engine (checkpoints R05-R08 in
# R_ENGINE_PLAN.md).

pdc_structure_index <- function(protein, index, weight, ctx) {
  s <- protein$structure
  if (is.null(s)) {
    pdc_abort(sprintf("The index `%s` needs a structure (PDB input).", index), class = "protdcal_input_error", index = index)
  }
  n <- nrow(s$backbone$CA)
  values <- switch(index,
    Phi = pdc_structure_cache(protein, "phi", function() pdc_backbone_dihedrals(protein)$phi),
    Psi = pdc_structure_cache(protein, "psi", function() pdc_backbone_dihedrals(protein)$psi),
    wPhiH = , wPhiS = , wPhiI = , wPsiH = , wPsiS = , wPsiI = {
      # The weight is the product over the two residues that define the angle:
      # i - 1 and i for phi, i and i + 1 for psi (ProtDCal 4.0; the help shows w_i).
      w <- pdc_weight_values(protein, weight, ctx)[seq_len(n)]
      pair <- if (startsWith(index, "wPhi")) w * c(0, w[-n]) else w * c(w[-1L], 0)
      pdc_angle_class(protein, index) * pair
    },
    A = pdc_residue_areas(protein)$total,
    # D039: DA = A - A(unfolded) in ProtDCal 4.0; the help describes A(unfolded) - A.
    DA = (if (ctx$fix[["D039"]]) -1 else 1) *
      (pdc_residue_areas(protein)$total - pdc_area_unfolded[match(protein$residues[seq_len(n)], pdc_aa1)]),
    DAnp = (if (ctx$fix[["D039"]]) -1 else 1) *
      (pdc_residue_areas(protein)$nonpolar - pdc_area_unfolded_np[match(protein$residues[seq_len(n)], pdc_aa1)]),
    "W(F)" = pdc_folded_waters(protein, ctx)$W,
    "Gw(F)" = with(pdc_folded_waters(protein, ctx), pdc_water_free_energy(W, N)),
    "Gs(F)" = pdc_property_table("HP", ctx)[protein$residues[seq_len(n)]] * pdc_residue_areas(protein)$total,
    DGs = pdc_property_table("HP", ctx)[protein$residues[seq_len(n)]] * pdc_residue_areas(protein)$total -
      pdc_gs_unfolded[match(protein$residues[seq_len(n)], pdc_aa1)],
    DGw = pdc_kw * (with(pdc_folded_waters(protein, ctx), pdc_water_free_energy(W, N)) -
      pdc_sequence_thermo(list(residues = protein$residues[seq_len(n)], chain = protein$chain[seq_len(n)]), "Gw(U)")),
    HBd = , wDHBd = , DGtor = , DGel = , DGLJ = , lnFD = , "Gc(F)" = pdc_energy_index(protein, index, weight, ctx),
    wNc = , wCO = , wLCO = , wRWCO = , wCTP = , wCLQ = , wFLC = , wNLC = , wR2 = pdc_contact_index(protein, index, weight, ctx),
    wSp = as.numeric(pdc_surface_residues(protein, ctx$percent_area)) * pdc_weight_values(protein, weight, ctx)[seq_len(n)],
    pdc_abort(sprintf("The structure index `%s` is not implemented in the R engine yet.", index),
              class = c("protdcal_not_implemented", "protdcal_descriptor_error"), index = index))
  values <- unname(as.numeric(values))
  # D032: a doubled protein repeats the values of the structure, scaled for
  # some indices as in ProtDCal 4.0.
  if (!is.null(s$residue_count)) {
    if (index %in% names(pdc_doubled_factor)) values <- pdc_doubled_factor[[index]] * values
    values <- c(values, values)
  }
  values
}

# D032: per-residue factor of ProtDCal 4.0 for a doubled protein. Pairwise
# sums count both copies of each partner (2); indices divided by N, by the
# number of contacts or by the total weight halve (0.5).
pdc_doubled_factor <- c(HBd = 2, DGel = 2, DGLJ = 2, wNc = 2, wCO = 0.5, wLCO = 0.5, wCTP = 0.5, wR2 = 0.5)

pdc_structure_cache <- function(protein, key, compute) pdc_protein_cache(protein, paste0("structure_", key), compute)

# Backbone dihedral angles in degrees. ProtDCal 4.0 gives 0 to the angles that
# do not exist (Phi of the first and Psi of the last residue of a chain).
pdc_backbone_dihedrals <- function(protein) {
  bb <- protein$structure$backbone
  n <- nrow(bb$CA)
  phi <- psi <- rep(0, n)
  if (n > 1L) {
    same <- protein$chain[seq_len(n)][-1L] == protein$chain[seq_len(n)][-n]
    a <- pdc_pdb_dihedral(bb$C[-n, , drop = FALSE], bb$N[-1L, , drop = FALSE], bb$CA[-1L, , drop = FALSE], bb$C[-1L, , drop = FALSE])
    b <- pdc_pdb_dihedral(bb$N[-n, , drop = FALSE], bb$CA[-n, , drop = FALSE], bb$C[-n, , drop = FALSE], bb$N[-1L, , drop = FALSE])
    a[!same | !is.finite(a)] <- 0
    b[!same | !is.finite(b)] <- 0
    phi[-1L] <- a
    psi[-n] <- b
  }
  list(phi = phi, psi = psi)
}

# Torsion-angle classes (help *Torsion angles*): helix phi -87 to -27, psi -77
# to -17; sheet phi -159 to -99, psi 94 to 154; irregular: every other angle
# (ProtDCal 4.0 assigns the gaps between the documented ranges to the
# irregular class, D035). Residues without the angle belong to no class.
pdc_angle_class <- function(protein, index) {
  angles <- pdc_backbone_dihedrals(protein)
  phi <- startsWith(index, "wPhi")
  x <- if (phi) angles$phi else angles$psi
  range <- if (phi) list(H = c(-87, -27), S = c(-159, -99)) else list(H = c(-77, -17), S = c(94, 154))
  helix <- x >= range$H[1L] & x <= range$H[2L]
  sheet <- x >= range$S[1L] & x <= range$S[2L]
  defined <- x != 0
  as.numeric(switch(substring(index, 5L), H = helix, S = sheet, I = defined & !helix & !sheet))
}

# Residue weights of a weighted structure index: 1 for None, otherwise the
# residue values of a built-in, TAE or custom property.
pdc_weight_values <- function(protein, weight, ctx) {
  if (is.na(weight) || weight == "None") return(rep(1, length(protein$residues)))
  unname(pdc_property_table(weight, ctx)[protein$residues])
}

pdc_structure_group_rows <- function(protein, group, parameter, ctx) {
  s <- protein$structure
  if (is.null(s)) {
    pdc_abort(sprintf("The group `%s` needs a structure (PDB input).", group), class = "protdcal_input_error", group = group)
  }
  if (group %in% c("HEX", "SHT", "TRN", "RCL")) {
    records <- s$secondary
    # D033: ProtDCal 4.0 matches no record of a blank chain.
    if (!ctx$fix[["D033"]]) records <- records[!records$blank_chain, , drop = FALSE]
    if (group == "RCL") {
      covered <- unlist(Map(seq.int, records$from, records$to))
      n <- if (is.null(s$residue_count)) length(protein$residues) else s$residue_count
      return(setdiff(seq_len(n), covered))
    }
    records <- records[records$type == c(HEX = "H", SHT = "E", TRN = "T")[[group]], , drop = FALSE]
    rows <- as.integer(unlist(Map(seq.int, records$from, records$to)))
    # D034: a residue listed in several records counts several times in 4.0.
    if (ctx$fix[["D034"]]) rows <- sort(unique(rows))
    return(rows)
  }
  if (group %in% c("INT", "SUP")) {
    # INT<p>: area at most p % of the unfolded area. D040: SUP<p> is the same
    # set in ProtDCal 4.0; corrected, it is the rest (area above p %).
    surface <- pdc_surface_residues(protein, parameter)
    return(which(if (group == "SUP" && ctx$fix[["D040"]]) surface else !surface))
  }
  pdc_abort(sprintf("The structure group `%s` is not implemented in the R engine yet.", group),
            class = c("protdcal_not_implemented", "protdcal_descriptor_error"), group = group)
}
