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
    # Folded minus unfolded area, never positive (D039 decided as ProtDCal's
    # sign; D066: the unfolded areas are those of maximum exposure).
    DA = pdc_residue_areas(protein)$total - pdc_residue_unfolded(protein),
    DAnp = pdc_residue_areas(protein)$nonpolar - pdc_residue_unfolded(protein, pdc_unfolded_areas("nonpolar")),
    "W(F)" = pdc_folded_waters(protein, ctx)$W,
    "Gw(F)" = with(pdc_folded_waters(protein, ctx), pdc_water_free_energy(W, N)),
    "Gs(F)" = pdc_property_table("HP", ctx)[protein$residues[seq_len(n)]] * pdc_residue_areas(protein)$total,
    # Gs(F) - Gs(U) = HP (A - A^U), with the unfolded areas of D066.
    DGs = pdc_property_table("HP", ctx)[protein$residues[seq_len(n)]] * (pdc_residue_areas(protein)$total - pdc_residue_unfolded(protein)),
    DGw = pdc_constant("water", "kw") * (with(pdc_folded_waters(protein, ctx), pdc_water_free_energy(W, N)) -
      pdc_sequence_thermo(list(residues = protein$residues[seq_len(n)], chain = protein$chain[seq_len(n)]), "Gw(U)")),
    HBd = , wDHBd = , DGtor = , DGel = , DGLJ = , lnFD = , "Gc(F)" = pdc_energy_index(protein, index, weight, ctx),
    wNc = , wCO = , wLCO = , wRWCO = , wCTP = , wCLQ = , wFLC = , wNLC = , wR2 = pdc_contact_index(protein, index, weight, ctx),
    wSp = as.numeric(pdc_surface_residues(protein, ctx$percent_area)) * pdc_weight_values(protein, weight, ctx)[seq_len(n)],
    pdc_abort(sprintf("The structure index `%s` is not implemented in the R engine yet.", index),
              class = c("protdcal_not_implemented", "protdcal_descriptor_error"), index = index))
  unname(as.numeric(values))
}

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
# to -17; sheet phi -159 to -99, psi 94 to 154 (bounds included); irregular:
# every other angle, including the gaps the help leaves (D035, decided as in
# ProtDCal 4.0). Residues without the angle (first residue of a chain for phi,
# last for psi, missing backbone atoms) belong to no class.
pdc_angle_class <- function(protein, index) {
  angles <- pdc_backbone_dihedrals(protein)
  phi <- startsWith(index, "wPhi")
  x <- if (phi) angles$phi else angles$psi
  angle <- if (phi) "phi" else "psi"
  range <- list(H = pdc_constant("torsion", paste0("helix_", angle)), S = pdc_constant("torsion", paste0("sheet_", angle)))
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
    # Records of a blank chain count (ProtDCal 4.0 ignores them, D033); a
    # residue listed in several records counts once (4.0: several times, D034).
    records <- s$secondary
    if (group == "RCL") {
      covered <- unlist(Map(seq.int, records$from, records$to))
      return(setdiff(seq_len(length(protein$residues)), covered))
    }
    records <- records[records$type == c(HEX = "H", SHT = "E", TRN = "T")[[group]], , drop = FALSE]
    return(sort(unique(as.integer(unlist(Map(seq.int, records$from, records$to))))))
  }
  if (group %in% c("INT", "SUP")) {
    # INT<p>: area below p % of the unfolded area; SUP<p>: the rest. Each tag
    # has its own threshold. ProtDCal 4.0, IDL runs: SUP<p> holds the INT
    # residues (D040) and all INT or SUP tags of a run share one group (D041).
    surface <- pdc_surface_residues(protein, parameter)
    return(which(if (group == "SUP") surface else !surface))
  }
  pdc_abort(sprintf("The structure group `%s` is not implemented in the R engine yet.", group),
            class = c("protdcal_not_implemented", "protdcal_descriptor_error"), group = group)
}
