# Energy and hydrogen-bond indices of structures (checkpoint R07 in
# R_ENGINE_PLAN.md). Every fixed constant is read from the constants file
# (inst/constants/r-engine.yml, R/r-constants.R), which gives its source and
# the help's value where it differs: ktor, kel (D045: DGel = -kel / (2 Rg^2)
# sum_j q_i q_j r_i r_j / r_ij, Rg the root mean square distance of the
# C-alpha atoms to their centroid), kLJ (D046), the hydrogen-bond geometry
# and energies, and the constants of the project functions.

pdc_ca_distances <- function(protein) {
  pdc_structure_cache(protein, "ca_distances", function() as.matrix(stats::dist(protein$structure$backbone$CA)))
}

# Backbone hydrogen bonds: bond[i, j] is TRUE when the N-H of residue i is
# bonded to the O of residue j. H lies 1 A from N, along the C=O vector of
# the previous residue (the residue's own for the first one); a bond needs
# H...O below 2.5 A and the angle N-H...O between 120 and 180 degrees (help
# figure). Proline has no amide hydrogen.
pdc_hbonds <- function(protein) {
  pdc_structure_cache(protein, "hbonds", function() {
    bb <- protein$structure$backbone
    n <- nrow(bb$N)
    u <- rbind(bb$C[1L, ] - bb$O[1L, ], bb$C[-n, , drop = FALSE] - bb$O[-n, , drop = FALSE])
    h <- bb$N + pdc_constant("hydrogen_bond", "nh_length") * u / sqrt(rowSums(u^2))
    max_h_o <- pdc_constant("hydrogen_bond", "max_h_o")
    min_angle <- pdc_constant("hydrogen_bond", "min_angle")
    donor <- stats::complete.cases(h) & protein$residues[seq_len(n)] != "P"
    bond <- matrix(FALSE, n, n)
    for (i in which(donor)) {
      to_o <- t(bb$O) - h[i, ]
      d <- sqrt(colSums(to_o^2))
      near <- which(!is.na(d) & d < max_h_o & seq_len(n) != i)
      if (!length(near)) next
      to_n <- bb$N[i, ] - h[i, ]
      cosine <- colSums(to_n * to_o[, near, drop = FALSE]) / (sqrt(sum(to_n^2)) * d[near])
      angle <- acos(pmin(pmax(cosine, -1), 1)) * 180 / pi
      bond[i, near[angle >= min_angle]] <- TRUE
    }
    bond
  })
}

pdc_energy_index <- function(protein, index, weight, ctx) {
  s <- protein$structure
  n <- nrow(s$backbone$CA)
  aa <- protein$residues[seq_len(n)]
  switch(index,
    HBd = {
      bond <- pdc_hbonds(protein)
      0.5 * (rowSums(bond) + colSums(bond))
    },
    wDHBd = {
      # 0.5 for each backbone N-H and O without accessible area and without a
      # hydrogen bond, times the weight of the residue (D064: proline N has
      # no hydrogen and is not counted).
      u <- pdc_unbalanced_backbone(protein)
      dx <- 0.5 * u$N + 0.5 * u$O
      dx * pdc_weight_values(protein, weight, ctx)[seq_len(n)]
    },
    DGtor = {
      # Torsion potential; the residue without phi or psi has the angle 0.
      dh <- pdc_backbone_dihedrals(protein)
      rad <- pi / 180
      pdc_constant("torsion", "ktor") *
        ((cos(2 * dh$phi * rad)^2 - 1) + pdc_constant("torsion", "psi_weight") * (cos(2 * dh$psi * rad)^2 - 1))
    },
    DGel = {
      ca <- s$backbone$CA
      d <- pdc_ca_distances(protein)
      q <- pdc_property_table("ECI", ctx)[aa]
      r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
      pair <- outer(q * r, q * r) / d
      pair[d < pdc_constant("electrostatics", "min_distance") | row(d) == col(d)] <- 0
      -pdc_constant("electrostatics", "kel") / (2 * mean(r^2)) * rowSums(pair)
    },
    DGLJ = {
      d <- pdc_ca_distances(protein)
      sigma <- pdc_constant("lennard_jones", "sigma")
      lj <- (sigma / d)^12 - (sigma / d)^6
      lj[abs(row(d) - col(d)) < pdc_constant("lennard_jones", "min_separation") | d > pdc_constant("lennard_jones", "cutoff")] <- 0
      pdc_constant("lennard_jones", "klj") / 2 * rowSums(lj)
    },
    lnFD = {
      # The denominator N - 1 - x, x = 1 for the terminal residues and 2 for
      # the others, is the number of residues in the sum; SI Table SM-3 writes
      # it N - x with x = 2 or 3. The help page's N - x is superseded (D047).
      d <- pdc_ca_distances(protein)
      sep <- abs(row(d) - col(d))
      fd <- sep / d^3
      fd[sep <= 1L] <- 0
      x <- ifelse(seq_len(n) %in% c(1L, n), 1, 2)
      -rowSums(fd) / (n - 1 - x)
    },
    "Gc(F)" = {
      # The help's formula; ProtDCal 4.0 has no Gc(F) (projects refuse it; IDL prints 0, D044).
      ca <- s$backbone$CA
      r2 <- colSums((t(ca) - ca[1L, ])^2)
      k <- seq_len(n) - 1
      b <- pdc_constant("chain_entropy", "bond_length")
      p <- (3 / (2 * pi * k * b^2))^1.5 * exp(-3 * r2 / (2 * k * b^2))
      g <- pdc_constant("thermodynamics", "RT") * (n - 1) * ifelse(p > 0, p * log(p), 0)
      g[1L] <- 0
      g
    })
}

# Project functions: protein-level values in the folding model of Ruiz-Blanco
# et al. (2013), following the help pages. DGpack is the full packing term of
# ProtDCal (D049, decided): the sum of DGLJ, DGel, DGtor and DGHBd, which
# DGscr and DGfold contain. The constants are in the constants file (section
# `functions`): knp and kconf of ProtDCal, the help's w1, w2, w3 for DGfold
# and an unweighted DGpack in DGscr. ProtDCal and the SI weight DGpack by
# 0.010238 in both and DGconf + DGwat by -0.080165 in DGfold, without w3
# (D049); setting those values in the file gives their functions.

# Change of the number of configurational degrees of freedom (help DGconf).
pdc_conf_dn <- function(protein) {
  d <- pdc_ca_distances(protein)
  n <- nrow(d)
  if (n < 3L) return(0)
  sep <- abs(row(d) - col(d))
  delta <- sep / d >= pdc_constant("conformation", "contact_separation") / pdc_constant("conformation", "contact_distance")
  dn <- 0
  for (i in seq_len(n - 2L)) {
    j <- (i + 2L):n
    dn <- dn + (n - i) / (n - 1) * sum(delta[i, j] * sep[i, j]) / sum(sep[i, j])
  }
  for (i in 3:n) {
    j <- seq_len(i - 2L)
    dn <- dn + (i - 1) / (n - 1) * sum(delta[i, j] * sep[i, j]) / sum(sep[i, j])
  }
  dn
}

# Buried backbone N and O without a hydrogen bond (1 each), per residue.
# Buried backbone atoms without a hydrogen bond: the N-H of every residue but
# proline (D064, as ProtDCal) and the O of every residue. An atom is buried
# below 0.01 A^2 of accessible area, as in ProtDCal; every bond of the residue
# is searched (D048: ProtDCal stops at the first bond of either kind).
pdc_unbalanced_backbone <- function(protein) {
  s <- protein$structure
  n <- nrow(s$backbone$CA)
  bond <- pdc_hbonds(protein)
  area <- pdc_residue_areas(protein)$atoms
  buried <- function(name) {
    k <- which(s$atoms$name == name)
    out <- rep(FALSE, n)
    out[s$atoms$residue[k]] <- area[k] < pdc_constant("surface", "buried_area")
    out
  }
  donor <- protein$residues[seq_len(n)] != "P"
  list(N = donor & buried("N") & rowSums(bond) == 0, O = buried("O") & colSums(bond) == 0)
}

pdc_protein_functions <- function(protein, functions, ctx) {
  if (!length(functions)) return(numeric())
  if (is.null(protein$structure)) return(rep(NA_real_, length(functions)))
  total <- function(index) sum(pdc_structure_index(protein, index, NA_character_, ctx))
  n <- nrow(protein$structure$backbone$CA)
  terms <- new.env(parent = emptyenv())
  get <- function(name) {
    if (!exists(name, envir = terms, inherits = FALSE)) {
      value <- switch(name,
        DGconf = pdc_constant("conformation", "kconf") * pdc_conf_dn(protein),
        DGwat = {
          danp <- pdc_structure_index(protein, "DAnp", NA_character_, ctx)
          np <- protein$residues %in% pdc_constant("functions", "nonpolar_aromatic")
          pdc_constant("functions", "knp") * sum(danp[np]) + total("DGw")
        },
        DGpack = total("DGLJ") + total("DGel") + get("DGtor") + get("DGHBd"),
        DGHBd = {
          u <- pdc_unbalanced_backbone(protein)
          # D065: 0.7 and 2.8 kcal/mol (Ruiz-Blanco et al. 2014, from Dixon et
          # al. 1994) in kJ/mol, as ProtDCal; the help's 9.21 and 19.05 are not used.
          pdc_constant("hydrogen_bond", "energy_n") * sum(u$N) + pdc_constant("hydrogen_bond", "energy_o") * sum(u$O)
        },
        DGtor = total("DGtor"),
        DGscr = get("DGwat") + pdc_constant("functions", "dgscr_pack") * get("DGpack"),
        DGfold = pdc_constant("functions", "dgfold_w1") * get("DGpack") +
          pdc_constant("functions", "dgfold_w2") * (get("DGconf") + get("DGwat")) + pdc_constant("functions", "dgfold_w3"),
        "ln(kf)" = {
          # Help: ln(DGc + DGcp + sum DGtor), DGcp the contact energy alone.
          energy <- get("DGconf") + total("DGLJ") + total("DGel") + get("DGtor")
          fd <- sum(exp(pdc_structure_index(protein, "lnFD", NA_character_, ctx)))
          a <- pdc_constant("functions", "lnkf")
          if (energy > 0 && fd > 0) a[1] * log(energy) + a[2] * log(length(protein$residues)) + a[3] * log(fd) + a[4] else NA_real_
        })
      assign(name, value, envir = terms)
    }
    get0(name, envir = terms, inherits = FALSE)
  }
  vapply(functions, get, numeric(1), USE.NAMES = FALSE)
}
