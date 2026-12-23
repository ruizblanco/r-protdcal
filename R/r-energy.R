# Energy and hydrogen-bond indices of structures (checkpoint R07 in
# R_ENGINE_PLAN.md). The constants are those of ProtDCal 4.0, recovered from
# its output; where they differ from the help's table of parameters the
# register entry is given.

pdc_ktor <- 1.219202
# D045: DGel = -kel / (2 Rg^2) sum_j q_i q_j r_i r_j / r_ij with kel = 7.607573
# and Rg the root mean square distance of the C-alpha atoms to their centroid
# (help: kel = 0.167777, the "averaged radius").
pdc_kel <- 7.607573
# D046: DGLJ = kLJ / 2 sum_j [...] with kLJ = 63.9809 (help: 23.043617).
pdc_klj <- 63.9809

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
    h <- bb$N + u / sqrt(rowSums(u^2))
    donor <- stats::complete.cases(h) & protein$residues[seq_len(n)] != "P"
    bond <- matrix(FALSE, n, n)
    for (i in which(donor)) {
      to_o <- t(bb$O) - h[i, ]
      d <- sqrt(colSums(to_o^2))
      near <- which(!is.na(d) & d < 2.5 & seq_len(n) != i)
      if (!length(near)) next
      to_n <- bb$N[i, ] - h[i, ]
      cosine <- colSums(to_n * to_o[, near, drop = FALSE]) / (sqrt(sum(to_n^2)) * d[near])
      angle <- acos(pmin(pmax(cosine, -1), 1)) * 180 / pi
      bond[i, near[angle >= 120]] <- TRUE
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
      pdc_ktor * ((cos(2 * dh$phi * rad)^2 - 1) + 0.256 * (cos(2 * dh$psi * rad)^2 - 1))
    },
    DGel = {
      ca <- s$backbone$CA
      d <- pdc_ca_distances(protein)
      q <- pdc_property_table("ECI", ctx)[aa]
      r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
      pair <- outer(q * r, q * r) / d
      pair[d < 4 | row(d) == col(d)] <- 0
      -pdc_kel / (2 * mean(r^2)) * rowSums(pair)
    },
    DGLJ = {
      d <- pdc_ca_distances(protein)
      lj <- (3.965 / d)^12 - (3.965 / d)^6
      lj[abs(row(d) - col(d)) <= 1L | d > 10] <- 0
      pdc_klj / 2 * rowSums(lj)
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
      p <- (3 / (2 * pi * k * 3.8^2))^1.5 * exp(-3 * r2 / (2 * k * 3.8^2))
      g <- pdc_rt * (n - 1) * ifelse(p > 0, p * log(p), 0)
      g[1L] <- 0
      g
    })
}

# Project functions: protein-level values in the folding model of Ruiz-Blanco
# et al. (2013), following the help pages. Recovered constants of ProtDCal
# 4.0: knp = 0.078953 (help 0.074095) and DGconf = 5.15456 dN (2.08 k RT with
# k RT = 2.47815). DGpack, ln(kf), DGscr and DGfold follow the help's
# formulas, with DGpack the full packing term of ProtDCal (D049, decided):
# the sum of DGLJ, DGel, DGtor and DGHBd, which DGscr and DGfold contain.
# ProtDCal scales its DGpack by 0.010238 and weights DGconf + DGwat by
# -0.080165 in DGfold; the help's w1, w2, w3 are used here. DGHBd uses the
# energies of ProtDCal (D065).
pdc_knp <- 0.078953
pdc_buried_area <- 0.01
pdc_hbd_energy <- c(N = 2.929, O = 11.715)
pdc_kconf <- 5.15456
pdc_fold_weights <- c(w1 = 0.089938, w2 = 0.283830, w3 = 10.21)
# Non-polar and aromatic residues (delta np+arm), from DGwat of 4.0.
pdc_nonpolar_aromatic <- c("G", "A", "C", "V", "L", "I", "M", "P", "F", "Y", "W", "H")

# Change of the number of configurational degrees of freedom (help DGconf).
pdc_conf_dn <- function(protein) {
  d <- pdc_ca_distances(protein)
  n <- nrow(d)
  if (n < 3L) return(0)
  sep <- abs(row(d) - col(d))
  delta <- sep / d >= 4 / 6.4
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
    out[s$atoms$residue[k]] <- area[k] < pdc_buried_area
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
        DGconf = pdc_kconf * pdc_conf_dn(protein),
        DGwat = {
          danp <- pdc_structure_index(protein, "DAnp", NA_character_, ctx)
          np <- protein$residues %in% pdc_nonpolar_aromatic
          pdc_knp * sum(danp[np]) + total("DGw")
        },
        DGpack = total("DGLJ") + total("DGel") + get("DGtor") + get("DGHBd"),
        DGHBd = {
          u <- pdc_unbalanced_backbone(protein)
          # D065: 0.7 and 2.8 kcal/mol (Ruiz-Blanco et al. 2014, from Dixon et
          # al. 1994) in kJ/mol, as ProtDCal; the help's 9.21 and 19.05 are not used.
          pdc_hbd_energy[["N"]] * sum(u$N) + pdc_hbd_energy[["O"]] * sum(u$O)
        },
        DGtor = total("DGtor"),
        DGscr = get("DGwat") + get("DGpack"),
        DGfold = pdc_fold_weights[["w1"]] * get("DGpack") +
          pdc_fold_weights[["w2"]] * (get("DGconf") + get("DGwat")) + pdc_fold_weights[["w3"]],
        "ln(kf)" = {
          # Help: ln(DGc + DGcp + sum DGtor), DGcp the contact energy alone.
          energy <- get("DGconf") + total("DGLJ") + total("DGel") + get("DGtor")
          fd <- sum(exp(pdc_structure_index(protein, "lnFD", NA_character_, ctx)))
          if (energy > 0 && fd > 0) 6.76 * log(energy) - 13.31 * log(length(protein$residues)) - 416.92 * log(fd) + 29.67 else NA_real_
        })
      assign(name, value, envir = terms)
    }
    get0(name, envir = terms, inherits = FALSE)
  }
  vapply(functions, get, numeric(1), USE.NAMES = FALSE)
}
