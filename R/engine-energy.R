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
      # 0.5 for each backbone N and O without accessible area and without a
      # hydrogen bond, times the weight of the residue.
      bond <- pdc_hbonds(protein)
      at <- s$atoms
      area <- pdc_residue_areas(protein)$atoms
      buried <- function(name) {
        k <- which(at$name == name)
        out <- rep(FALSE, n)
        out[at$residue[k]] <- area[k] == 0
        out
      }
      dx <- 0.5 * (buried("N") & rowSums(bond) == 0) + 0.5 * (buried("O") & colSums(bond) == 0)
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
      # D047: the denominator is N - 1 - x in ProtDCal 4.0 (help: N - x),
      # x = 1 for the terminal residues and 2 for the others.
      d <- pdc_ca_distances(protein)
      sep <- abs(row(d) - col(d))
      fd <- sep / d^3
      fd[sep <= 1L] <- 0
      x <- ifelse(seq_len(n) %in% c(1L, n), 1, 2)
      -rowSums(fd) / (n - (if (ctx$fix[["D047"]]) 0 else 1) - x)
    },
    "Gc(F)" = {
      # D044: ProtDCal 4.0 has no Gc(F) (projects refuse it; IDL prints 0).
      if (!ctx$fix[["D044"]]) return(rep(0, n))
      ca <- s$backbone$CA
      r2 <- colSums((t(ca) - ca[1L, ])^2)
      k <- seq_len(n) - 1
      p <- (3 / (2 * pi * k * 3.8^2))^1.5 * exp(-3 * r2 / (2 * k * 3.8^2))
      g <- pdc_rt * (n - 1) * ifelse(p > 0, p * log(p), 0)
      g[1L] <- 0
      g
    })
}
