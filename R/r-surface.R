# Solvent accessible surface of the R engine (checkpoint R06).
#
# ProtDCal 4.0 uses a numerical surface in the manner of the CDK class
# NumericalSurface: test points are the vertices of the triangles of an
# icosahedron subdivided `level - 1` times (each vertex once per triangle),
# placed on the sphere of radius r + probe around each atom; a point is
# buried when it lies inside the sphere of a neighbour. The area of an atom
# is 4 pi (r + probe)^2 times its fraction of exposed points. Its neighbour
# list never registers the first atom of each grid box (D038, read in the
# source); this engine searches all neighbours, i.e. applies the correction.
#
# Radii (r + probe, probe 1.4) were measured on isolated atoms with the JAR:
# O 2.8, N 3.1, S 3.2, C 3.3; carbonyl and guanidino carbons 3.1; TYR CZ 3.2;
# the amide hydrogen the JAR adds 2.6.

pdc_surface_probe <- 1.4

pdc_atom_radius <- function(res_name, name, element) {
  r <- c(C = 1.9, N = 1.7, O = 1.4, S = 1.8, H = 1.2)[element]
  r[is.na(r)] <- 1.9
  special <- paste(res_name, name)
  r[name == "C" | special %in% c("ARG CZ", "ASN CG", "ASP CG", "GLN CD", "GLU CD")] <- 1.7
  r[special == "TYR CZ"] <- 1.8
  unname(r)
}

# Tessellation points of the unit sphere with their multiplicities.
pdc_tessellation <- function(level = 4L) {
  tau <- 0.8506508
  one <- 0.5257311
  v <- rbind(c(tau, one, 0), c(-tau, one, 0), c(-tau, -one, 0), c(tau, -one, 0),
             c(one, 0, tau), c(one, 0, -tau), c(-one, 0, -tau), c(-one, 0, tau),
             c(0, tau, one), c(0, -tau, one), c(0, -tau, -one), c(0, tau, -one))
  d <- as.matrix(stats::dist(v))
  edge <- min(d[d > 0])
  adjacent <- abs(d - edge) < 1e-6
  faces <- t(utils::combn(12, 3))
  faces <- faces[adjacent[faces[, 1:2]] & adjacent[faces[, c(1, 3)]] & adjacent[faces[, 2:3]], , drop = FALSE]
  tri <- lapply(seq_len(nrow(faces)), function(f) v[faces[f, ], , drop = FALSE])
  mid <- function(a, b) {
    m <- (a + b) / 2
    m / sqrt(sum(m^2))
  }
  for (l in seq_len(level - 1L)) {
    tri <- unlist(lapply(tri, function(t) {
      p1 <- mid(t[1, ], t[2, ])
      p2 <- mid(t[1, ], t[3, ])
      p3 <- mid(t[2, ], t[3, ])
      list(rbind(t[1, ], p1, p2), rbind(p1, t[2, ], p3), rbind(p1, p3, p2), rbind(p2, p3, t[3, ]))
    }), recursive = FALSE)
  }
  points <- do.call(rbind, tri)
  key <- apply(round(points, 9), 1L, paste, collapse = " ")
  first <- !duplicated(key)
  list(points = unname(points[first, , drop = FALSE]), weight = as.vector(table(factor(key, levels = key[first]))),
       total = nrow(points))
}

# Accessible area of every atom. `xyz` is an n x 3 matrix, `radius` = r + probe.
pdc_atom_areas <- function(xyz, radius, tess = pdc_tessellation()) {
  n <- nrow(xyz)
  area <- numeric(n)
  maxr <- max(radius)
  # Cell list for neighbour search.
  cell <- floor(sweep(xyz, 2L, apply(xyz, 2L, min)) / (2 * maxr))
  key <- paste(cell[, 1L], cell[, 2L], cell[, 3L])
  cells <- split(seq_len(n), key)
  offsets <- as.matrix(expand.grid(-1:1, -1:1, -1:1))
  for (i in seq_len(n)) {
    near <- unlist(cells[paste(cell[i, 1L] + offsets[, 1L], cell[i, 2L] + offsets[, 2L], cell[i, 3L] + offsets[, 3L])],
                   use.names = FALSE)
    near <- near[near != i]
    d <- sweep(xyz[near, , drop = FALSE], 2L, xyz[i, ])
    d2 <- rowSums(d^2)
    keep <- d2 < (radius[i] + radius[near])^2
    near <- near[keep]
    d <- d[keep, , drop = FALSE]
    d2 <- d2[keep]
    exposed <- tess$weight
    if (length(near)) {
      thresh <- (d2 + radius[i]^2 - radius[near]^2) / (2 * radius[i])
      buried <- (tess$points %*% t(d)) > rep(thresh, each = nrow(tess$points))
      exposed <- exposed[rowSums(buried) == 0L]
    }
    area[i] <- 4 * pi * radius[i]^2 * sum(exposed) / tess$total
  }
  area
}

# Legacy non-polar accessible area of each residue type in the unfolded state
# (ARNDCQEGHILKMFPSTWYV), no longer used by DAnp (D066), derived from
# ProtDCal 4.0: DAnp of a residue whose
# atoms are 50 A apart, subtracted from its non-polar area (atoms other than N,
# O and the added amide hydrogen). The total unfolded areas are
# `pdc_area_unfolded` (A - DA of the same residues).
pdc_area_unfolded_np <- c(78.67995, 84.99787, 46.50951, 53.84705, 113.05063, 70.58375, 79.03364, 44.38494, 114.13775,
                          152.43252, 156.02627, 127.50676, 180.75808, 181.53631, 107.89198, 57.36433, 83.81898, 187.28151,
                          157.64872, 124.30501)

# Accessible areas of the residue types in the unfolded state, the state of
# maximum exposure (D066): the isolated model residue -NH-CHR-CO- (heavy
# atoms, one amide hydrogen, none for proline, no terminal OH) in the
# conformation that exposes it most, non-polar (C, S) and polar (N, O, H)
# parts separately; the total is their sum (ARNDCQEGHILKMFPSTWYV). Estimated
# by data-raw/unfolded-areas.R from the 16 example structures of ProtDCal
# 4.5 (data-raw/unfolded-areas.csv), rounded up. DA and DAnp use them;
# pdc_area_unfolded, the legacy table, still defines the surface groups and
# Gs(U).
pdc_unfolded_nonpolar <- c(129.5316, 176.7009, 103.5630, 106.4608, 162.6499, 148.3762, 144.9009, 94.8067, 195.0982,
                           217.0970, 215.6902, 221.5077, 229.3474, 254.9919, 190.7043, 108.5558, 143.7405, 274.5655,
                           223.4835, 187.4151)
pdc_unfolded_polar <- c(109.6167, 244.7808, 207.9496, 192.5769, 108.3970, 211.1688, 195.4700, 118.3170, 165.5198,
                        108.5824, 109.2855, 172.5647, 108.3262, 108.6072, 70.9298, 149.1921, 147.4189, 135.3871,
                        150.0480, 107.6489)
pdc_unfolded_total <- pdc_unfolded_nonpolar + pdc_unfolded_polar

# Amide hydrogens: one per residue near N, opposite the carbonyl of the
# previous residue (the residue's own carbonyl for the first one). This is the
# black-box fit made before the source was read; ProtDCal places the hydrogen
# by superposing a template with CDK's Kabsch alignment (D056), reproduced in
# benchmarks/jar-source-repro.R.
pdc_amide_hydrogens <- function(protein) {
  bb <- protein$structure$backbone
  n <- nrow(bb$N)
  prev_c <- rbind(bb$C[1L, ], bb$C[-n, , drop = FALSE])
  prev_o <- rbind(bb$O[1L, ], bb$O[-n, , drop = FALSE])
  # The C=O vector is not normalized (about 1.23 A in proteins): with atoms
  # 50 A apart the JAR's hydrogen is fully exposed and does not touch N.
  h <- bb$N + (prev_c - prev_o)
  # Proline has no amide hydrogen (D064). ProtDCal adds one, inside the
  # sphere of CD, where it changes no area (D056).
  ok <- stats::complete.cases(h) & protein$residues[seq_len(n)] != "P"
  list(xyz = h[ok, , drop = FALSE], residue = which(ok))
}

# Accessible area per residue: total and non-polar (C, S and other atoms
# that are neither N, O nor hydrogen). The residue is the one of the model of
# the unfolded state (D066): its heavy atoms and one amide hydrogen, placed by
# pdc_amide_hydrogens(). Hydrogens of the file are left out (ProtDCal keeps
# them, D056); the terminal OXT buries its neighbours but its own area is not
# part of the residue.
pdc_residue_areas <- function(protein) {
  pdc_structure_cache(protein, "areas", function() {
    at <- protein$structure$atoms
    heavy <- !at$element %in% c("H", "D")
    h <- pdc_amide_hydrogens(protein)
    xyz <- rbind(as.matrix(at[heavy, c("x", "y", "z")]), h$xyz)
    radius <- c(pdc_atom_radius(at$res_name[heavy], at$name[heavy], at$element[heavy]), rep(1.2, nrow(h$xyz))) +
      pdc_surface_probe
    area <- pdc_atom_areas(xyz, radius)
    atoms <- numeric(nrow(at))
    atoms[heavy] <- area[seq_len(sum(heavy))]
    residue <- c(at$residue[heavy], h$residue)
    counted <- c(at$name[heavy] != "OXT", rep(TRUE, nrow(h$xyz)))
    polar <- c(at$element[heavy] %in% c("N", "O"), rep(TRUE, nrow(h$xyz)))
    n <- nrow(protein$structure$backbone$CA)
    sum_by <- function(keep) {
      out <- as.vector(tapply(area[keep], factor(residue[keep], levels = seq_len(n)), sum))
      out[is.na(out)] <- 0
      out
    }
    list(total = sum_by(counted), nonpolar = sum_by(counted & !polar), atoms = atoms)
  })
}

# Residues whose area is at least `percent` % of their unfolded area are on
# the surface (SUP<p>, wSp); the others are internal (INT<p>). ProtDCal 4.0
# uses the same rule (ResidueUtility.SuperficialByCutoff, area >= p % of the
# unfolded area), but in IDL runs files the internal residues under SUP<p>
# (D040) and gives all INT and all SUP tags of a run one group each (D041).
pdc_surface_residues <- function(protein, percent) {
  n <- nrow(protein$structure$backbone$CA)
  areas <- pdc_residue_areas(protein)$total
  unfolded <- pdc_area_unfolded[match(protein$residues[seq_len(n)], pdc_aa1)]
  areas >= percent / 100 * unfolded
}

# Superficial residues of the water indices W(F), Gw(F), DGw: area, truncated
# to two decimals, above 5 % of the unfolded area. The threshold is fixed: it
# does not follow the project's `area` (ProtDCal 4.0, ResidueUtility.Superficial;
# the help says "accessible surface area different than zero", D043).
pdc_water_surface_residues <- function(protein) {
  n <- nrow(protein$structure$backbone$CA)
  areas <- floor(pdc_residue_areas(protein)$total * 100) / 100
  unfolded <- pdc_area_unfolded[match(protein$residues[seq_len(n)], pdc_aa1)]
  areas > 0.05 * unfolded
}

# kw of DGw in ProtDCal 4.0, recovered as DGw / (Gw(F) - Gw(U)); the help's
# table of parameters gives 0.459179 (D042).
pdc_kw <- 0.295857

# Water molecules near each residue in the folded state: the waters N^w of
# the residues whose C-alpha lies within dHSG of the residue's C-alpha (the
# residue included), counting only surface residues; an internal residue gets
# 0 (ProtDCal 4.0; the help gates only the neighbours, D043). ProtDCal 4.0
# ignores dHSG and always uses 9.4 A (D061); the R engine uses dHSG.
pdc_folded_waters <- function(protein, ctx) {
  pdc_structure_cache(protein, paste0("waters_", ctx$dHSG), function() {
    n <- nrow(protein$structure$backbone$CA)
    nw <- pdc_water_count[match(protein$residues[seq_len(n)], pdc_aa1)]
    surface <- pdc_water_surface_residues(protein)
    near <- as.matrix(stats::dist(protein$structure$backbone$CA)) <= ctx$dHSG
    near[is.na(near)] <- FALSE
    list(W = surface * as.vector(near %*% (surface * nw)), N = nw)
  })
}
