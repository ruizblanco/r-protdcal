# Solvent accessible surface of the R engine.
#
# ProtDCal 4.0 uses a numerical surface in the manner of the CDK class
# NumericalSurface: test points are the vertices of the triangles of an
# icosahedron subdivided `level - 1` times (each vertex once per triangle),
# placed on the sphere of radius r + probe around each atom; a point is
# buried when it lies inside the sphere of a neighbour. The area of an atom
# is 4 pi (r + probe)^2 times its fraction of exposed points. Its neighbour
# list never registers the first atom of each grid box, so the areas depend
# on where the molecule lies; this engine searches all neighbours.
#
# Radii (r + probe, probe 1.4) were measured on isolated atoms with the JAR:
# O 2.8, N 3.1, S 3.2, C 3.3; carbonyl and guanidino carbons 3.1; TYR CZ 3.2;
# the amide hydrogen the JAR adds 2.6. Radii, probe and tessellation level are
# in the constants file (section `surface`).

pdc_atom_radius <- function(res_name, name, element) {
  r <- pdc_constant("surface", "radius_element")[element]
  r[is.na(r)] <- pdc_constant("surface", "radius_other")
  special <- paste(res_name, name)
  r[name == "C" | special %in% pdc_constant("surface", "trigonal_carbons")] <- pdc_constant("surface", "radius_trigonal_carbon")
  r[special == "TYR CZ"] <- pdc_constant("surface", "radius_tyr_cz")
  unname(r)
}

# Tessellation points of the unit sphere with their multiplicities.
pdc_tessellation <- function(level = pdc_constant("surface", "tessellation_level")) {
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

# Accessible areas of the residue types in the unfolded state, the state of
# maximum exposure (D066): the model residue -NH-CHR-CO- (heavy atoms, one
# amide hydrogen, none for proline, no terminal OH) between the flanking
# peptide units every residue of a chain has (CA, C, O of i - 1; N, CA of
# i + 1), in the conformation that exposes it most, non-polar (C, S) and
# polar (N, O, H) parts separately; the total is their sum. A residue without
# a bonded neighbour on one side (chain ends, gaps) has its own values.
# Estimated by data-raw/unfolded-areas.R from the 16 example structures of
# ProtDCal 4.5 and kept in the constants file (section `unfolded_state`);
# read them with pdc_unfolded_areas() and pdc_residue_unfolded(). Every index of the R engine that compares an area
# with the unfolded state uses them: DA, DAnp, INT, SUP, wSp, the surface
# rule of the water indices, Gs(U) and DGs. ProtDCal's own unfolded areas
# (section `legacy`) are kept for comparison only.

# Bonded neighbours of each residue: `previous` when residue i - 1 of the
# same chain is bonded to it (C(i-1)-N(i) at most unfolded_state/peptide_bond;
# a gap in the structure breaks the chain), `following` likewise for i + 1.
# Without a structure, consecutive residues of a chain are bonded.
pdc_residue_ends <- function(protein) {
  n <- if (is.null(protein$structure)) length(protein$residues) else nrow(protein$structure$backbone$CA)
  chain <- protein$chain[seq_len(n)]
  bonded <- if (n > 1L) chain[-1L] == chain[-n] else logical()
  if (!is.null(protein$structure) && n > 1L) {
    bb <- protein$structure$backbone
    d <- sqrt(rowSums((bb$C[-n, , drop = FALSE] - bb$N[-1L, , drop = FALSE])^2))
    bonded <- bonded & !is.na(d) & d <= pdc_constant("unfolded_state", "peptide_bond")
  }
  list(previous = c(FALSE, bonded), following = c(bonded, FALSE))
}

# The unfolded area (`part`: total, nonpolar or polar) of each residue of a
# protein: that of its type and of its position in the chain (D066). With a
# `table` by residue type (ProtDCal's areas), that table for every position.
pdc_residue_unfolded <- function(protein, table = NULL, part = "total") {
  n <- if (is.null(protein$structure)) length(protein$residues) else nrow(protein$structure$backbone$CA)
  aa <- protein$residues[seq_len(n)]
  if (!is.null(table)) return(unname(table[aa]))
  ends <- pdc_residue_ends(protein)
  end <- ifelse(ends$previous, ifelse(ends$following, "internal", "chain_end"),
                ifelse(ends$following, "chain_start", "isolated"))
  out <- numeric(n)
  for (e in unique(end)) out[end == e] <- unname(pdc_unfolded_areas(part, e)[aa[end == e]])
  out
}

# Amide hydrogens (D056): ProtDCal's template of N, CA, C and H superposed on
# each residue. A residue bonded to the previous one is fitted on its N and
# CA and the previous C (template_internal); the first residue of a chain on
# its own N, CA and C (template_chain_start). After a gap the previous C is
# unknown, and with it the direction of the hydrogen about N-CA: the residue
# is fitted like a bonded one on a virtual previous C at the backbone angle
# phi of hydrogen_bond/gap_phi (pdc_virtual_previous_c()).
# The fit is the least-squares rotation of the template, centred with atomic
# masses (template_mass), and the hydrogen is set from N. The four template
# atoms lie in one plane, so the rotation is that of the plane of the three
# fitted atoms and has a closed form for all residues at once; it equals
# CDK's Kabsch alignment used by ProtDCal (benchmarks/jar-source-repro.R).
# A residue without the three atoms gets no hydrogen and leaves the others
# unchanged; proline has none (D064). Returns the hydrogens and their
# residues.
pdc_amide_hydrogens <- function(protein) {
  pdc_structure_cache(protein, "amide_hydrogens", function() {
    bb <- protein$structure$backbone
    n <- nrow(bb$N)
    internal <- pdc_residue_ends(protein)$previous
    chain <- protein$chain[seq_len(n)]
    start <- c(TRUE, chain[-1L] != chain[-n])
    gap <- !internal & !start
    third <- bb$C
    third[internal, ] <- bb$C[which(internal) - 1L, , drop = FALSE]
    if (any(gap)) {
      third[gap, ] <- pdc_virtual_previous_c(bb$N[gap, , drop = FALSE], bb$CA[gap, , drop = FALSE], bb$C[gap, , drop = FALSE],
                                             pdc_constant("hydrogen_bond", "gap_phi"))
    }
    h <- matrix(NA_real_, n, 3L)
    for (kind in c("internal", "chain_start")) {
      at <- if (kind == "internal") !start else start
      if (!any(at)) next
      h[at, ] <- pdc_fit_amide_template(bb$N[at, , drop = FALSE], bb$CA[at, , drop = FALSE], third[at, , drop = FALSE],
                                        pdc_constant("hydrogen_bond", paste0("template_", kind)))
    }
    ok <- stats::complete.cases(h) & protein$residues[seq_len(n)] != "P"
    list(xyz = h[ok, , drop = FALSE], residue = which(ok))
  })
}

# A virtual previous C for the rows of N, CA and C: at the C-N bond length
# and C-N-CA angle of template_internal, and at the backbone angle phi
# (C(i-1)-N-CA-C, IUPAC sign as in pdc_backbone_dihedrals()) of `phi`
# degrees. Missing or collinear atoms give NA.
pdc_virtual_previous_c <- function(N, CA, C, phi) {
  t3 <- matrix(pdc_constant("hydrogen_bond", "template_internal"), 4L, 3L, byrow = TRUE)
  bond <- t3[3L, ] - t3[1L, ]
  ref <- t3[2L, ] - t3[1L, ]
  len <- sqrt(sum(bond^2))
  theta <- acos(sum(bond * ref) / (len * sqrt(sum(ref^2))))
  unit <- function(v) v / sqrt(rowSums(v^2))
  a <- unit(N - CA)
  v <- C - CA
  p <- unit(v - rowSums(v * a) * a)
  q <- cbind(a[, 2] * p[, 3] - a[, 3] * p[, 2], a[, 3] * p[, 1] - a[, 1] * p[, 3], a[, 1] * p[, 2] - a[, 2] * p[, 1])
  w <- phi * pi / 180
  N + len * (-cos(theta) * a + sin(theta) * (cos(w) * p + sin(w) * q))
}

# Hydrogens of a planar template (`template`: x, y, z of N, CA, C and H)
# superposed on the rows of N, CA and C. Each set is written in a frame of
# its own plane (first axis N to CA, second towards C); the rotation angle in
# the plane is the least-squares one of the centred coordinates. A row whose
# atoms are missing or collinear gives NA.
pdc_fit_amide_template <- function(N, CA, C, template) {
  mass <- pdc_constant("hydrogen_bond", "template_mass")
  w <- unname(mass[c("N", "C", "C")])
  unit <- function(v) v / sqrt(rowSums(v^2))
  frame <- function(a, b, c) {
    e1 <- unit(b - a)
    v <- c - a
    list(e1 = e1, e2 = unit(v - rowSums(v * e1) * e1))
  }
  t3 <- matrix(template, 4L, 3L, byrow = TRUE)
  tf <- frame(t3[1L, , drop = FALSE], t3[2L, , drop = FALSE], t3[3L, , drop = FALSE])
  t2 <- cbind(t3 %*% t(tf$e1), t3 %*% t(tf$e2))
  t2 <- sweep(t2, 2L, colSums(t2[1:3, ] * w) / sum(w))
  f <- frame(N, CA, C)
  centre <- (w[1L] * N + w[2L] * CA + w[3L] * C) / sum(w)
  s <- 0
  co <- 0
  atoms <- list(N, CA, C)
  for (k in 1:3) {
    x <- rowSums((atoms[[k]] - centre) * f$e1)
    y <- rowSums((atoms[[k]] - centre) * f$e2)
    s <- s + t2[k, 1L] * y - t2[k, 2L] * x
    co <- co + t2[k, 1L] * x + t2[k, 2L] * y
  }
  angle <- atan2(s, co)
  nh <- t2[4L, ] - t2[1L, ]
  x <- cos(angle) * nh[1L] - sin(angle) * nh[2L]
  y <- sin(angle) * nh[1L] + cos(angle) * nh[2L]
  N + x * f$e1 + y * f$e2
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
    radius <- c(pdc_atom_radius(at$res_name[heavy], at$name[heavy], at$element[heavy]), rep(pdc_constant("surface", "radius_element")[["H"]], nrow(h$xyz))) +
      pdc_constant("surface", "probe")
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
# unfolded area), but with its own unfolded areas (D066), and in IDL runs
# files the internal residues under SUP<p> (D040) and gives all INT and all
# SUP tags of a run one group each (D041). `unfolded` is the unfolded area of
# each residue (default: those of the R engine).
pdc_surface_residues <- function(protein, percent, unfolded = pdc_residue_unfolded(protein)) {
  pdc_residue_areas(protein)$total >= percent / 100 * unfolded
}

# Superficial residues of the water indices W(F), Gw(F), DGw: area, truncated
# to two decimals, above 5 % of the unfolded area (constants file,
# water/surface_fraction). The threshold is fixed: it does not follow the
# project's `area` (ProtDCal 4.0, ResidueUtility.Superficial; the help says
# "accessible surface area different than zero", D043). ProtDCal compares
# with its own unfolded areas (D066).
pdc_water_surface_residues <- function(protein, unfolded = pdc_residue_unfolded(protein)) {
  areas <- floor(pdc_residue_areas(protein)$total * 100) / 100
  areas > pdc_constant("water", "surface_fraction") * unfolded
}

# Water molecules near each residue in the folded state: the waters N^w of
# the residues whose C-alpha lies within dHSG of the residue's C-alpha (the
# residue included), counting only surface residues; an internal residue gets
# 0 (ProtDCal 4.0; the help gates only the neighbours, D043). ProtDCal 4.0
# ignores dHSG and always uses 9.4 A (D061); the R engine uses dHSG.
# `unfolded` as in pdc_water_surface_residues() (other values are not cached).
pdc_folded_waters <- function(protein, ctx, unfolded = NULL) {
  compute <- function() {
    n <- nrow(protein$structure$backbone$CA)
    nw <- unname(pdc_constant("water", "count")[protein$residues[seq_len(n)]])
    surface <- if (is.null(unfolded)) pdc_water_surface_residues(protein) else pdc_water_surface_residues(protein, unfolded)
    near <- as.matrix(stats::dist(protein$structure$backbone$CA)) <= ctx$dHSG
    near[is.na(near)] <- FALSE
    list(W = surface * as.vector(near %*% (surface * nw)), N = nw)
  }
  if (is.null(unfolded)) pdc_structure_cache(protein, paste0("waters_", ctx$dHSG), compute) else compute()
}
