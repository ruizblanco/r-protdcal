# Reproduces per-residue values of ProtDCal 4.5 from the algorithm read in its
# decompiled source (checkpoint R13; evidence [D] of docs/ENGINE_DISCREPANCIES.md).
#
#   Rscript benchmarks/jar-source-repro.R            (after benchmarks/residue-parity.R)
#
# Reads the JAR's residue values from .local/residue-parity/residue-values.csv
# (written by benchmarks/residue-parity.R) and recomputes, in R:
#   A      accessible area per residue: io.utils.Surface with the neighbour list
#          of io.utils.NeighborList (D038) and the amide hydrogens of
#          io.utils.StructureRepair (CDK KabschAlignment, template coordinates);
#   HBd    IndexTools.Hbond;
#   wDHBd  IndexTools.MissedHbond (None weight), with the early exit (D048).
# For each index it reports how many residues agree to 1e-9 with the JAR, and
# the same with the defect corrected, to show that the defect is the cause.
# Takes about ten minutes; nothing here is used by the package.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
pdb_dir <- "ProtDCal_v4.5/Datasets/Pdb_Protein_Format"
vals <- utils::read.csv(".local/residue-parity/residue-values.csv", stringsAsFactors = FALSE)
vals <- vals[!duplicated(paste(vals$pdb, vals$residue, vals$index)), ]

cross <- function(u, v) c(u[2] * v[3] - u[3] * v[2], u[3] * v[1] - u[1] * v[3], u[1] * v[2] - u[2] * v[1])

# CDK 1.5.10 KabschAlignment(pdbSet, staticSet).getRotationMatrix(): centring
# by atomic mass of the element symbols (the reader gives CA the symbol "Ca",
# so calcium's mass is used in both sets), unit weights in the rotation; the
# matrix rotates the template onto the residue.
mass <- c(N = 14.0030740048, Ca = 39.96259098, C = 12)
kabsch_u <- function(p1, p2, w) {
  p1 <- sweep(p1, 2L, colSums(p1 * w) / sum(w))
  p2 <- sweep(p2, 2L, colSums(p2 * w) / sum(w))
  R <- t(t(p1) %*% p2)
  e <- eigen(t(R) %*% R, symmetric = TRUE)
  a <- e$vectors
  a[, 3] <- cross(a[, 1], a[, 2])
  b <- sweep(R %*% a, 2L, sqrt(pmax(e$values, 0)), "/")
  b[, 1] <- b[, 1] / sqrt(sum(b[, 1]^2))
  b[, 2] <- b[, 2] / sqrt(sum(b[, 2]^2))
  b[, 3] <- cross(b[, 1], b[, 2])
  t(b %*% t(a))
}

# StructureRepair.hydrogenDistance templates (N, CA, C and H).
tmpl_first <- list(st = rbind(c(-1.397, -0.696, 0), c(0.041, -0.696, 0), c(0.544, 0.726, 0)), h = c(-1.907, 0.187, 0))
tmpl_next <- list(st = rbind(c(0.986, -0.232, -0.355), c(1.47, 1.135, -0.355), c(-0.36, -0.481, -0.355)),
                  h = c(1.643, -1.002, -0.355))
place_h <- function(pdb, tmpl) {
  U <- kabsch_u(pdb, tmpl$st, mass[c("N", "Ca", "C")])
  as.vector(U %*% tmpl$h - (U %*% tmpl$st[1, ] - pdb[1, ]))
}

# One amide hydrogen per residue, prolines included: the proline test of
# repairHidrogenAtoms compares the monomer name ("PROA19") with "PRO" and never
# matches. First residue: own N, CA, C; others: N, CA and the previous C.
jar_hydrogens <- function(at) {
  xyz <- as.matrix(at[, c("x", "y", "z")])
  get <- function(r, nm) xyz[which(at$residue == r & at$name == nm)[1L], ]
  out <- list()
  res <- integer()
  for (ch in unique(at$chain)) {
    rs <- unique(at$residue[at$chain == ch])
    out[[length(out) + 1L]] <- place_h(rbind(get(rs[1L], "N"), get(rs[1L], "CA"), get(rs[1L], "C")), tmpl_first)
    res <- c(res, rs[1L])
    for (i in seq_along(rs)[-1L]) {
      out[[length(out) + 1L]] <- place_h(rbind(get(rs[i], "N"), get(rs[i], "CA"), get(rs[i - 1L], "C")), tmpl_next)
      res <- c(res, rs[i])
    }
  }
  list(xyz = do.call(rbind, out), residue = res)
}

# CDK Tessellate("ico", 4): 1,280 triangles, every vertex once per triangle.
tess_points <- function() {
  tau <- 0.8506508084
  one <- 0.5257311121
  v <- rbind(c(tau, one, 0), c(-tau, one, 0), c(-tau, -one, 0), c(tau, -one, 0), c(one, 0, tau), c(one, 0, -tau),
             c(-one, 0, -tau), c(-one, 0, tau), c(0, tau, one), c(0, -tau, one), c(0, -tau, -one), c(0, tau, -one))
  f <- rbind(c(4, 8, 7), c(4, 7, 9), c(5, 6, 11), c(5, 10, 6), c(0, 4, 3), c(0, 3, 5), c(2, 7, 1), c(2, 1, 6), c(8, 0, 11),
             c(8, 11, 1), c(9, 10, 3), c(9, 2, 10), c(8, 4, 0), c(11, 0, 5), c(4, 9, 3), c(5, 3, 10), c(7, 8, 1), c(6, 1, 11),
             c(7, 2, 9), c(6, 10, 2)) + 1L
  tri <- lapply(seq_len(nrow(f)), function(i) v[f[i, ], ])
  nz <- function(p) p / sqrt(sum(p^2))
  for (l in 1:3) {
    tri <- unlist(lapply(tri, function(t) {
      p1 <- nz((t[1, ] + t[3, ]) / 2)
      p2 <- nz((t[1, ] + t[2, ]) / 2)
      p3 <- nz((t[2, ] + t[3, ]) / 2)
      list(rbind(t[1, ], p2, p1), rbind(p2, t[2, ], p3), rbind(p1, p2, p3), rbind(p1, p3, t[3, ]))
    }), recursive = FALSE)
  }
  do.call(rbind, tri)
}
TP <- tess_points()

# Surface.calculateSurface. NeighborList boxes are 2 (r_max + 1.4) wide, keyed
# by floor(x / box) from the origin; `defect = TRUE` reproduces the constructor,
# which creates a box for the first atom that falls into it without adding that
# atom, so the first atom of every box is nobody's neighbour.
atom_areas <- function(xyz, radius, defect = TRUE) {
  box <- 2 * (max(radius) + 1.4)
  cell <- floor(xyz / box)
  key <- paste(cell[, 1], cell[, 2], cell[, 3])
  member <- if (defect) duplicated(key) else rep(TRUE, nrow(xyz))
  cells <- split(which(member), key[member])
  off <- as.matrix(expand.grid(-1:1, -1:1, -1:1))
  vapply(seq_len(nrow(xyz)), function(i) {
    near <- unlist(cells[paste(cell[i, 1] + off[, 1], cell[i, 2] + off[, 2], cell[i, 3] + off[, 3])], use.names = FALSE)
    near <- near[near != i]
    d <- sweep(xyz[near, , drop = FALSE], 2L, xyz[i, ])
    d2 <- rowSums(d^2)
    k <- d2 < box^2
    near <- near[k]
    d <- d[k, , drop = FALSE]
    d2 <- d2[k]
    exposed <- nrow(TP)
    if (length(near)) {
      thresh <- (d2 + radius[i]^2 - radius[near]^2) / (2 * radius[i])
      exposed <- sum(rowSums((TP %*% t(d)) > rep(thresh, each = nrow(TP))) == 0L)
    }
    4 * pi * radius[i]^2 * exposed / nrow(TP)
  }, numeric(1))
}

# IndexTools hydrogen-bond test: H...O < 2.5 A and an N-H...O angle above 120
# degrees by the law of cosines with N-H taken as 1 A.
bonded <- function(h, n, o) {
  dOH <- sqrt(sum((h - o)^2))
  if (!(dOH < 2.5)) return(FALSE)
  dNO <- sqrt(sum((n - o)^2))
  (dNO^2 - dOH^2 - 1) / (-2 * dOH) < -0.5
}

compare <- function(jar, mine) {
  common <- intersect(names(jar), names(mine))
  sum(abs(mine[common] - jar[common]) < 1e-9)
}

rows <- list()
for (f in unique(vals$pdb)) {
  at <- pdc_read_pdb(file.path(pdb_dir, f))[[1L]]$structure$atoms
  h <- jar_hydrogens(at)
  xyz <- rbind(as.matrix(at[, c("x", "y", "z")]), h$xyz)
  rad <- c(pdc_atom_radius(at$res_name, at$name, at$element), rep(pdc_constant("surface", "radius_element")[["H"]], nrow(h$xyz))) + pdc_constant("surface", "probe")
  rs <- unique(at$residue)
  seqno <- as.character(at$res_seq[match(rs, at$residue)])
  type <- at$res_name[match(rs, at$residue)]
  jar_of <- function(ix) {
    v <- vals[vals$pdb == f & vals$index == ix, ]
    stats::setNames(v$jar, sub(".*_", "", v$residue))
  }
  owner <- c(at$residue, h$residue)
  per_residue <- function(a) stats::setNames(as.vector(tapply(a, factor(owner, levels = rs), sum)), seqno)
  a_jar <- atom_areas(xyz, rad, defect = TRUE)
  a_fix <- atom_areas(xyz, rad, defect = FALSE)
  first <- function(r, nm) which(at$residue == r & at$name == nm)[1L]
  N <- vapply(rs, first, 1L, nm = "N")
  O <- vapply(rs, first, 1L, nm = "O")
  H <- nrow(at) + match(rs, h$residue)
  hbd <- wd <- wd_all <- numeric(length(rs))
  for (a in seq_along(rs)) {
    donor <- function(t) type[a] != "PRO" && bonded(xyz[H[a], ], xyz[N[a], ], xyz[O[t], ])
    acceptor <- function(t) type[t] != "PRO" && bonded(xyz[H[t], ], xyz[N[t], ], xyz[O[a], ])
    hbd[a] <- 0.5 * sum(vapply(seq_along(rs), donor, TRUE)) + 0.5 * sum(vapply(seq_along(rs), acceptor, TRUE))
    hn <- ho <- FALSE
    for (t in seq_along(rs)) {              # `continue block8`: stop at the first bond of either kind
      if (donor(t)) { hn <- TRUE; break }
      if (acceptor(t)) { ho <- TRUE; break }
    }
    hn_all <- any(vapply(seq_along(rs), donor, TRUE))
    ho_all <- any(vapply(seq_along(rs), acceptor, TRUE))
    buried <- function(k) a_jar[k] < 0.01
    wd[a] <- 0.5 * (type[a] != "PRO" && !hn && buried(N[a])) + 0.5 * (!ho && buried(O[a]))
    wd_all[a] <- 0.5 * (type[a] != "PRO" && !hn_all && buried(N[a])) + 0.5 * (!ho_all && buried(O[a]))
  }
  rows[[length(rows) + 1L]] <- data.frame(
    pdb = f, residues = length(rs),
    A = compare(jar_of("A"), per_residue(a_jar)), A_box_fixed = compare(jar_of("A"), per_residue(a_fix)),
    A_total_jar = round(sum(a_jar), 2), A_total_box_fixed = round(sum(a_fix), 2),
    HBd = compare(jar_of("HBd"), stats::setNames(hbd, seqno)),
    wDHBd = compare(jar_of("wDHBd(None)"), stats::setNames(wd, seqno)),
    wDHBd_no_early_exit = compare(jar_of("wDHBd(None)"), stats::setNames(wd_all, seqno)))
}
print(do.call(rbind, rows), row.names = FALSE)
