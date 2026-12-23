# Accessible areas of the residue types in the unfolded state (D066).
#
# The unfolded state is the state of maximum exposure. Its model residue is
# -NH-CHR-CO- in isolation: the heavy atoms of the residue without the
# terminal hydroxyl (OXT) and one amide hydrogen (none for proline), with the
# radii and the numerical surface of the R engine (R/r-surface.R).
#
# For each residue type, model residues are taken from structures (bond
# lengths and angles as found there, the amide hydrogen placed by the R
# engine from the previous carbonyl). Their exposure is maximized over the
# free rotations of an isolated residue: the amide hydrogen about N-CA, the
# carbonyl O about CA-C and every side-chain angle chi (proline: the O only;
# the rings of PHE, TYR, TRP, HIS and PRO and the planar end groups are
# rigid). The search is a coordinate ascent on 30-degree steps from the
# conformation of the structure and from random conformations, once for the
# non-polar area (C, S) and once for the polar area (N, O, H). Every residue of
# the structures, isolated in its own conformation, is included as well.
#
# The unfolded non-polar and polar areas of a type are the largest found; the
# total is their sum. A residue of a folded protein can then not exceed them:
# other atoms only bury its surface.
#
# Run from the package root (takes about 15 minutes with 6 workers):
#   Rscript data-raw/unfolded-areas.R [pdb directory] [workers] [residues searched per type]
# Prints the vectors for R/r-surface.R and writes data-raw/unfolded-areas.csv.

args <- commandArgs(trailingOnly = TRUE)
pdb_dir <- if (length(args) >= 1L) args[[1L]] else "ProtDCal_v4.5/Datasets/Pdb_Protein_Format"
workers <- if (length(args) >= 2L) as.integer(args[[2L]]) else 6L
instances_per_type <- if (length(args) >= 3L) as.integer(args[[3L]]) else 5L
random_starts <- 3L
step <- pi / 6
set.seed(20261223)

pkgload::load_all(".", quiet = TRUE)

model_atoms <- list(
  A = "CB", R = c("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"), N = c("CB", "CG", "OD1", "ND2"),
  D = c("CB", "CG", "OD1", "OD2"), C = c("CB", "SG"), Q = c("CB", "CG", "CD", "OE1", "NE2"),
  E = c("CB", "CG", "CD", "OE1", "OE2"), G = character(), H = c("CB", "CG", "ND1", "CD2", "CE1", "NE2"),
  I = c("CB", "CG1", "CG2", "CD1"), L = c("CB", "CG", "CD1", "CD2"), K = c("CB", "CG", "CD", "CE", "NZ"),
  M = c("CB", "CG", "SD", "CE"), F = c("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"), P = c("CB", "CG", "CD"),
  S = c("CB", "OG"), T = c("CB", "OG1", "CG2"),
  W = c("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
  Y = c("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"), V = c("CB", "CG1", "CG2"))
model_atoms <- lapply(model_atoms, function(side) c("N", "CA", "C", "O", side))

# Rotation axes (two atoms) of the side-chain angles chi1-chi4; a rotation
# moves the atoms further from CA than the second atom (remoteness B, G, D,
# E, Z, H in the atom name).
chi_axes <- list(
  R = list(c("CA", "CB"), c("CB", "CG"), c("CG", "CD"), c("CD", "NE")),
  N = list(c("CA", "CB"), c("CB", "CG")), D = list(c("CA", "CB"), c("CB", "CG")), C = list(c("CA", "CB")),
  Q = list(c("CA", "CB"), c("CB", "CG"), c("CG", "CD")), E = list(c("CA", "CB"), c("CB", "CG"), c("CG", "CD")),
  H = list(c("CA", "CB"), c("CB", "CG")), I = list(c("CA", "CB"), c("CB", "CG1")), L = list(c("CA", "CB"), c("CB", "CG")),
  K = list(c("CA", "CB"), c("CB", "CG"), c("CG", "CD"), c("CD", "CE")),
  M = list(c("CA", "CB"), c("CB", "CG"), c("CG", "SD")), F = list(c("CA", "CB"), c("CB", "CG")),
  S = list(c("CA", "CB")), T = list(c("CA", "CB")), W = list(c("CA", "CB"), c("CB", "CG")),
  Y = list(c("CA", "CB"), c("CB", "CG")), V = list(c("CA", "CB")))
remoteness <- function(name) {
  level <- match(substr(name, 2L, 2L), c("B", "G", "D", "E", "Z", "H"))
  level[name %in% c("N", "CA", "C", "O", "H")] <- 0L
  level
}

# Model residues of one structure: atoms (name, element, xyz) of each residue
# with the complete heavy-atom set, plus its amide hydrogen.
structure_models <- function(path) {
  p <- pdc_read_pdb(path)[[1L]]
  at <- p$structure$atoms
  n <- nrow(p$structure$backbone$CA)
  h <- pdc_amide_hydrogens(p)
  out <- list()
  for (i in seq_len(n)) {
    aa <- p$residues[[i]]
    want <- model_atoms[[aa]]
    rows <- which(at$residue == i & at$name %in% want & !at$element %in% c("H", "D"))
    if (is.null(want) || !setequal(at$name[rows], want) || length(rows) != length(want)) next
    if (aa != "P" && !i %in% h$residue) next
    xyz <- as.matrix(at[rows, c("x", "y", "z")])
    name <- at$name[rows]
    element <- at$element[rows]
    if (aa != "P") {
      xyz <- rbind(xyz, h$xyz[match(i, h$residue), ])
      name <- c(name, "H")
      element <- c(element, "H")
    }
    first <- i == 1L || p$chain[[i]] != p$chain[[i - 1L]]
    out[[length(out) + 1L]] <- list(aa = aa, file = basename(path), residue = i, first = first,
                                    name = name, element = element, res_name = at$res_name[rows[[1L]]],
                                    xyz = unname(xyz))
  }
  out
}

model_areas <- function(m, xyz = m$xyz, tess) {
  radius <- pdc_atom_radius(rep(m$res_name, length(m$name)), m$name, m$element) + pdc_constant("surface", "probe")
  a <- pdc_atom_areas(xyz, radius, tess)
  polar <- m$element %in% c("N", "O", "H")
  c(nonpolar = sum(a[!polar]), polar = sum(a[polar]))
}

rotate <- function(xyz, rows, from, to, angle) {
  if (!length(rows)) return(xyz)
  u <- to - from
  u <- u / sqrt(sum(u^2))
  v <- sweep(xyz[rows, , drop = FALSE], 2L, from)
  cross <- cbind(u[2] * v[, 3] - u[3] * v[, 2], u[3] * v[, 1] - u[1] * v[, 3], u[1] * v[, 2] - u[2] * v[, 1])
  rotated <- v * cos(angle) + cross * sin(angle) + outer(as.vector(v %*% u), u) * (1 - cos(angle))
  xyz[rows, ] <- sweep(rotated, 2L, from, "+")
  xyz
}

# Free rotations of a model residue: axis atoms and moved atoms.
model_moves <- function(m) {
  at <- function(x) match(x, m$name)
  moves <- list()
  if ("H" %in% m$name) moves$H <- list(axis = at(c("N", "CA")), rows = at("H"))
  moves$O <- list(axis = at(c("CA", "C")), rows = at("O"))
  level <- remoteness(m$name)
  for (k in seq_along(chi_axes[[m$aa]])) {
    axis <- chi_axes[[m$aa]][[k]]
    moves[[paste0("chi", k)]] <- list(axis = at(axis), rows = which(level > remoteness(axis[[2L]])))
  }
  moves
}

apply_move <- function(xyz, move, angle) rotate(xyz, move$rows, xyz[move$axis[[1L]], ], xyz[move$axis[[2L]], ], angle)

# Coordinate ascent of one component from one start.
ascend <- function(m, xyz, moves, component, tess) {
  best <- model_areas(m, xyz, tess)[[component]]
  repeat {
    improved <- FALSE
    for (move in moves) {
      for (k in seq_len(11L)) {
        trial <- apply_move(xyz, move, k * step)
        value <- model_areas(m, trial, tess)[[component]]
        if (value > best + 1e-9) {
          best <- value
          xyz <- trial
          improved <- TRUE
        }
      }
    }
    if (!improved) break
  }
  best
}

search_model <- function(m) {
  tess <- pdc_tessellation()
  moves <- model_moves(m)
  starts <- c(list(m$xyz), lapply(seq_len(random_starts), function(s) {
    xyz <- m$xyz
    for (move in moves) xyz <- apply_move(xyz, move, sample(0:11, 1L) * step)
    xyz
  }))
  c(nonpolar = max(vapply(starts, ascend, numeric(1), m = m, moves = moves, component = "nonpolar", tess = tess)),
    polar = max(vapply(starts, ascend, numeric(1), m = m, moves = moves, component = "polar", tess = tess)))
}

files <- list.files(pdb_dir, pattern = "\\.pdb$", full.names = TRUE)
models <- unlist(lapply(files, structure_models), recursive = FALSE)
cat(length(models), "model residues from", length(files), "structures\n")

# Every residue in its own conformation.
tess <- pdc_tessellation()
own <- t(vapply(models, function(m) model_areas(m, tess = tess), numeric(2)))
type <- vapply(models, `[[`, "", "aa")

# Searched residues: up to `instances_per_type` per type, not the first of a
# chain (its hydrogen has no previous carbonyl).
pick <- unlist(lapply(split(seq_along(models), type), function(k) {
  k <- k[!vapply(models[k], `[[`, TRUE, "first")]
  if (length(k) > instances_per_type) sort(sample(k, instances_per_type)) else k
}))
cl <- parallel::makePSOCKcluster(workers)
parallel::clusterCall(cl, function() suppressMessages(pkgload::load_all(".", quiet = TRUE)))
parallel::clusterExport(cl, c("model_areas", "rotate", "model_moves", "apply_move", "ascend", "chi_axes",
                              "remoteness", "random_starts", "step"))
parallel::clusterSetRNGStream(cl, 20261223)
searched <- do.call(rbind, parallel::parLapplyLB(cl, models[pick], search_model))
parallel::stopCluster(cl)

aa <- pdc_aa1
best <- function(component) {
  vapply(aa, function(a) max(own[type == a, component], searched[type[pick] == a, component], -Inf), numeric(1))
}
result <- data.frame(
  aa = aa, nonpolar = best("nonpolar"), polar = best("polar"),
  own_nonpolar = vapply(aa, function(a) max(own[type == a, "nonpolar"]), numeric(1)),
  own_polar = vapply(aa, function(a) max(own[type == a, "polar"]), numeric(1)),
  residues = as.vector(table(factor(type, levels = aa))),
  searched = as.vector(table(factor(type[pick], levels = aa))))
result$total <- result$nonpolar + result$polar
result$legacy_total <- unname(pdc_constant("legacy", "area_unfolded"))
utils::write.csv(result, "data-raw/unfolded-areas.csv", row.names = FALSE)
print(result, digits = 6)
# Rounded up, so that no residue can exceed the stored values: the `value`
# lines of unfolded_state/nonpolar and unfolded_state/polar in the constants
# file (inst/constants/r-engine.yml).
yaml_map <- function(x) paste0("{", paste0(aa, ": ", format(ceiling(x * 1e4) / 1e4, digits = 10, trim = TRUE), collapse = ", "), "}")
cat("\nunfolded_state/nonpolar  value:", yaml_map(result$nonpolar), "\n")
cat("unfolded_state/polar     value:", yaml_map(result$polar), "\n")
