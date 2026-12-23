# Accessible areas of the residue types in the unfolded state (D066).
#
# The unfolded state is the state of maximum exposure. Its model residue is
# -NH-CHR-CO- (heavy atoms without the terminal hydroxyl OXT, one amide
# hydrogen, none for proline) within a chain: the atoms of the two flanking
# peptide units that every residue of a chain has, CA, C and O of residue
# i - 1 and N and CA of residue i + 1, bury part of it in every conformation
# and are kept as neighbours. Only the residue's own atoms are counted, with
# the radii and the numerical surface of the R engine (R/r-surface.R). The
# flanking units are those of glycine neighbours without the hydrogen of
# residue i + 1 (proline has none), the least a neighbour can bury.
#
# A residue without a bonded neighbour on one side (first or last residue of
# a chain, or next to a gap) can be more exposed: four variants are
# estimated, internal (both flanking units), chain start (no residue i - 1),
# chain end (no residue i + 1) and isolated (neither).
#
# For each residue type, model residues are taken from structures (bond
# lengths and angles as found there, the amide hydrogen placed by the R
# engine from the previous carbonyl). Their exposure is maximized over the
# free rotations: phi (the amide hydrogen with the preceding peptide unit
# about N-CA; not for proline), psi (the carbonyl O with the following unit
# about CA-C) and every side-chain angle chi (the rings of PHE, TYR, TRP, HIS
# and PRO and the planar end groups are rigid). The search is a coordinate
# ascent on 30-degree steps from the conformation of the structure and from
# random conformations, once for the non-polar area (C, S) and once for the
# polar area (N, O, H). Every residue of the structures in its own
# conformation is included as well.
#
# The unfolded non-polar and polar areas of a type are the largest found; the
# total is their sum. A residue of a folded protein can then not exceed them:
# other atoms only bury its surface.
#
# Run from the package root (takes about an hour with 7 workers):
#   Rscript data-raw/unfolded-areas.R [pdb directory] [workers] [residues searched per type]
# Prints the maps for the constants file and writes data-raw/unfolded-areas.csv.

args <- commandArgs(trailingOnly = TRUE)
pdb_dir <- if (length(args) >= 1L) args[[1L]] else "ProtDCal_v4.5/Datasets/Pdb_Protein_Format"
workers <- if (length(args) >= 2L) as.integer(args[[2L]]) else 7L
instances_per_type <- if (length(args) >= 3L) as.integer(args[[3L]]) else 5L
random_starts <- 3L
step <- pi / 6
set.seed(20261223)
variants <- c("internal", "chain_start", "chain_end", "isolated")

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
flank_previous <- c("CA", "C", "O")
flank_next <- c("N", "CA")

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

# Model residues of one structure: atoms (name, element, xyz, own) of each
# residue with the complete heavy-atom set and its amide hydrogen, followed
# by the atoms of the flanking peptide units where the neighbour is bonded
# (role "previous" or "next").
structure_models <- function(path) {
  p <- pdc_read_pdb(path)[[1L]]
  at <- p$structure$atoms
  n <- nrow(p$structure$backbone$CA)
  h <- pdc_amide_hydrogens(p)
  ends <- pdc_residue_ends(p)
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
    res_name <- at$res_name[rows]
    role <- rep("own", length(rows))
    if (aa != "P") {
      xyz <- rbind(xyz, h$xyz[match(i, h$residue), ])
      name <- c(name, "H")
      element <- c(element, "H")
      res_name <- c(res_name, res_name[[1L]])
      role <- c(role, "own")
    }
    add_flank <- function(j, atoms, what) {
      r <- which(at$residue == j & at$name %in% atoms)
      if (length(r) != length(atoms)) return(FALSE)
      r <- r[match(atoms, at$name[r])]
      xyz <<- rbind(xyz, as.matrix(at[r, c("x", "y", "z")]))
      name <<- c(name, at$name[r])
      element <<- c(element, at$element[r])
      res_name <<- c(res_name, rep("GLY", length(r)))
      role <<- c(role, rep(what, length(r)))
      TRUE
    }
    previous <- ends$previous[[i]] && add_flank(i - 1L, flank_previous, "previous")
    following <- ends$following[[i]] && add_flank(i + 1L, flank_next, "next")
    out[[length(out) + 1L]] <- list(aa = aa, file = basename(path), residue = i, previous = previous,
                                    following = following, name = name, element = element,
                                    res_name = res_name, role = role, xyz = unname(xyz))
  }
  out
}

# The model of one variant: the residue with the flanking units it keeps.
model_variant <- function(m, variant) {
  keep <- m$role == "own" |
    (m$role == "previous" & variant %in% c("internal", "chain_end")) |
    (m$role == "next" & variant %in% c("internal", "chain_start"))
  if (variant %in% c("internal", "chain_end") && !m$previous) return(NULL)
  if (variant %in% c("internal", "chain_start") && !m$following) return(NULL)
  m[c("name", "element", "res_name", "role")] <- lapply(m[c("name", "element", "res_name", "role")], `[`, keep)
  m$xyz <- m$xyz[keep, , drop = FALSE]
  m
}

model_areas <- function(m, xyz = m$xyz, tess) {
  radius <- pdc_atom_radius(m$res_name, m$name, m$element) + pdc_constant("surface", "probe")
  a <- pdc_atom_areas(xyz, radius, tess)
  own <- m$role == "own"
  polar <- m$element %in% c("N", "O", "H")
  c(nonpolar = sum(a[own & !polar]), polar = sum(a[own & polar]))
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
  own <- m$role == "own"
  at <- function(x) which(own & m$name %in% x)[match(x, m$name[own & m$name %in% x])]
  moves <- list()
  if (m$aa != "P") moves$phi <- list(axis = at(c("N", "CA")), rows = c(at("H"), which(m$role == "previous")))
  moves$psi <- list(axis = at(c("CA", "C")), rows = c(at("O"), which(m$role == "next")))
  level <- remoteness(m$name)
  for (k in seq_along(chi_axes[[m$aa]])) {
    axis <- chi_axes[[m$aa]][[k]]
    moves[[paste0("chi", k)]] <- list(axis = at(axis), rows = which(own & level > remoteness(axis[[2L]])))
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
type <- vapply(models, `[[`, "", "aa")
cat(length(models), "model residues from", length(files), "structures\n")

# Every residue in its own conformation, in every variant its neighbours allow.
tess <- pdc_tessellation()
own <- lapply(stats::setNames(variants, variants), function(v) {
  t(vapply(models, function(m) {
    mv <- model_variant(m, v)
    if (is.null(mv)) c(nonpolar = NA_real_, polar = NA_real_) else model_areas(mv, tess = tess)
  }, numeric(2)))
})

# Searched residues: up to `instances_per_type` per type among those with
# both neighbours bonded, each in the four variants.
pick <- unlist(lapply(split(seq_along(models), type), function(k) {
  k <- k[vapply(models[k], function(m) m$previous && m$following, TRUE)]
  if (length(k) > instances_per_type) sort(sample(k, instances_per_type)) else k
}))
jobs <- expand.grid(model = pick, variant = variants, stringsAsFactors = FALSE)
cl <- parallel::makePSOCKcluster(workers)
parallel::clusterCall(cl, function() suppressMessages(pkgload::load_all(".", quiet = TRUE)))
parallel::clusterExport(cl, c("model_areas", "rotate", "model_moves", "apply_move", "ascend", "chi_axes",
                              "remoteness", "random_starts", "step", "model_variant", "search_model"))
parallel::clusterSetRNGStream(cl, 20261223)
searched <- do.call(rbind, parallel::parLapplyLB(cl, lapply(seq_len(nrow(jobs)), function(j) model_variant(models[[jobs$model[[j]]]], jobs$variant[[j]])), search_model))
parallel::stopCluster(cl)

aa <- pdc_aa1
best <- function(variant, component) {
  s <- searched[jobs$variant == variant, component]
  ts <- type[jobs$model[jobs$variant == variant]]
  vapply(aa, function(a) max(own[[variant]][type == a, component], s[ts == a], -Inf, na.rm = TRUE), numeric(1))
}
result <- do.call(rbind, lapply(variants, function(v) data.frame(
  variant = v, aa = aa, nonpolar = best(v, "nonpolar"), polar = best(v, "polar"),
  own_nonpolar = vapply(aa, function(a) max(own[[v]][type == a, "nonpolar"], -Inf, na.rm = TRUE), numeric(1)),
  own_polar = vapply(aa, function(a) max(own[[v]][type == a, "polar"], -Inf, na.rm = TRUE), numeric(1)),
  residues = vapply(aa, function(a) sum(type == a & !is.na(own[[v]][, "nonpolar"])), numeric(1)),
  searched = as.vector(table(factor(type[pick], levels = aa))))))
result$total <- result$nonpolar + result$polar
result$legacy_total <- unname(pdc_constant("legacy", "area_unfolded"))[match(result$aa, aa)]
utils::write.csv(result, "data-raw/unfolded-areas.csv", row.names = FALSE)
print(result, digits = 6, row.names = FALSE)
# Rounded up, so that no residue can exceed the stored values: the `value`
# lines of the section unfolded_state of the constants file
# (inst/constants/r-engine.yml).
yaml_map <- function(x) paste0("{", paste0(aa, ": ", format(ceiling(x * 1e4) / 1e4, digits = 10, trim = TRUE), collapse = ", "), "}")
for (v in variants) for (component in c("nonpolar", "polar")) {
  key <- if (v == "internal") component else paste0(component, "_", v)
  cat(sprintf("\nunfolded_state/%-22s value: %s\n", key, yaml_map(result[result$variant == v, component])))
}
