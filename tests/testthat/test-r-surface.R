# Accessible surface of the R engine. Numbers marked JAR were measured with
# ProtDCal 4.0 on residues whose atoms are 50 A apart (every atom fully
# exposed), which fixes the radii and the unfolded areas exactly.

isolated_residue <- function(res, atoms) {
  line <- function(serial, name, x) {
    sprintf("ATOM  %5d %-4s %3s A   1    %8.3f%8.3f%8.3f  1.00  0.00          %2s", serial,
            if (nchar(name) < 4) paste0(" ", name) else name, res, x, 0, 0, substr(name, 1, 1))
  }
  path <- file.path(tempfile(), paste0(res, ".pdb"))
  dir.create(dirname(path))
  writeLines(c(mapply(line, seq_along(atoms), atoms, 50 * seq_along(atoms)), "END"), path)
  path
}

test_that("isolated atoms give the JAR's A exactly; DA uses the unfolded areas of maximum exposure (D066)", {
  # JAR: A, DA, DAnp (DA = A - A(unfolded) in 4.0).
  jar <- list(GLY = c(561.842430168, 492.719101558, 213.225659794), ALA = c(698.690206158, 595.501268358, 315.778426265),
              SER = c(797.210551775, 684.636154575, 337.094040225), CYS = c(827.369841249, 698.378038749, 410.087383176),
              LYS = c(1229.996355733, 1020.086314333, 677.494943156))
  side <- list(GLY = character(), ALA = "CB", SER = c("CB", "OG"), CYS = c("CB", "SG"), LYS = c("CB", "CG", "CD", "CE", "NZ"))
  for (res in names(jar)) {
    path <- isolated_residue(res, c("N", "CA", "C", "O", side[[res]]))
    got <- unname(unlist(pdc_calculate(path, c("A_NO_PRT_N1", "DA_NO_PRT_N1", "DAnp_NO_PRT_N1"))[1, -1L]))
    k <- match(res, pdc_aa3)
    # N, CA and C on one line define no plane: the R engine places no amide
    # hydrogen (D056); ProtDCal's degenerate fit counts a fully exposed one.
    h_sphere <- 4 * pi * (pdc_constant("surface", "radius_element")[["H"]] + pdc_constant("surface", "probe"))^2
    expect_equal(got[[1L]], jar[[res]][[1L]] - h_sphere, tolerance = 1e-8, info = res)
    expect_equal(got[[2L]], got[[1L]] - pdc_unfolded_areas("total", "isolated")[[k]], tolerance = 1e-8, info = res)
    # The legacy table of unfolded areas is A - DA of ProtDCal.
    expect_equal(jar[[res]][[1L]] - jar[[res]][[2L]], pdc_constant("legacy", "area_unfolded")[[k]], tolerance = 1e-6, info = res)
  }
  # Single atoms: 4 pi (r + 1.4)^2 with the JAR's radii (backbone C 1.7, CA 1.9).
  for (atom in list(c("N", 3.1), c("CA", 3.3), c("C", 3.1), c("O", 2.8), c("CB", 3.3))) {
    a <- pdc_calculate(isolated_residue("ALA", atom[1]), "A_NO_PRT_N1")$A_NO_PRT_N1
    expect_equal(a, 4 * pi * as.numeric(atom[2])^2, tolerance = 1e-12, info = atom[1])
  }
  expect_identical(pdc_atom_radius(c("ARG", "TYR", "PHE", "ASP", "MET"), c("CZ", "CZ", "CZ", "OD1", "SD"), c("C", "C", "C", "O", "S")),
                   c(1.7, 1.8, 1.9, 1.4, 1.8))
})

test_that("the numerical surface: tessellation and burial", {
  tess <- pdc_tessellation(4L)
  expect_identical(tess$total, 3840L)
  expect_identical(nrow(tess$points), 642L)
  expect_identical(sum(tess$weight), 3840L)
  # Two touching spheres of equal radius at distance R: each loses a cap of
  # height R/2, i.e. a quarter of its area (exact for the continuous sphere).
  a <- pdc_atom_areas(rbind(c(0, 0, 0), c(3, 0, 0)), c(3, 3))
  expect_equal(a, rep(0.75 * 4 * pi * 9, 2), tolerance = 0.01)
  # A sphere inside a larger one is buried.
  expect_identical(pdc_atom_areas(rbind(c(0, 0, 0), c(0.1, 0, 0)), c(1, 5))[1], 0)
})

test_that("surface groups and indices on 1UBQ", {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  one <- list(one = stats::setNames(rep(1, 20), pdc_aa1))
  x <- pdc_calculate(path, c("A_NO_PRT_N1", "one_NO_INT5_N1", "one_NO_SUP5_N1", "wSp(None)_NO_PRT_N1", "one_NO_PRT_N1"),
                     properties = one)
  # wSp counts the residues above 5 % of their unfolded area; INT is the rest.
  # With the unfolded areas of D066: 16 internal, 60 superficial. SUP holds the
  # same residues as wSp; in IDL runs of ProtDCal 4.0 it holds the internal
  # ones (D040).
  expect_identical(x$one_NO_INT5_N1, 15)
  expect_identical(x[["wSp(None)_NO_PRT_N1"]], 61)
  expect_identical(x$one_NO_SUP5_N1, 61)
  # With ProtDCal's own unfolded areas the rule gives the JAR's 61 superficial
  # residues too (15 internal); at higher thresholds the tables differ (D066):
  # 44 against 52 at 25 %, 9 against 28 at 50 %.
  legacy_u <- pdc_residue_unfolded(p <- pdc_read_pdb(path)[[1L]], pdc_constant("legacy", "area_unfolded"))
  expect_identical(vapply(c(25, 50), function(k) sum(pdc_surface_residues(p, k)), integer(1)), c(44L, 9L))
  expect_identical(vapply(c(25, 50), function(k) sum(pdc_surface_residues(p, k, legacy_u)), integer(1)), c(52L, 28L))
  p <- pdc_read_pdb(path)[[1L]]
  expect_identical(sum(pdc_surface_residues(p, 5, pdc_residue_unfolded(p, pdc_constant("legacy", "area_unfolded")))), 61L)
  # The bound belongs to SUP (area >= p %, as in ProtDCal 4.0): at 0 % every
  # residue is superficial and INT0 is empty (undefined).
  zero <- pdc_calculate(path, c("one_NO_SUP0_N1", "one_NO_INT0_N1"), properties = one)
  expect_identical(zero$one_NO_SUP0_N1, 76)
  expect_true(is.na(zero$one_NO_INT0_N1))
  # Each INT/SUP tag has its own threshold, alone or with others (D041); INT
  # and SUP of one threshold are complementary (D040).
  tags <- paste0("one_NO_", c("INT5", "SUP5", "INT25", "SUP25", "INT50", "SUP50"), "_N1")
  together <- unlist(pdc_calculate(path, tags, properties = one)[1, tags])
  alone <- vapply(tags, function(t) pdc_calculate(path, t, properties = one)[[t]], numeric(1))
  expect_identical(together, alone)
  expect_identical(unname(together[c(TRUE, FALSE)] + together[c(FALSE, TRUE)]), c(76, 76, 76))
  # No residue of 1UBQ reaches 95 % of its unfolded area (the most exposed,
  # the C-terminal glycine, 67.6 %; D066): SUP95 is empty (undefined) and
  # INT95 holds every residue.
  high <- pdc_calculate(path, c("one_NO_INT95_N1", "one_NO_SUP95_N1"), properties = one)
  expect_identical(high$one_NO_INT95_N1, 76)
  expect_true(is.na(high$one_NO_SUP95_N1))
  # The JAR gives 5224.16 for A (about 9 % more, D038).
  expect_equal(x$A_NO_PRT_N1, 5224.161, tolerance = 0.12)
})

test_that("DA, DAnp and the polar difference are never positive (D066)", {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  p <- pdc_read_pdb(path)[[1L]]
  a <- pdc_residue_areas(p)
  for (end in c("internal", "chain_start", "chain_end", "isolated")) {
    expect_equal(pdc_unfolded_areas("total", end), pdc_unfolded_areas("nonpolar", end) + pdc_unfolded_areas("polar", end))
  }
  # A residue with fewer bonded neighbours is more exposed.
  expect_true(all(pdc_unfolded_areas("total") < pdc_unfolded_areas("total", "chain_start")))
  expect_true(all(pdc_unfolded_areas("total") < pdc_unfolded_areas("total", "chain_end")))
  expect_true(all(pdc_unfolded_areas("total", "chain_start") < pdc_unfolded_areas("total", "isolated")))
  expect_true(all(pdc_unfolded_areas("total", "chain_end") < pdc_unfolded_areas("total", "isolated")))
  # 1UBQ: the first residue takes the values without a preceding residue, the
  # last those without a following one, the others the internal values.
  ends <- pdc_residue_ends(p)
  expect_identical(which(!ends$previous), 1L)
  expect_identical(which(!ends$following), 76L)
  u <- pdc_residue_unfolded(p)
  expect_equal(u[c(1L, 2L, 76L)], unname(c(pdc_unfolded_areas("total", "chain_start")[["M"]], pdc_unfolded_areas("total")[["Q"]],
                                           pdc_unfolded_areas("total", "chain_end")[["G"]])))
  expect_true(all(a$total <= u))
  expect_true(all(a$nonpolar <= pdc_residue_unfolded(p, part = "nonpolar")))
  expect_true(all(a$total - a$nonpolar <= pdc_residue_unfolded(p, part = "polar")))
  # A gap (C(i-1)-N(i) above 2 A) ends the chain on both sides.
  q <- p
  q$structure$backbone$N[40L, ] <- q$structure$backbone$N[40L, ] + c(3, 0, 0)
  expect_identical(which(!pdc_residue_ends(q)$previous), c(1L, 40L))
  expect_identical(which(!pdc_residue_ends(q)$following), c(39L, 76L))
  x <- pdc_calculate(path, c("DA_NO_PRT_MX", "DAnp_NO_PRT_MX"))
  expect_true(x$DA_NO_PRT_MX < 0 && x$DAnp_NO_PRT_MX < 0)
  # The legacy table is exceeded by some residues of 1UBQ.
  legacy <- pdc_constant("legacy", "area_unfolded")
  legacy_np <- pdc_constant("legacy", "area_unfolded_nonpolar")
  k <- match(p$residues, pdc_aa1)
  expect_gt(sum(a$total > legacy[k]) + sum(a$total - a$nonpolar > (legacy - legacy_np)[k]), 0L)
})

test_that("areas: one amide hydrogen per residue but proline, file hydrogens and OXT left out", {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  base <- pdc_residue_areas(pdc_read_pdb(path)[[1L]])
  lines <- readLines(path)
  atom <- which(startsWith(lines, "ATOM  "))
  # Old files carry a record serial in columns 73-80, not an element.
  old <- lines
  old[atom] <- paste0(substr(formatC(old[atom], width = -80L), 1L, 72L), sprintf("1UBQ%04d", seq_along(atom)))
  # Explicit hydrogens in the file change nothing.
  n_atoms <- atom[substr(lines[atom], 13L, 16L) == " N  "]
  h <- vapply(n_atoms, function(i) {
    x <- as.numeric(substring(lines[i], c(31L, 39L, 47L), c(38L, 46L, 54L))) + c(0.6, 0.6, 0.5)
    paste0(substr(lines[i], 1L, 12L), " H  ", substr(lines[i], 17L, 30L), sprintf("%8.3f%8.3f%8.3f", x[1], x[2], x[3]),
           "  1.00  0.00           H")
  }, "")
  with_h <- unlist(lapply(seq_along(lines), function(i) c(lines[i], h[match(i, n_atoms)][!is.na(match(i, n_atoms))])))
  for (variant in list(old, with_h)) {
    file <- file.path(tempfile(), "1UBQ.pdb")
    dir.create(dirname(file))
    writeLines(variant, file)
    got <- pdc_residue_areas(pdc_read_pdb(file)[[1L]])
    expect_equal(got$total, base$total, tolerance = 1e-12)
    expect_equal(got$nonpolar, base$nonpolar, tolerance = 1e-12)
  }
  # Proline gets no amide hydrogen (D064); OXT is not part of residue 76.
  p <- pdc_read_pdb(path)[[1L]]
  expect_false(any(pdc_amide_hydrogens(p)$residue %in% which(p$residues == "P")))
  no_oxt <- file.path(tempfile(), "1UBQ.pdb")
  dir.create(dirname(no_oxt))
  writeLines(lines[!grepl("^ATOM.{8} OXT", lines)], no_oxt)
  expect_lt(base$total[76L], pdc_residue_areas(pdc_read_pdb(no_oxt)[[1L]])$total[76L])
})

test_that("water and interfacial indices of the folded state (1UBQ, JAR values)", {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  tags <- c("W(F)_NO_PRT_N1", "W(F)_NO_PRT_N2", "W(F)_NO_PRT_V", "Gw(F)_NO_PRT_N1", "Gw(F)_NO_PRT_MN",
            "DGw_NO_PRT_N1", "DGw_NO_PRT_MX", "Gs(F)_NO_PRT_N1", "DGs_NO_PRT_N1", "Gw(U)_NO_PRT_N1")
  x <- unlist(pdc_calculate(path, c(tags, "Gs(U)_NO_PRT_N1"))[1, c(tags, "Gs(U)_NO_PRT_N1")])
  # The rule of ProtDCal, with its own unfolded areas, gives the JAR's values
  # exactly: waters of surface residues whose C-alpha lies within dHSG, the
  # residue itself included, 0 for internal residues (D043); kw = 0.295857 (D042;
  # refitted in the R engine, D068-D073).
  p <- pdc_read_pdb(path)[[1L]]
  legacy <- pdc_residue_unfolded(p, pdc_constant("legacy", "area_unfolded"))
  w <- pdc_folded_waters(p, list(dHSG = 9.4), unfolded = legacy)
  gw <- pdc_water_free_energy(w$W, w$N)
  dgw <- 0.295857 * (gw - pdc_sequence_thermo(p, "Gw(U)"))
  expect_equal(c(sum(w$W), sum(gw), min(gw), sum(dgw), max(dgw)), c(1479, -1152.880832, -44.744997, -88.65619, 8.032601),
               tolerance = 1e-8)
  # The R engine compares with the unfolded areas of D066: for 1UBQ the same
  # 61 residues are superficial at 5 %, so W(F) and Gw(F) are the JAR's; DGw
  # is the JAR's divided by 0.295857 and times the R engine's kw (D068-D073).
  kw <- pdc_constant("water", "kw")
  expect_equal(unname(x[1:5]), c(1479, 201.5614050358, 157.931754386, -1152.8808318916, -44.7449967953), tolerance = 1e-10)
  expect_equal(unname(x[6:7]) / kw, c(-299.6589227131, 27.1502815097), tolerance = 1e-10)
  expect_equal(x[["DGw_NO_PRT_N1"]], kw * (x[["Gw(F)_NO_PRT_N1"]] - x[["Gw(U)_NO_PRT_N1"]]))
  expect_equal(0.295857 / kw * x[["DGw_NO_PRT_N1"]], -88.65619, tolerance = 1e-8)
  # Gs(F) = HP * A inherits the area difference (D038): JAR -9565.70.
  expect_equal(x[["Gs(F)_NO_PRT_N1"]], -9565.696518, tolerance = 0.15)
  # Gs(U) = HP * A^U and DGs = Gs(F) - Gs(U), with the unfolded areas of D066;
  # with ProtDCal's areas Gs(U) is the JAR's -7289.559334.
  hp <- pdc_residue_properties$HP[match(p$residues, pdc_aa1)]
  expect_equal(x[["Gs(U)_NO_PRT_N1"]], sum(hp * pdc_residue_unfolded(p)), tolerance = 1e-12)
  expect_equal(x[["DGs_NO_PRT_N1"]], x[["Gs(F)_NO_PRT_N1"]] - x[["Gs(U)_NO_PRT_N1"]], tolerance = 1e-12)
  expect_equal(sum(hp * legacy), -7289.559334, tolerance = 1e-9)
  # The surface rule of the water indices is fixed at 5 % (D043): W(F) does
  # not follow percent_area, whereas wSp does.
  at <- function(...) unlist(pdc_calculate(path, c("W(F)_NO_PRT_N1", "wSp(None)_NO_PRT_N1"), settings = list(...))[1, -1L])
  expect_identical(unname(at(percent_area = 25)[1]), 1479)
  expect_identical(unname(at(percent_area = 75)[1]), 1479)
  expect_lt(at(percent_area = 75)[[2]], at(percent_area = 25)[[2]])
  # dHSG is the distance (JAR: always 9.4 A, D061).
  expect_gt(at(dHSG = 10.6)[[1]], 1479)
  expect_lt(at(dHSG = 7.6)[[1]], 1479)
})

test_that("ProtDCal 4.5 behaviour behind the legacy notes of D040, D041, D043 and D061", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  one <- list(one = stats::setNames(rep(1, 20), pdc_aa1))
  # An area tag first: INT/SUP fail in IDL runs without one (D037).
  idl <- function(tags) {
    unlist(oracle_idl(list(a = c("A_NO_PRT_N1", tags)), pdb = path, properties = one)$tables$a[1, tags])
  }
  # IDL, one tag: SUP<p> holds the internal residues (D040); INT0.0 the
  # superficial ones, since no residue is internal.
  expect_identical(unname(idl("one_NO_INT5.0_N1")), 15)
  expect_identical(unname(idl("one_NO_SUP5.0_N1")), 15)
  expect_identical(unname(idl("one_NO_INT0.0_N1")), 76)
  # IDL, several tags: one INT group and one SUP group (D041).
  expect_identical(unname(idl(paste0("one_NO_", c("INT5.0", "SUP5.0", "INT25.0", "SUP25.0"), "_N1"))), rep(24, 4))
  expect_identical(unname(idl(paste0("one_NO_", c("INT25.0", "INT5.0"), "_N1"))), c(15, 15))
  # Project runs: INT and SUP from the parameter `area` are correct.
  p <- oracle_project(list(indices = "A", user_defined = "one", groups = c("INT", "SUP"), invariants = "N1"),
                      pdb = path, properties = one)$table
  expect_identical(unname(unlist(p[1, c("one_NO_INT5.0_N1", "one_NO_SUP5.0_N1")])), c(15, 61))
  # Water indices: the same W(F) for area 25 and for dHSG 7.6 (D043, D061).
  w <- function(area, dhsg) {
    oracle_project(list(indices = "W(F)", groups = "PRT", invariants = "N1",
                        parameters = c("4.0", "8.0", area, dhsg, "3.0", "50", "5", "3")), pdb = path)$table[1, "W(F)_NO_PRT_N1"]
  }
  expect_identical(c(w("5.0", "9.4"), w("25.0", "9.4"), w("5.0", "7.6")), rep(1479, 3))
})

test_that("the non-polar area of every isolated residue type equals ProtDCal 4.0", {
  # JAR: DAnp of each residue type with its atoms 50 A apart; the non-polar
  # area of the R engine minus it is the legacy unfolded non-polar area.
  jar <- c(GLY = 213.225660, ALA = 315.778426, SER = 337.094040, CYS = 410.087383, THR = 447.487173, VAL = 543.848917,
           LEU = 648.975433, ILE = 652.569183, MET = 616.075479, PRO = 560.261941, PHE = 1034.008716, TYR = 1049.728168,
           TRP = 1301.959069, HIS = 690.863953, LYS = 677.494943, ARG = 703.918878, ASP = 461.374147, GLU = 573.035331,
           ASN = 468.711683, GLN = 581.485218)
  side <- list(GLY = character(), ALA = "CB", SER = c("CB", "OG"), CYS = c("CB", "SG"), THR = c("CB", "OG1", "CG2"),
               VAL = c("CB", "CG1", "CG2"), LEU = c("CB", "CG", "CD1", "CD2"), ILE = c("CB", "CG1", "CG2", "CD1"),
               MET = c("CB", "CG", "SD", "CE"), PRO = c("CB", "CG", "CD"), PHE = c("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
               TYR = c("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
               TRP = c("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"), HIS = c("CB", "CG", "ND1", "CD2", "CE1", "NE2"),
               LYS = c("CB", "CG", "CD", "CE", "NZ"), ARG = c("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
               ASP = c("CB", "CG", "OD1", "OD2"), GLU = c("CB", "CG", "CD", "OE1", "OE2"), ASN = c("CB", "CG", "OD1", "ND2"),
               GLN = c("CB", "CG", "CD", "OE1", "NE2"))
  got <- t(vapply(names(jar), function(res) {
    path <- isolated_residue(res, c("N", "CA", "C", "O", side[[res]]))
    c(np = pdc_residue_areas(pdc_read_pdb(path)[[1L]])$nonpolar, DAnp = pdc_calculate(path, "DAnp_NO_PRT_N1")$DAnp_NO_PRT_N1)
  }, numeric(2)))
  k <- match(names(jar), pdc_aa3)
  expect_equal(unname(got[, "np"] - jar), unname(pdc_constant("legacy", "area_unfolded_nonpolar")[k]), tolerance = 1e-6)
  expect_equal(unname(got[, "DAnp"]), unname(got[, "np"] - pdc_unfolded_areas("nonpolar", "isolated")[k]), tolerance = 1e-8)
})

test_that("amide hydrogens: ProtDCal's template fitted residue by residue (D056)", {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  p <- pdc_read_pdb(path)[[1L]]
  bb <- p$structure$backbone
  h <- pdc_amide_hydrogens(p)
  # One per residue but proline; the first residue has one too.
  expect_identical(h$residue, which(p$residues != "P"))
  unit <- function(v) v / sqrt(sum(v^2))
  angle <- function(a, b) acos(sum(unit(a) * unit(b))) * 180 / pi
  for (k in seq_along(h$residue)) {
    i <- h$residue[[k]]
    nh <- h$xyz[k, ] - bb$N[i, ]
    third <- if (i == 1L) bb$C[i, ] else bb$C[i - 1L, ]
    # The template's N-H (1.012 A within a chain, 1.020 A at its start); H in
    # the plane of N, CA and the C of the fit, about 120 degrees from CA.
    t <- matrix(pdc_constant("hydrogen_bond", if (i == 1L) "template_chain_start" else "template_internal"), 4L, byrow = TRUE)
    expect_equal(sqrt(sum(nh^2)), sqrt(sum((t[4L, ] - t[1L, ])^2)), tolerance = 1e-12)
    normal <- unit(c((bb$CA[i, ] - bb$N[i, ])[c(2, 3, 1)] * (third - bb$N[i, ])[c(3, 1, 2)] -
                     (bb$CA[i, ] - bb$N[i, ])[c(3, 1, 2)] * (third - bb$N[i, ])[c(2, 3, 1)]))
    expect_lt(abs(sum(normal * unit(nh))), 1e-12)
    expect_lt(abs(angle(nh, bb$CA[i, ] - bb$N[i, ]) - 120), 6)
  }
  # The H-bond test uses the same hydrogens.
  lines <- readLines(path)
  write_pdb <- function(x) {
    file <- file.path(tempfile(), "x.pdb")
    dir.create(dirname(file))
    writeLines(x, file)
    pdc_read_pdb(file)[[1L]]
  }
  # A gap: residue 31 follows 29. Its hydrogen is fitted like a bonded one,
  # on a virtual previous C at phi = gap_phi: the template's N-H, in the plane
  # of N, CA and that C, so that H-N-CA-C is gap_phi + 180 degrees. The
  # others keep their hydrogens.
  gap <- write_pdb(lines[!grepl("^ATOM.{18}  30 ", lines)])
  hg <- pdc_amide_hydrogens(gap)
  at <- which(gap$structure$residue_number == 31L)
  gb <- lapply(gap$structure$backbone, function(m) m[at, , drop = FALSE])
  phi0 <- pdc_constant("hydrogen_bond", "gap_phi")
  virtual <- pdc_virtual_previous_c(gb$N, gb$CA, gb$C, phi0)
  expect_equal(unname(pdc_pdb_dihedral(virtual, gb$N, gb$CA, gb$C)), phi0, tolerance = 1e-10)
  t <- matrix(pdc_constant("hydrogen_bond", "template_internal"), 4L, byrow = TRUE)
  expect_equal(sqrt(sum((virtual - gb$N)^2)), sqrt(sum((t[3L, ] - t[1L, ])^2)), tolerance = 1e-12)
  ha <- matrix(hg$xyz[match(at, hg$residue), ], 1L)
  expect_equal(sqrt(sum((ha - gb$N)^2)), sqrt(sum((t[4L, ] - t[1L, ])^2)), tolerance = 1e-12)
  expect_equal(unname(pdc_pdb_dihedral(ha, gb$N, gb$CA, gb$C) - phi0) %% 360, 180, tolerance = 1e-10)
  expect_equal(as.vector(ha), as.vector(pdc_fit_amide_template(gb$N, gb$CA, virtual, as.vector(t(t)))), tolerance = 1e-12)
  # A second chain starts with the template of a chain start, not a gap.
  chained <- lines
  b <- which(grepl("^ATOM", chained))
  b <- b[as.integer(substr(chained[b], 23, 26)) >= 31L]
  substr(chained[b], 22, 22) <- "B"
  hb <- pdc_amide_hydrogens(write_pdb(chained[!grepl("^ATOM.{18}  30 ", chained)]))
  start <- pdc_fit_amide_template(gb$N, gb$CA, gb$C, pdc_constant("hydrogen_bond", "template_chain_start"))
  expect_equal(hb$xyz[match(at, hb$residue), ], as.vector(start), tolerance = 1e-12)
  keep <- gap$structure$residue_number[hg$residue] %in% c(1:29, 32:76)
  expect_equal(hg$xyz[keep, ], h$xyz[match(gap$structure$residue_number[hg$residue[keep]], h$residue), ], tolerance = 1e-12)
  # A residue without CA gets no hydrogen; the others are unaffected.
  no_ca <- write_pdb(lines[!grepl("^ATOM.{8} CA  ... A  40 ", lines)])
  hc <- pdc_amide_hydrogens(no_ca)
  expect_false(40L %in% hc$residue)
  expect_equal(hc$xyz, h$xyz[h$residue != 40L, ], tolerance = 1e-12)
  # Collinear atoms define no plane: no hydrogen.
  line <- matrix(c(0, 0, 0, 1.46, 0, 0, 2.9, 0, 0), 3L, byrow = TRUE)
  expect_true(all(is.na(pdc_fit_amide_template(line[1, , drop = FALSE], line[2, , drop = FALSE], line[3, , drop = FALSE],
                                               pdc_constant("hydrogen_bond", "template_internal")))))
})
