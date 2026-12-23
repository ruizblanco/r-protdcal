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

test_that("isolated residues give the JAR's A, DA and DAnp exactly", {
  # JAR: A, DA, DAnp (DA = A - A(unfolded) in 4.0).
  jar <- list(GLY = c(561.842430168, 492.719101558, 213.225659794), ALA = c(698.690206158, 595.501268358, 315.778426265),
              SER = c(797.210551775, 684.636154575, 337.094040225), CYS = c(827.369841249, 698.378038749, 410.087383176),
              LYS = c(1229.996355733, 1020.086314333, 677.494943156))
  side <- list(GLY = character(), ALA = "CB", SER = c("CB", "OG"), CYS = c("CB", "SG"), LYS = c("CB", "CG", "CD", "CE", "NZ"))
  for (res in names(jar)) {
    path <- isolated_residue(res, c("N", "CA", "C", "O", side[[res]]))
    got <- unlist(pdc_calculate(path, c("A_NO_PRT_N1", "DA_NO_PRT_N1", "DAnp_NO_PRT_N1"))[1, -1L])
    expect_equal(unname(got), jar[[res]], tolerance = 1e-8, info = res)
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
  # wSp counts the residues above 5 % of their unfolded area; INT is the rest
  # (JAR: 15 internal residues, 61 for wSp). SUP holds the same residues as
  # wSp; in IDL runs of ProtDCal 4.0 it holds the internal ones (JAR: 15, D040).
  expect_identical(x$one_NO_INT5_N1, 15)
  expect_identical(x[["wSp(None)_NO_PRT_N1"]], 61)
  expect_identical(x$one_NO_SUP5_N1, 61)
  # The bound belongs to SUP (area >= p %, as in ProtDCal 4.0): at 0 % every
  # residue is superficial and INT0 is empty (undefined).
  zero <- pdc_calculate(path, c("one_NO_SUP0_N1", "one_NO_INT0_N1"), properties = one)
  expect_identical(zero$one_NO_SUP0_N1, 76)
  expect_true(is.na(zero$one_NO_INT0_N1))
  # Each INT/SUP tag has its own threshold, alone or with others (D041); INT
  # and SUP of one threshold are complementary (D040).
  tags <- paste0("one_NO_", c("INT5", "SUP5", "INT25", "SUP25", "INT95", "SUP95"), "_N1")
  together <- unlist(pdc_calculate(path, tags, properties = one)[1, tags])
  alone <- vapply(tags, function(t) pdc_calculate(path, t, properties = one)[[t]], numeric(1))
  expect_identical(together, alone)
  expect_identical(unname(together[c(TRUE, FALSE)] + together[c(FALSE, TRUE)]), c(76, 76, 76))
  # D039: DA changes sign when the opt-in correction is on.
  da <- function(...) pdc_calculate(path, "DA_NO_PRT_N1", ...)$DA_NO_PRT_N1
  expect_equal(da(engine = pdc_engine_r(c(D039 = TRUE))), -da())
  # The JAR gives 5224.16 for A (about 9 % more, D038).
  expect_equal(x$A_NO_PRT_N1, 5224.161, tolerance = 0.12)
})

test_that("water and interfacial indices of the folded state (1UBQ, JAR values)", {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  tags <- c("W(F)_NO_PRT_N1", "W(F)_NO_PRT_N2", "W(F)_NO_PRT_V", "Gw(F)_NO_PRT_N1", "Gw(F)_NO_PRT_MN",
            "DGw_NO_PRT_N1", "DGw_NO_PRT_MX", "Gs(F)_NO_PRT_N1", "DGs_NO_PRT_N1", "Gw(U)_NO_PRT_N1")
  x <- unlist(pdc_calculate(path, tags)[1, tags])
  # Exact: waters of surface residues whose C-alpha lies within dHSG, the
  # residue itself included, 0 for internal residues (D043); kw = 0.295857 (D042).
  expect_equal(unname(x[1:7]), c(1479, 201.561404637, 157.931754386, -1152.880832, -44.744997, -88.65619, 8.032601),
               tolerance = 1e-8)
  expect_equal(x[["DGw_NO_PRT_N1"]], 0.295857 * (x[["Gw(F)_NO_PRT_N1"]] - x[["Gw(U)_NO_PRT_N1"]]))
  # Gs(F) = HP * A inherits the area difference (D038): JAR -9565.70.
  expect_equal(x[["Gs(F)_NO_PRT_N1"]], -9565.696518, tolerance = 0.15)
  expect_equal(x[["DGs_NO_PRT_N1"]] - x[["Gs(F)_NO_PRT_N1"]], 7289.559334, tolerance = 1e-9)
  # The surface rule of the water indices is fixed at 5 % (D043): W(F) does
  # not follow percent_area (JAR: 1479 at 25 % and 75 %), whereas wSp does.
  at <- function(...) unlist(pdc_calculate(path, c("W(F)_NO_PRT_N1", "wSp(None)_NO_PRT_N1"), settings = list(...))[1, -1L])
  expect_identical(unname(at(percent_area = 25)[1]), 1479)
  expect_identical(unname(at(percent_area = 75)[1]), 1479)
  expect_lt(at(percent_area = 75)[[2]], at(percent_area = 25)[[2]])
  # dHSG is the distance (JAR: always 9.4 A, 1479 for any dHSG, D061).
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

test_that("DAnp of every isolated residue type equals ProtDCal 4.0", {
  # JAR: DAnp of each residue type with its atoms 50 A apart.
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
  got <- vapply(names(jar), function(res) {
    pdc_calculate(isolated_residue(res, c("N", "CA", "C", "O", side[[res]])), "DAnp_NO_PRT_N1")$DAnp_NO_PRT_N1
  }, numeric(1))
  expect_equal(got, jar, tolerance = 1e-8)
})
