# Energy and hydrogen-bond indices of the R engine. Values marked JAR are the
# output of ProtDCal 4.0 for tests/testthat/fixtures/1UBQ.pdb.

energy_ubq <- function(chain = "A") {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  if (chain == "A") return(path)
  lines <- readLines(path)
  atom <- startsWith(lines, "ATOM  ")
  substr(lines[atom], 22, 22) <- chain
  out <- file.path(tempfile(), "1UBQ.pdb")
  dir.create(dirname(out))
  writeLines(lines, out)
  out
}

energy_tags <- c("HBd_NO_PRT_N1", "HBd_NO_PRT_N2", "HBd_NO_PRT_MX", "HBd_NO_PRT_V", "DGel_NO_PRT_N1", "DGel_NO_PRT_MN",
                 "DGLJ_NO_PRT_N1", "DGLJ_NO_PRT_MN", "DGtor_NO_PRT_N1", "DGtor_NO_PRT_MN", "lnFD_NO_PRT_N1", "lnFD_NO_PRT_V")
energy_jar <- c(44, 6.164414002968976, 1.5, 0.16701754385964915, -522.9790260470983, -24.0483473164433,
                -1478.3639700327271, -41.143117647967856, -57.564124528181715, -1.5160630659677714,
                -1.2136620257944324, 8.663836373894218e-05)
# ProtDCal's fitted factors (WF5, WF4, WF6) and the R engine's (refitted,
# D068-D076): the R engine's DGLJ, DGtor and DGel (ECI aside) are the JAR's
# times the ratio of the two.
energy_factor <- function(kel, klj, ktor) {
  ifelse(startsWith(energy_tags, "DGel"), kel, ifelse(startsWith(energy_tags, "DGLJ"), klj,
         ifelse(startsWith(energy_tags, "DGtor"), ktor, 1)))
}
energy_legacy_factor <- energy_factor(7.607573, 63.9809, 1.219202)
energy_r_factor <- function() {
  energy_factor(pdc_constant("electrostatics", "kel"), pdc_constant("lennard_jones", "klj"), pdc_constant("torsion", "ktor"))
}

# DGel of each residue with charge index q (D045 rules: normalized by the
# mean of r_i^2).
energy_dgel <- function(p, q, kel = pdc_constant("electrostatics", "kel")) {
  ca <- p$structure$backbone$CA
  d <- as.matrix(stats::dist(ca))
  q <- q[match(p$residues, pdc_aa1)]
  r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
  -kel / (2 * mean(r^2)) * rowSums(ifelse(d >= 4, outer(q * r, q * r) / d, 0))
}
energy_dgel_tags <- c("DGel_NO_PRT_N1", "DGel_NO_PRT_MN")

test_that("HBd, DGel, DGLJ, DGtor and lnFD reproduce ProtDCal 4.0 (1UBQ) up to the fitted factors (D068-D076), DGel with ECI corrected (D018)", {
  x <- unlist(pdc_calculate(energy_ubq(), energy_tags)[1, energy_tags], use.names = FALSE)
  el <- energy_tags %in% energy_dgel_tags
  expect_equal(x[!el] / energy_r_factor()[!el] * energy_legacy_factor[!el], energy_jar[!el], tolerance = 1e-12)
  # The JAR's ECI has GLN and GLU exchanged; with its column the same rules
  # give its DGel.
  p <- pdc_read_pdb(energy_ubq())[[1]]
  jar <- energy_dgel(p, pdc_residue_properties$ECI[c(1:5, 7L, 6L, 8:20)], kel = 7.607573)
  expect_equal(c(sum(jar), min(jar)), energy_jar[el], tolerance = 1e-12)
  fixed <- energy_dgel(p, pdc_residue_properties$ECI)
  expect_equal(x[el], c(sum(fixed), min(fixed)), tolerance = 1e-12)
  # The corrected ECI alone moves the JAR's -522.98 to -522.59.
  corrected_eci <- energy_dgel(p, pdc_residue_properties$ECI, kel = 7.607573)
  expect_gt(abs(sum(corrected_eci) - energy_jar[el][1]), 0.1)
})

test_that("formulas: help constants versus ProtDCal 4.0 constants", {
  p <- pdc_read_pdb(energy_ubq())[[1]]
  ca <- p$structure$backbone$CA
  d <- as.matrix(stats::dist(ca))
  n <- nrow(ca)
  sep <- abs(outer(seq_len(n), seq_len(n), "-"))
  # DGLJ: the help's sum with kLJ = 63.9809 instead of 23.043617 (D046).
  lj <- ifelse(sep > 1 & d <= 10, (3.965 / d)^12 - (3.965 / d)^6, 0)
  expect_equal(63.9809 / 2 * sum(lj), energy_jar[7], tolerance = 1e-12)
  # DGel: kel = 7.607573 and the radius of gyration of the C-alpha atoms (D045),
  # with the JAR's ECI column (GLN and GLU exchanged, D018).
  q <- pdc_residue_properties$ECI[c(1:5, 7L, 6L, 8:20)][match(p$residues, pdc_aa1)]
  r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
  el <- ifelse(d >= 4, outer(q * r, q * r) / d, 0)
  expect_equal(-7.607573 / (2 * mean(r^2)) * sum(el), energy_jar[5], tolerance = 1e-12)
  # lnFD: N - 1 - x, the number of residues in the sum (D047; SI Table SM-3).
  x <- ifelse(seq_len(n) %in% c(1, n), 1, 2)
  fd <- rowSums(ifelse(sep > 1, sep / d^3, 0))
  expect_equal(-sum(fd / (n - 1 - x)), energy_jar[11], tolerance = 1e-12)
  expect_equal(n - 1 - x, rowSums(sep > 1))
})

test_that("the chain identifier does not change the values (D032)", {
  # ProtDCal 4.0 doubles every residue of a chain not named A (2CI2, chain I):
  # HBd, DGel and DGLJ would be 4 times larger and W(F) too (chain A: 1479).
  b <- energy_ubq("B")
  x <- unlist(pdc_calculate(b, energy_tags)[1, energy_tags], use.names = FALSE)
  expect_equal(x, unlist(pdc_calculate(energy_ubq(), energy_tags)[1, energy_tags], use.names = FALSE), tolerance = 1e-12)
  el <- energy_tags %in% energy_dgel_tags
  expect_equal(x[!el] / energy_r_factor()[!el] * energy_legacy_factor[!el], energy_jar[!el], tolerance = 1e-12)
  expect_identical(pdc_calculate(b, "W(F)_NO_PRT_N1")$`W(F)_NO_PRT_N1`, 1479)
})

test_that("DGc(F) is the residue share of DGconf (D044), Gc(F) is not offered, and wDHBd follows the help", {
  path <- energy_ubq()
  x <- pdc_calculate(path, project = pdc_project("DGc(F)", invariants = c("N1", "MX"), functions = "DGconf", input = "pdb"))
  expect_equal(x[["DGc(F)_NO_PRT_N1"]], x[["DGconf"]], tolerance = 1e-12)
  expect_equal(x[["DGconf"]], 356.0314555, tolerance = 1e-9)
  expect_gt(x[["DGc(F)_NO_PRT_MX"]], 0)
  expect_error(pdc_calculate(path, "Gc(F)_NO_PRT_N1"), class = "protdcal_descriptor_error")
  # wDHBd: 0.5 per buried backbone N-H or O without a hydrogen bond, times the
  # weight; it follows the areas of the R engine (JAR: 19.5, D048).
  dh <- pdc_calculate(path, c("wDHBd(None)_NO_PRT_N1", "wDHBd(None)_NO_PRT_MX", "wDHBd(Mw)_NO_PRT_MX"))
  expect_identical(dh[["wDHBd(None)_NO_PRT_MX"]], 1)
  expect_true(dh[["wDHBd(None)_NO_PRT_N1"]] %% 0.5 == 0)
  expect_gt(dh[["wDHBd(Mw)_NO_PRT_MX"]], 100)
})

test_that("DGHBd: 2.929 and 11.715 kJ/mol per unpaired buried N-H and O, proline N excluded (D064, D065)", {
  path <- energy_ubq()
  p <- pdc_read_pdb(path)[[1]]
  n <- nrow(p$structure$backbone$CA)
  aa <- p$residues[seq_len(n)]
  bond <- pdc_hbonds(p)
  atoms <- p$structure$atoms
  area <- pdc_residue_areas(p)$atoms
  buried <- function(name) {
    k <- which(atoms$name == name)
    out <- rep(FALSE, n)
    out[atoms$residue[k]] <- area[k] < 0.01  # D048: as ProtDCal
    out
  }
  # Every bond of the residue is searched (D048 corrected).
  n_free <- buried("N") & rowSums(bond) == 0
  o_free <- buried("O") & colSums(bond) == 0
  # Three prolines of 1UBQ have a buried N, which can never be bonded; they
  # have no N-H and are not counted (ProtDCal skips them too).
  expect_identical(sum(n_free & aa == "P"), 3L)
  n_free <- n_free & aa != "P"
  expect_identical(c(sum(n_free), sum(o_free)), c(14L, 2L))
  fn <- pdc_calculate(path, project = pdc_project("Mw", functions = "DGHBd", input = "pdb"))
  expect_equal(fn$DGHBd, 2.929 * 14 + 11.715 * 2)
  w <- pdc_calculate(path, "wDHBd(None)_NO_PRT_N1")
  expect_equal(w[["wDHBd(None)_NO_PRT_N1"]], 0.5 * (14 + 2))
})

test_that("project functions: DGconf exact, DGpack the full packing term (D049), the fitted weights of the constants file (D068-D076)", {
  path <- energy_ubq()
  project <- pdc_project(c("DGLJ", "DGel", "DGtor", "DGw", "DAnp"), functions = pdc_project_functions, input = "pdb")
  corrected <- pdc_calculate(path, project = project)
  # Columns: descriptors, then functions in project order (as in 4.0).
  expect_identical(names(corrected), c("id", pdc_project_descriptors(project)))
  expect_equal(corrected$DGconf, 356.0314555, tolerance = 1e-9)
  # DGwat = knp sum over every residue of DAnp + sum DGw (D074; JAR: 0.078953
  # over the non-polar and aromatic residues only, with its own unfolded
  # areas, D066, and surface, D038).
  f <- function(name) pdc_constant("functions", name)
  p <- pdc_read_pdb(path)[[1L]]
  danp <- pdc_residue_areas(p)$nonpolar - pdc_residue_unfolded(p, part = "nonpolar")
  expect_equal(corrected$DGwat, f("knp") * sum(danp) + corrected$DGw_NO_PRT_N1, tolerance = 1e-12)
  expect_equal(corrected$DGwat, f("knp") * corrected$DAnp_NO_PRT_N1 + corrected$DGw_NO_PRT_N1, tolerance = 1e-12)
  # DGpack is the full packing term, as in ProtDCal: contacts, torsions and
  # unpaired hydrogen bonds; DGscr and DGfold contain it (D049), with the
  # weights of the constants file (refitted, D068-D076; ProtDCal: DGpack scaled by
  # 0.010238, DGfold = 0.010238 DGpack - 0.080165 (DGconf + DGwat); help:
  # 0.089938, 0.283830 and 10.21).
  expect_equal(corrected$DGpack, corrected$DGLJ_NO_PRT_N1 + corrected$DGel_NO_PRT_N1 + corrected$DGtor_NO_PRT_N1 +
                 corrected$DGHBd)
  expect_equal(corrected$DGscr, corrected$DGwat + f("dgscr_pack") * corrected$DGpack)
  expect_equal(corrected$DGfold, f("dgfold_w1") * corrected$DGpack + f("dgfold_w2") * (corrected$DGconf + corrected$DGwat) +
                 f("dgfold_w3"))
  # ln(kf) = a1 ln(DGconf + w1 DGpack) + a2 ln N + a3 ln sum FD + a4 (the
  # help's model with the packing term scaled as in DGfold, D075), NA when
  # the energy term is not positive.
  kf <- pdc_calculate(path, project = pdc_project(c("lnFD", "DGLJ", "DGel", "DGtor"), functions = "ln(kf)", input = "pdb"))
  energy <- corrected$DGconf + f("dgfold_w1") * corrected$DGpack
  fd <- sum(exp(pdc_structure_index(p, "lnFD", NA_character_, list())))
  a <- f("lnkf")
  expected <- if (energy > 0) a[1] * log(energy) + a[2] * log(length(p$residues)) + a[3] * log(fd) + a[4] else NA_real_
  expect_equal(kf[["ln(kf)"]], expected, tolerance = 1e-12)
  expect_true(is.finite(kf[["ln(kf)"]]))
  # A residue without a C-alpha makes the distance terms undefined: ln(kf)
  # is NA, not an error.
  lines <- readLines(path)
  no_ca <- startsWith(lines, "ATOM  ") & substr(lines, 13L, 16L) == " CA " & trimws(substr(lines, 23L, 26L)) == "30"
  gap <- tempfile(fileext = ".pdb")
  writeLines(lines[!no_ca], gap)
  undefined <- pdc_calculate(gap, project = pdc_project("DGLJ", functions = c("DGpack", "ln(kf)"), input = "pdb"))
  expect_true(is.na(undefined$DGpack) && is.na(undefined[["ln(kf)"]]))
  # Sequences have no structure: functions are undefined.
  seq <- pdc_calculate(c(s1 = "ACDEFGHIK"), project = pdc_project("Mw", functions = "DGconf"))
  expect_true(is.na(seq$DGconf))
})
