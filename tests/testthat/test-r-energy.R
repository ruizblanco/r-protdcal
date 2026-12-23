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
# ProtDCal's fitted factors (WF5, WF4, WF6): the R engine uses 1 (D067), so
# its DGel, DGLJ and DGtor are the JAR's divided by them.
energy_legacy_factor <- ifelse(startsWith(energy_tags, "DGel"), 7.607573,
                        ifelse(startsWith(energy_tags, "DGLJ"), 63.9809,
                        ifelse(startsWith(energy_tags, "DGtor"), 1.219202, 1)))

# DGel of each residue with charge index q (D045 rules).
energy_dgel <- function(p, q, kel = pdc_constant("electrostatics", "kel")) {
  ca <- p$structure$backbone$CA
  d <- as.matrix(stats::dist(ca))
  q <- q[match(p$residues, pdc_aa1)]
  r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
  -kel / (2 * mean(r^2)) * rowSums(ifelse(d >= 4, outer(q * r, q * r) / d, 0))
}
energy_dgel_tags <- c("DGel_NO_PRT_N1", "DGel_NO_PRT_MN")

test_that("HBd, DGel, DGLJ, DGtor and lnFD reproduce ProtDCal 4.0 (1UBQ) up to its fitted factors (D067), DGel with ECI corrected (D018)", {
  expect_identical(c(pdc_constant("electrostatics", "kel"), pdc_constant("lennard_jones", "klj"), pdc_constant("torsion", "ktor")), c(1, 1, 1))
  x <- unlist(pdc_calculate(energy_ubq(), energy_tags)[1, energy_tags], use.names = FALSE)
  el <- energy_tags %in% energy_dgel_tags
  expect_equal(x[!el] * energy_legacy_factor[!el], energy_jar[!el], tolerance = 1e-12)
  # The JAR's ECI has GLN and GLU exchanged; with its column the same rules give its DGel.
  p <- pdc_read_pdb(energy_ubq())[[1]]
  jar <- energy_dgel(p, pdc_residue_properties$ECI[c(1:5, 7L, 6L, 8:20)], kel = 7.607573)
  expect_equal(c(sum(jar), min(jar)), energy_jar[el], tolerance = 1e-12)
  fixed <- energy_dgel(p, pdc_residue_properties$ECI)
  expect_equal(x[el], c(sum(fixed), min(fixed)), tolerance = 1e-12)
  expect_gt(abs(x[el][1] * 7.607573 - energy_jar[el][1]), 0.1)  # -522.59 against -522.98 with kel = 7.607573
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
  # lnFD: N - 1 - x, the number of residues in the sum (D047, decided; SI Table SM-3).
  x <- ifelse(seq_len(n) %in% c(1, n), 1, 2)
  fd <- rowSums(ifelse(sep > 1, sep / d^3, 0))
  expect_equal(-sum(fd / (n - 1 - x)), energy_jar[11], tolerance = 1e-12)
  expect_equal(n - 1 - x, rowSums(sep > 1))
  expect_error(pdc_engine_r(c(D047 = TRUE)), "decided by the author", class = "protdcal_invalid_argument")
})

test_that("the chain identifier does not change the values (D032)", {
  # ProtDCal 4.0 doubles every residue of a chain not named A (2CI2, chain I):
  # HBd, DGel and DGLJ would be 4 times larger and W(F) too (chain A: 1479).
  b <- energy_ubq("B")
  x <- unlist(pdc_calculate(b, energy_tags)[1, energy_tags], use.names = FALSE)
  expect_equal(x, unlist(pdc_calculate(energy_ubq(), energy_tags)[1, energy_tags], use.names = FALSE), tolerance = 1e-12)
  el <- energy_tags %in% energy_dgel_tags
  expect_equal(x[!el] * energy_legacy_factor[!el], energy_jar[!el], tolerance = 1e-12)
  expect_identical(pdc_calculate(b, "W(F)_NO_PRT_N1")$`W(F)_NO_PRT_N1`, 1479)
})

test_that("Gc(F) follows the help (D044: absent from ProtDCal 4.0) and so does wDHBd", {
  path <- energy_ubq()
  p <- pdc_read_pdb(path)[[1]]
  ca <- p$structure$backbone$CA
  n <- nrow(ca)
  k <- seq_len(n) - 1
  r2 <- colSums((t(ca) - ca[1, ])^2)
  pk <- (3 / (2 * pi * k * 3.8^2))^1.5 * exp(-3 * r2 / (2 * k * 3.8^2))
  g <- c(0, (pdc_constant("thermodynamics", "RT") * (n - 1) * pk * log(pk))[-1])
  expect_equal(pdc_calculate(path, "Gc(F)_NO_PRT_N1")$`Gc(F)_NO_PRT_N1`, sum(g), tolerance = 1e-12)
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
  expect_identical(c(sum(n_free), sum(o_free)), c(15L, 2L))
  fn <- pdc_calculate(path, project = pdc_project("Mw", functions = "DGHBd", input = "pdb"))
  expect_equal(fn$DGHBd, 2.929 * 15 + 11.715 * 2)
  w <- pdc_calculate(path, "wDHBd(None)_NO_PRT_N1")
  expect_equal(w[["wDHBd(None)_NO_PRT_N1"]], 0.5 * (15 + 2))
})

test_that("project functions: DGconf exact, DGpack the full packing term (D049), fitted weights 1 and 0 (D067)", {
  path <- energy_ubq()
  project <- pdc_project(c("DGLJ", "DGel", "DGtor", "DGw", "DAnp"), functions = pdc_project_functions, input = "pdb")
  corrected <- pdc_calculate(path, project = project)
  # Columns: descriptors, then functions in project order (as in 4.0).
  expect_identical(names(corrected), c("id", pdc_project_descriptors(project)))
  expect_equal(corrected$DGconf, 356.0314555, tolerance = 1e-9)
  # DGwat = knp sum over non-polar and aromatic residues of DAnp + sum DGw,
  # knp = 1 (JAR: 0.078953 and its own unfolded areas, D066, and surface, D038).
  p <- pdc_read_pdb(path)[[1L]]
  np <- p$residues %in% c("G", "A", "C", "V", "L", "I", "M", "P", "F", "Y", "W", "H")
  danp <- pdc_residue_areas(p)$nonpolar - pdc_residue_unfolded(p, part = "nonpolar")
  expect_equal(corrected$DGwat, sum(danp[np]) + corrected$DGw_NO_PRT_N1, tolerance = 1e-12)
  # DGpack is the full packing term, as in ProtDCal: contacts, torsions and
  # unpaired hydrogen bonds; DGscr and DGfold contain it (D049). The fitted
  # weights are 1 and the constant term 0 (D067; ProtDCal: DGpack scaled by
  # 0.010238, DGfold = 0.010238 DGpack - 0.080165 (DGconf + DGwat); help:
  # 0.089938, 0.283830 and 10.21).
  expect_equal(corrected$DGpack, corrected$DGLJ_NO_PRT_N1 + corrected$DGel_NO_PRT_N1 + corrected$DGtor_NO_PRT_N1 +
                 corrected$DGHBd)
  expect_equal(corrected$DGscr, corrected$DGwat + corrected$DGpack)
  expect_equal(corrected$DGfold, corrected$DGpack + corrected$DGconf + corrected$DGwat)
  # ln(kf) = ln(DGconf + DGcp + sum DGtor) + ln N + ln sum FD (help: 6.76,
  # -13.31, -416.92 and 29.67).
  kf <- pdc_calculate(path, project = pdc_project(c("lnFD", "DGLJ", "DGel", "DGtor"), functions = "ln(kf)", input = "pdb"))
  energy <- corrected$DGconf + corrected$DGLJ_NO_PRT_N1 + corrected$DGel_NO_PRT_N1 + corrected$DGtor_NO_PRT_N1
  fd <- sum(exp(pdc_structure_index(p, "lnFD", NA_character_, list())))
  expect_equal(kf[["ln(kf)"]], log(energy) + log(length(p$residues)) + log(fd), tolerance = 1e-12)
  # Sequences have no structure: functions are undefined.
  seq <- pdc_calculate(c(s1 = "ACDEFGHIK"), project = pdc_project("Mw", functions = "DGconf"))
  expect_true(is.na(seq$DGconf))
})
