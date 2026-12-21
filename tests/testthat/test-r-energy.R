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

test_that("HBd, DGel, DGLJ, DGtor and lnFD reproduce ProtDCal 4.0 (1UBQ)", {
  x <- unlist(pdc_calculate(energy_ubq(), energy_tags, mode = "legacy")[1, energy_tags], use.names = FALSE)
  expect_equal(x, energy_jar, tolerance = 1e-12)
  # Corrected mode changes none of these by default.
  y <- unlist(pdc_calculate(energy_ubq(), energy_tags)[1, energy_tags], use.names = FALSE)
  expect_equal(y, energy_jar, tolerance = 1e-12)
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
  # DGel: kel = 7.607573 and the radius of gyration of the C-alpha atoms (D045).
  q <- pdc_legacy_properties$ECI[match(p$residues, pdc_aa1)]
  r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
  el <- ifelse(d >= 4, outer(q * r, q * r) / d, 0)
  expect_equal(-7.607573 / (2 * mean(r^2)) * sum(el), energy_jar[5], tolerance = 1e-12)
  # lnFD: N - 1 - x (D047); the opt-in correction gives the help's N - x.
  x <- ifelse(seq_len(n) %in% c(1, n), 1, 2)
  fd <- rowSums(ifelse(sep > 1, sep / d^3, 0))
  expect_equal(-sum(fd / (n - 1 - x)), energy_jar[11], tolerance = 1e-12)
  help <- pdc_calculate(energy_ubq(), "lnFD_NO_PRT_N1", corrections = c(D047 = TRUE))$lnFD_NO_PRT_N1
  expect_equal(help, -sum(fd / (n - x)), tolerance = 1e-12)
})

test_that("doubled chains (D032) count each partner twice in pairwise sums", {
  b <- energy_ubq("B")
  x <- unlist(pdc_calculate(b, energy_tags, mode = "legacy")[1, energy_tags], use.names = FALSE)
  # Rows are doubled; HBd, DGel and DGLJ values per residue are doubled too
  # (2CI2, chain I, in ProtDCal 4.0); DGtor and lnFD are not.
  expect_equal(x[c(1, 5, 7, 9, 11)], c(4, 4, 4, 2, 2) * energy_jar[c(1, 5, 7, 9, 11)], tolerance = 1e-12)
  expect_equal(x[3], 2 * energy_jar[3])
  w <- pdc_calculate(b, "W(F)_NO_PRT_N1", mode = "legacy")$`W(F)_NO_PRT_N1`
  expect_identical(w, 4 * 1479)
})

test_that("Gc(F) exists only in corrected mode (D044) and wDHBd follows the help", {
  path <- energy_ubq()
  legacy <- pdc_calculate(path, c("Gc(F)_NO_PRT_N1", "Gc(F)_NO_PRT_MN"), mode = "legacy")
  expect_identical(unlist(legacy[1, -1L], use.names = FALSE), c(0, 0))
  p <- pdc_read_pdb(path)[[1]]
  ca <- p$structure$backbone$CA
  n <- nrow(ca)
  k <- seq_len(n) - 1
  r2 <- colSums((t(ca) - ca[1, ])^2)
  pk <- (3 / (2 * pi * k * 3.8^2))^1.5 * exp(-3 * r2 / (2 * k * 3.8^2))
  g <- c(0, (pdc_rt * (n - 1) * pk * log(pk))[-1])
  expect_equal(pdc_calculate(path, "Gc(F)_NO_PRT_N1")$`Gc(F)_NO_PRT_N1`, sum(g), tolerance = 1e-12)
  # wDHBd: 0.5 per buried backbone N or O without a hydrogen bond, times the
  # weight; it follows the areas of the R engine (JAR: 19.5, D048).
  dh <- pdc_calculate(path, c("wDHBd(None)_NO_PRT_N1", "wDHBd(None)_NO_PRT_MX", "wDHBd(Mw)_NO_PRT_MX"))
  expect_identical(dh[["wDHBd(None)_NO_PRT_MX"]], 1)
  expect_true(dh[["wDHBd(None)_NO_PRT_N1"]] %% 0.5 == 0)
  expect_gt(dh[["wDHBd(Mw)_NO_PRT_MX"]], 100)
})

test_that("project functions: DGconf exact, DGwat by the 4.0 constants, the rest per D049", {
  path <- energy_ubq()
  project <- pdc_project(c("DGLJ", "DGel", "DGtor", "DGw", "DAnp"), functions = pdc_project_functions, input = "pdb")
  expect_warning(legacy <- pdc_calculate(path, project = project, mode = "legacy"), class = "protdcal_function_unavailable")
  # Columns: descriptors, then functions in project order (as in 4.0).
  expect_identical(names(legacy), c("id", pdc_project_descriptors(project)))
  expect_equal(legacy$DGconf, 356.0314555, tolerance = 1e-9)
  expect_identical(unlist(legacy[1, c("DGfold", "DGpack", "ln(kf)", "DGscr")], use.names = FALSE), rep(-9999, 4))
  # DGwat = 0.078953 sum over non-polar and aromatic residues of DAnp + sum DGw
  # (JAR: -353.82; the areas differ, D038).
  expect_equal(legacy$DGwat, -353.8236179, tolerance = 0.06)
  corrected <- pdc_calculate(path, project = project)
  expect_equal(corrected$DGpack, corrected$DGLJ_NO_PRT_N1 + corrected$DGel_NO_PRT_N1)
  expect_equal(corrected$DGscr, corrected$DGwat + corrected$DGpack + corrected$DGtor_NO_PRT_N1 + corrected$DGHBd)
  expect_equal(corrected$DGfold, 0.089938 * (corrected$DGpack + corrected$DGtor_NO_PRT_N1 + corrected$DGHBd) +
                 0.283830 * (corrected$DGconf + corrected$DGwat) + 10.21)
  # Sequences have no structure: functions are undefined.
  seq <- pdc_calculate(c(s1 = "ACDEFGHIK"), project = pdc_project("Mw", functions = "DGconf"))
  expect_true(is.na(seq$DGconf))
})
