# Contact indices of the R engine. Values marked JAR are the output of
# ProtDCal 4.0 for tests/testthat/fixtures/1UBQ.pdb.

contacts_ubq <- function(chain = "A") {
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

contact_jar <- list(
  "wNc(None)" = c(151, 20.174241, 4.5, 0), "wNc(HP)" = c(59.22, 94.493727, 35.53, -21.85),
  "wNc(Mw)" = c(2022482, 273724.09, 63063, 0), "wCO(None)" = c(0.013157895, 0.0017579506, 0.00039212269, 0),
  "wCO(Mw)" = c(176.2358, 23.851872, 5.4952074, 0), "wLCO(HP)" = c(0.37944909, 0.82044686, 0.22203947, -0.23092105),
  "wCTP(HP)" = c(1.9192646, 0.30781831, 0.087045356, 0), "wCLQ(None)" = c(16, 4, 1, 0),
  "wCLQ(HP)" = c(-33.447329, 77.363678, 30.75, -52), "wCLQ(Mw)" = c(190992.83, 48970.543, 17628, 0),
  "wFLC(None)" = c(0.49800797, 0.061977487, 0.011952191, 0.0019920319), "wFLC(HP)" = c(0.062350502, 0.75143983, 0.21922341, -0.21707064),
  "wNLC(None)" = c(125, 15.556349, 3, 0.5), "wNLC(Mw)" = c(1587256, 201574.48, 46400, 3220.5),
  "wR2(None)" = c(132.08663, 18.095854, 7.3014517, 0.29489674), "wR2(HP)" = c(190.68953, 158.48582, 45.120216, -41.165331),
  "wNc(TopDist)" = c(3757, 606.14437, 180, 0), "wNLC(TopDist)" = c(326, 42.790186, 9, 1))

contact_tags <- function(index) sprintf("%s_NO_PRT_%s", index, c("N1", "N2", "MX", "MN"))

test_that("contact indices reproduce ProtDCal 4.0 (1UBQ), except wCLQ (D050)", {
  same <- contact_jar[!startsWith(names(contact_jar), "wCLQ")]
  tags <- unlist(lapply(names(same), contact_tags))
  x <- unlist(pdc_calculate(contacts_ubq(), tags)[1, tags], use.names = FALSE)
  expect_equal(x, unlist(same, use.names = FALSE), tolerance = 1e-7)
})

test_that("corrections of the contact indices", {
  path <- contacts_ubq()
  # D050: the help's cliquishness divides by all pairs of contacts (JAR, which
  # divides by the linked pairs only: 16 4 1 0 for N1 N2 MX MN).
  clq <- pdc_calculate(path, contact_tags("wCLQ(None)"))
  ca <- pdc_read_pdb(path)[[1L]]$structure$backbone$CA
  d <- as.matrix(stats::dist(ca))
  contact <- abs(row(d) - col(d)) >= 4 & d <= 8
  expected <- vapply(seq_len(nrow(d)), function(i) {
    nb <- which(contact[i, ])
    if (length(nb) < 2L) return(0)
    mean(contact[nb, nb][upper.tri(diag(length(nb)))])
  }, numeric(1))
  expect_equal(clq[["wCLQ(None)_NO_PRT_N1"]], sum(expected), tolerance = 1e-12)
  expect_lt(clq[["wCLQ(None)_NO_PRT_N1"]], 16)
  expect_lte(clq[["wCLQ(None)_NO_PRT_MX"]], 1)
  # D052: no wRWCO in 4.0 (sums 0, other invariants -9999); the help's sum
  # over contacts divided by N.
  rwco <- pdc_calculate(path, "wRWCO(None)_NO_PRT_N1")[[2]]
  expect_equal(rwco, 2 * 151 / 76)
  # D036 (opt-in): wCO weighted by the sequence separation equals wCO(TopDist).
  co <- pdc_calculate(path, c("wCO(None)_NO_PRT_N1", "wCO(TopDist)_NO_PRT_N1"), engine = pdc_engine_r(c(D036 = TRUE)))
  expect_equal(co[[2]], co[[3]])
})

test_that("weights: TopDist only for residue pairs; properties, TAE and modifiers allowed", {
  expect_error(pdc_parse_descriptors("wR2(TopDist)_NO_PRT_N1"), class = "protdcal_descriptor_error")
  expect_error(pdc_parse_descriptors("wNc(NumAtoms)_NO_PRT_N1"), class = "protdcal_descriptor_error")
  x <- pdc_calculate(contacts_ubq(), c("wNc(EP1)_NO_PRT_N1", "wNc(None)_AC2_PRT_N1", "wNc(Z1)_NO_HEX_N1"))
  expect_true(all(is.finite(unlist(x[1, -1L]))))
  expect_true("TopDist" %in% pdc_catalog_r("weight")$id)
})

test_that("the chain identifier does not change contact indices (D032)", {
  # ProtDCal 4.0 doubles a chain not named A (JAR, 1UBQ as chain B: wNc(HP)
  # N1 236.88 instead of 59.22, wCO(HP) N1 0.00516 instead of 0.0103).
  tags <- unlist(lapply(c("wNc(HP)", "wCO(HP)", "wLCO(HP)", "wCTP(HP)", "wCLQ(HP)", "wFLC(HP)", "wNLC(HP)", "wR2(HP)"),
                        function(i) sprintf("%s_NO_PRT_%s", i, c("N1", "MX"))))
  expect_identical(pdc_calculate(contacts_ubq("B"), tags)[, tags], pdc_calculate(contacts_ubq(), tags)[, tags])
})
