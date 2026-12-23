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
  "wCO(Mw)" = c(176.2358, 23.851872, 5.4952074, 0), "wCO(TopDist)" = c(0.32737888, 0.052818436, 0.015684908, 0), "wLCO(HP)" = c(0.37944909, 0.82044686, 0.22203947, -0.23092105),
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
})

test_that("wCO: the separation enters as the weight TopDist (D036 decided as ProtDCal)", {
  path <- contacts_ubq()
  tags <- c("wCO(None)_NO_PRT_N1", "wCO(Mw)_NO_PRT_N1", "wCO(TopDist)_NO_PRT_N1", "wNc(TopDist)_NO_PRT_N1")
  x <- unlist(pdc_calculate(path, tags)[1, tags])
  # wCO(TopDist) is Plaxco's contact order: the sum of d_ij over the 151
  # contacts / (76 * 151) (ProtDCal 4.5, IDL: 0.3273789); wCO(None) is 1/N.
  # ProtDCal gives no values in project runs; the R engine gives these.
  expect_equal(x[[3]], x[[4]] / (76 * 151), tolerance = 1e-12)
  expect_equal(x[[1]], 1 / 76, tolerance = 1e-12)
  ca <- pdc_read_pdb(path)[[1L]]$structure$backbone$CA
  d <- as.matrix(stats::dist(ca))
  sep <- abs(row(d) - col(d))
  contact <- upper.tri(d) & sep >= 4 & d <= 8
  residues <- pdc_read_pdb(path)[[1L]]$residues
  mw <- unname(pdc_property_table("Mw", pdc_context(NULL, list(), list(), list()))[residues])
  # A property weight is the product over the pair; TopDist is d_ij itself.
  expect_equal(x[[2]], sum(outer(mw, mw)[contact]) / (76 * 151), tolerance = 1e-12)
  expect_equal(x[[3]], sum(sep[contact]) / (76 * 151), tolerance = 1e-12)
  project <- pdc_project("wCO", weights = list(wCO = c("None", "TopDist")), groups = "PRT", invariants = "N1")
  expect_equal(unlist(pdc_calculate(path, project = project)[1, -1L], use.names = FALSE), x[c(1, 3)], ignore_attr = TRUE)
  # The residue values sum to the protein's value: each contact counts half
  # for each of its residues.
  per_residue <- pdc_calculate(path, "wCO(TopDist)_NO_PRT_MX")[[2]]
  expect_lt(per_residue, x[[3]])
})

test_that("topological distance: residue numbers within chains (D063), shorter chain order between chains (D062)", {
  path <- contacts_ubq()
  lines <- readLines(path)
  atom <- startsWith(lines, "ATOM  ")
  resno <- suppressWarnings(as.integer(substr(lines, 23, 26)))
  write_pdb <- function(x, name) {
    out <- file.path(tempfile(), name)
    dir.create(dirname(out))
    writeLines(x, out)
    out
  }
  # Residues 30-34 missing: the JAR counts them in the distance (wNc(TopDist)
  # N1 3677; positions in the file would give 3392).
  gap <- write_pdb(lines[!(atom & resno %in% 30:34)], "1UBQ_gap.pdb")
  expect_identical(pdc_calculate(gap, "wNc(TopDist)_NO_PRT_N1")[[2]], 3677)
  # Residues 39-76 as chain B, renumbered 1-38. Between the chains, d is the
  # shorter of A then B (d = j - i in the original numbering) and B then A
  # (76 - j + i). ProtDCal 4.5 has no contacts between chains.
  split <- lines
  b <- atom & resno >= 39L
  substr(split[b], 22, 22) <- "B"
  substr(split[b], 23, 26) <- sprintf("%4d", resno[b] - 38L)
  split <- write_pdb(split, "1UBQ_AB.pdb")
  q <- pdc_read_pdb(split)[[1L]]
  q$cache <- new.env()
  sep <- pdc_topological_distances(q)
  i <- rep(1:38, times = 38)
  j <- rep(39:76, each = 38)
  expect_identical(sep[cbind(i, j)], pmin(j - i, 76 - j + i))
  expect_equal(sep[1:38, 1:38], abs(outer(1:38, 1:38, "-")))
  expect_equal(sep[39:76, 39:76], abs(outer(1:38, 1:38, "-")))
  # Contacts between the chains count: the same contacts as the single chain
  # wherever the shorter order is A then B.
  whole <- pdc_calculate(path, "wNc(None)_NO_PRT_N1")[[2]]
  expect_identical(pdc_calculate(split, "wNc(None)_NO_PRT_N1")[[2]], whole)
  expect_lt(pdc_calculate(split, "wNc(TopDist)_NO_PRT_N1")[[2]], 3757)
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
  # N1 236.88 instead of 59.22; wCO(HP) N1 0.00516 as for chain A, since the
  # doubling cancels in its ratio).
  tags <- unlist(lapply(c("wNc(HP)", "wCO(HP)", "wLCO(HP)", "wCTP(HP)", "wCLQ(HP)", "wFLC(HP)", "wNLC(HP)", "wR2(HP)"),
                        function(i) sprintf("%s_NO_PRT_%s", i, c("N1", "MX"))))
  expect_identical(pdc_calculate(contacts_ubq("B"), tags)[, tags], pdc_calculate(contacts_ubq(), tags)[, tags])
})
