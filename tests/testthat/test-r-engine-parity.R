# The R engine against ProtDCal 4.0 (sequences), for the descriptors no
# correction applies to: no S or K (D016, D017, D027) and none of IP, Pa, Pb,
# Z1-Z3, ECI (D018; ECI is compared below with the JAR's table). Undefined values (NA here, -9999 in 4.0, D026) agree.
# Agreement means a relative difference of at most 1e-9. Two known gaps are
# pinned so that any other difference fails:
#   * D029: IB next to zero index values (seen with Gw(U)),
#   * information content when a value lies exactly on a bin edge, where
#     the JAR's bin count depends on the last bits of repeated additions.

parity_sequences <- function(lengths, seed) {
  set.seed(seed)
  stats::setNames(vapply(lengths, function(n) paste(sample(pdc_aa1, n, TRUE), collapse = ""), ""), paste0("s", lengths))
}

parity_tags <- function(indices, modifiers, groups, invariants) {
  grid <- expand.grid(inv = invariants, grp = groups, mod = modifiers, idx = indices, stringsAsFactors = FALSE)
  residue <- grid$grp %in% pdc_aa3
  # D022: combinations the JAR leaves out of its output.
  restricted <- (residue & grid$mod == "NO" & grid$idx != "W(U)" & !grid$inv %in% c("N1", "N2", "N3")) |
    (grid$idx == "Gw(U)" & grid$grp %in% c("ALA", "UFR"))
  paste(grid$idx, grid$mod, grid$grp, grid$inv, sep = "_")[!restricted]
}

parity_compare <- function(sequences, tags, ...) {
  jar <- oracle_idl(list(a = tags), sequences = sequences, ...)$tables$a
  r <- pdc_calculate(sequences, tags, ...)
  expect_identical(colnames(jar), tags)
  parity_differences(r, jar)
}

parity_differences <- function(r, jar) {
  m <- as.matrix(r[, -1L])
  rownames(m) <- r$id
  m <- m[rownames(jar), colnames(jar), drop = FALSE]
  rel <- abs(m - jar) / pmax(1, abs(jar))
  rel[is.na(m) & jar == -9999] <- 0
  which(!(rel <= 1e-9), arr.ind = TRUE)
}

test_that("values equal ProtDCal 4.0 for sequence descriptors without corrections", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- parity_sequences(c(1, 4, 5, 7, 12, 30, 78, 150), seed = 1)
  invariants <- c("N1", "N2", "N3", "Ar", "P2", "P3", "M", "G", "V", "CV", "Q3", "RA", "MN", "Q1", "MX", "DE",
                  "Q2", "I50", "SI5", "MI7", "TI50")
  tags <- parity_tags(c("Mw", "HP", "ISA", "Pt", "Ap", "L1-9", "DHf", "Xi", "Gw(U)", "Gs(U)", "W(U)", "SIK", "EP3", "Energy"),
                      c("NO", "AC1", "AC3", "GR2", "KH3", "IB", "ES"),
                      c("PRT", "AHR", "NPR", "PCR", "NCR", "UFR", "PLR", "BSR", "ARM", "ALA", "LYS"), invariants)
  bad <- parity_compare(sequences, tags)
  # D007: the JAR gives 0 for KH<m> on proteins shorter than m; the R engine
  # uses the segments that exist.
  bad_tags <- tags[bad[, 2L]]
  bad_ids <- names(sequences)[match(rownames(bad), names(sequences))]
  kh_short <- grepl("_KH3_", bad_tags) & bad_ids == "s1"
  known <- (grepl("^Gw\\(U\\)_IB_", bad_tags)) | grepl("_(MI|SI|TI)[0-9]+$", bad_tags) | kh_short
  expect_identical(bad_tags[!known], character())
  expect_lt(sum(known), 0.01 * length(tags) * length(sequences))
})

test_that("ECI differs from ProtDCal 4.0 only by the exchanged GLN and GLU values (D018)", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- parity_sequences(c(5, 12, 30, 78), seed = 3)
  tags <- parity_tags("ECI", c("NO", "AC1", "GR2", "KH3", "ES"), c("PRT", "PCR", "NCR", "UFR", "GLU"),
                      c("N1", "Ar", "G", "V", "MX", "I50"))
  jar <- oracle_idl(list(a = tags), sequences = sequences)$tables$a
  # The R engine with the JAR's column as a custom property gives the JAR's values...
  jar_eci <- pdc_residue_properties$ECI[c(1:5, 7L, 6L, 8:20)]
  r <- pdc_calculate(sequences, sub("^ECI_", "ECIj_", tags), properties = list(ECIj = stats::setNames(jar_eci, pdc_aa1)))
  names(r)[-1L] <- tags
  expect_identical(nrow(parity_differences(r, jar)), 0L)
  # ...and its built-in column, with GLN and GLU in place, does not.
  expect_gt(nrow(parity_differences(pdc_calculate(sequences, tags), jar)), 0L)
})

test_that("custom properties, custom groups and settings equal ProtDCal 4.0", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- parity_sequences(c(9, 20, 41, 66), seed = 2)
  set.seed(4)
  properties <- list(sp = stats::setNames(round(stats::rnorm(20, sd = 3), 3), pdc_aa1))
  groups <- list(head = c(1, 5), mid = rbind(c(3, 4), c(8, 15)))
  tags <- c(parity_tags("sp", c("NO", "AC2", "GR1", "KH2", "ES"), c("PRT", "head", "mid", "PLR"),
                        c("N1", "N3", "G", "M", "V", "Q1", "I50", "MI5")),
            parity_tags(c("Mw", "HP"), c("NO", "AC1"), c("head", "mid"), c("N1", "G", "M", "MX")))
  for (means in list(c(0, 0), c(1, 2), c(2, 1))) {
    settings <- list(geometric_zero = means[1], harmonic_zero = means[2])
    jar <- oracle_idl(list(a = tags), sequences = sequences, properties = properties,
                      groups = lapply(groups, function(g) {
                        g <- matrix(g, ncol = 2L)
                        lapply(seq_len(nrow(g)), function(i) c(g[i, 1L], 0, g[i, 2L], 0))
                      }),
                      params = list(geometricMeanOption = means[1], armonicMeanOption = means[2]))$tables$a
    r <- pdc_calculate(sequences, tags, properties = properties, groups = groups, settings = settings)
    bad <- parity_differences(r, jar)
    expect_identical(tags[bad[, 2L]][!grepl("_MI[0-9]+$", tags[bad[, 2L]])], character(), info = paste(means, collapse = "/"))
  }
})

test_that("short proteins: the JAR drops them with IB, the R engine defines the values (D007)", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- c(s2 = "EA", s3 = "RLF", s4 = "RLFG")
  jar <- oracle_idl(list(a = c("Mw_IB_PRT_N1", "HP_IB_PRT_N1")), sequences = sequences)$tables$a
  expect_identical(rownames(jar), "s4")
  r <- pdc_calculate(sequences, c("Mw_IB_PRT_N1", "HP_IB_PRT_N1"))
  expect_equal(unlist(r[3, -1L]), jar["s4", ], tolerance = 1e-12, ignore_attr = TRUE)
  expect_true(all(is.finite(unlist(r[1:2, -1L]))))
})
