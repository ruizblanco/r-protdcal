# The R engine without Java: grammar, formulas, modes and validation.
# Numbers marked "JAR" were read from ProtDCal 4.0 at raw precision in the R
# engine probes (R_ENGINE_PLAN.md, findings log); they pin legacy behavior
# where no engine is available.

engine_ctx <- function(mode = "legacy", corrections = NULL, properties = list(), groups = list(), settings = list()) {
  pdc_context(mode, corrections, properties, groups, settings)
}
one_protein <- function(sequence) pdc_as_proteins(c(p = sequence))[[1L]]
custom_values <- function(values, letters) {
  all <- stats::setNames(rep(1, 20), pdc_aa1)
  all[letters] <- values
  all
}

test_that("descriptor tags are parsed into their parts", {
  parsed <- pdc_parse_descriptors(c("Mw_NO_PRT_N1", "Gw(U)_AC12_NPR_MI50", "SIDel(K)N_KH3_ALA_TI7", "wNc(HP)_NO_INT5_Ar",
                                    "HP_IB_SUP12.5_K", "s_ES_g1_V"), properties = "s", groups = "g1")
  expect_identical(parsed$index, c("Mw", "Gw(U)", "SIDel(K)N", "wNc", "HP", "s"))
  expect_identical(parsed$weight, c(NA, NA, NA, "HP", NA, NA))
  expect_identical(parsed$modifier, c("NO", "AC", "KH", "NO", "IB", "ES"))
  expect_identical(parsed$modifier_parameter, c(NA, 12L, 3L, NA, NA, NA))
  expect_identical(parsed$group, c("PRT", "NPR", "ALA", "INT", "SUP", "g1"))
  expect_identical(parsed$group_parameter, c(NA, NA, NA, 5, 12.5, NA))
  expect_identical(parsed$invariant, c("N1", "MI", "TI", "Ar", "K", "V"))
  expect_identical(parsed$bins, c(NA, 50L, 7L, NA, NA, NA))
  expect_identical(parsed$family, c("property", "sequence_thermo", "tae", "contact", "property", "custom"))
  expect_identical(parsed$structure, c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE))
})

test_that("malformed or unknown tags are refused with the reason", {
  bad <- c("Mw_NO_PRT" = "INDEX_MODIFIER_GROUP_INVARIANT", "Mw_NO_PRT_N1_" = "INDEX_MODIFIER", "Mw__PRT_N1" = "INDEX_MODIFIER",
           "Mw_NO_PRT_N1 " = "spaces", "Vm_NO_PRT_N1" = "unknown index", "wNc_NO_PRT_N1" = "needs a weight",
           "wNc(Foo)_NO_PRT_N1" = "unknown weight", "Mw_AC_PRT_N1" = "needs a positive parameter",
           "Mw_AC0_PRT_N1" = "unknown modifier", "Mw_ES2_PRT_N1" = "takes no parameter", "Mw_XX_PRT_N1" = "unknown modifier",
           "Mw_NO_INT_N1" = "needs a surface percentage", "Mw_NO_SUP101_N1" = "0 to 100", "Mw_NO_FOO_N1" = "unknown group",
           "Mw_NO_PRT_MI" = "needs a number of bins", "Mw_NO_PRT_MI0" = "unknown invariant", "Mw_NO_PRT_X1" = "unknown invariant",
           "PRT_Mw_NO_N1" = "unknown index")
  for (tag in names(bad)) {
    expect_error(pdc_parse_descriptors(tag), bad[[tag]], fixed = TRUE, class = "protdcal_descriptor_error", info = tag)
  }
  expect_error(pdc_calculate(c(a = "AC"), c("Mw_NO_PRT_N1", "Mw_NO_PRT_N1")), class = "protdcal_duplicate_descriptor")
  expect_identical(pdc_parse_descriptors(c("A_ES_PRT_N1", "wNc(HP)_AC2_HEX_K"))$modifier, c("ES", "AC"))
})

test_that("the catalog lists every family and the residue tables are complete", {
  index <- pdc_catalog_r("index")
  expect_identical(as.vector(table(index$family)[c("property", "tae", "sequence_thermo", "structure_thermo", "topographic", "contact")]),
                   c(15L, 146L, 3L, 10L, 6L, 17L))
  expect_false(anyDuplicated(index$id) > 0)
  expect_true(all(lengths(pdc_legacy_properties) == 20L) && all(lengths(pdc_tae_properties) == 20L))
  expect_identical(nrow(pdc_catalog_r("invariant")), 23L)
  expect_identical(nrow(pdc_catalog_r("group")), 20L + 11L + 1L + 6L)
  expect_identical(pdc_water_count, c(0, 5, 4, 4, 0, 4, 4, 0, 2, 0, 0, 3, 0, 0, 0, 3, 3, 1, 2, 0))
  expect_equal(pdc_rt, 8.314 * 298.15 / 1000, tolerance = 1e-4)
  # Gs(U) = HP * A^U.
  expect_equal(pdc_gs_unfolded, pdc_legacy_properties$HP * pdc_area_unfolded, tolerance = 1e-12)
})

test_that("GLN and GLU are exchanged back in corrected mode only (D018)", {
  seqs <- c(q = "Q", e = "E")
  tags <- paste0(c("IP", "Pa", "Pb", "Z1", "Z2", "Z3", "Mw", "HP", "Pt"), "_NO_PRT_N1")
  legacy <- pdc_calculate(seqs, tags, mode = "legacy")
  corrected <- pdc_calculate(seqs, tags)
  expect_identical(unlist(legacy[1, 2:7], use.names = FALSE), c(3.22, 1.44, 0.75, 3.08, 0.39, -0.07))
  expect_identical(unlist(corrected[1, 2:7], use.names = FALSE), c(5.65, 1.27, 0.80, 2.18, 0.53, -1.14))
  expect_identical(unlist(corrected[2, 2:7], use.names = FALSE), unlist(legacy[1, 2:7], use.names = FALSE))
  expect_identical(corrected[, 8:10], legacy[, 8:10])
  expect_identical(pdc_corrections("corrected", c(D018 = FALSE))$applied[1], FALSE)
})

test_that("modifiers reproduce residue values read from the JAR", {
  # JAR, single-position range groups. s: A=0, R=2, N=-3, D=5, C=0, Q=1.5, E=4.
  s <- custom_values(c(0, 2, -3, 5, 0, 1.5, 4), c("A", "R", "N", "D", "C", "Q", "E"))
  ctx <- engine_ctx(properties = list(s = s))
  x <- matrix(pdc_index_values(one_protein("ARNDCQE"), "s", NA, "custom", ctx))
  jar <- rbind(
    AC1 = c(0, -6, -21, -15, 0, 6, 6), AC2 = c(0, 10, 0, 17.5, 0, 7.5, 0),
    GR1 = c(0, -0.8571429, -3, -2.1428571, 0, 0.8571429, 0.8571429), GR2 = c(0, 0.7142857, 0, 1.25, 0, 0.5357143, 0),
    KH1 = c(0, 1.4142136, 1.7320508, 2.2360680, 0, 1.2247449, 2),
    KH2 = c(1.1892071, 4.1685053, 5.2651251, 5.6994064, 2.6020307, 3.8965114, 3.5650846),
    KH3 = c(2.5372133, 7.2792458, 9.9462834, 10.4316418, 6.9195379, 6.6436007, 4.9130907),
    IB = c(0.9486833, 1.3729474, 0.7596743, 0.7514353, 0.9177704, 1.0471998, 0.5454545),
    ES = c(-0.6024660, 3.5061111, -7.4779167, 9.3472222, -1.8611111, 1.1640278, 5.4241327))
  modifiers <- list(AC1 = c("AC", 1), AC2 = c("AC", 2), GR1 = c("GR", 1), GR2 = c("GR", 2), KH1 = c("KH", 1),
                    KH2 = c("KH", 2), KH3 = c("KH", 3), IB = c("IB", NA), ES = c("ES", NA))
  for (name in names(modifiers)) {
    m <- modifiers[[name]]
    got <- pdc_apply_modifier(x, m[[1L]], as.integer(m[[2L]]), ctx)[, 1L]
    expect_equal(got, unname(jar[name, ]), tolerance = 1e-6, info = name)
  }
  # GR keeps x_i when the neighbours sum to exactly 1 (JAR: Pt of KPAVNQIIQPVV, position 11).
  pt <- matrix(pdc_index_values(one_protein("KPAVNQIIQPVV"), "Pt", NA, "property", ctx))
  expect_equal(pdc_apply_modifier(pt, "GR", 2L, ctx)[11L, 1L], 0.47)
  expect_equal(pdc_apply_modifier(pt, "GR", 2L, engine_ctx("corrected", c(D004 = TRUE)))[11L, 1L], 0.47 / 24)
})

test_that("IB with zero neighbourhoods follows the closest rule found (D029)", {
  s <- custom_values(c(0, 3), c("A", "R"))
  ctx <- engine_ctx(properties = list(s = s))
  ib <- function(sequence) {
    pdc_apply_modifier(matrix(pdc_index_values(one_protein(sequence), "s", NA, "custom", ctx)), "IB", NA, ctx)[, 1L] / 3.5
  }
  # JAR: RAAAAAAA -> 0.3333 0.9107 1.5774 0 0 0 0 0 (exactly reproduced).
  expect_equal(ib("RAAAAAAA"), c(1 / 3, 1 / 3 + 1 / sqrt(3), 1 / sqrt(3) + 1, 0, 0, 0, 0, 0))
  # JAR: AARAAAAA -> 0 0.9107 0.6667 0.9107 1.5774 0 0 0. The R engine also
  # gives 1/sqrt(3) to the first residue; the JAR gives 0 (known difference).
  got <- ib("AARAAAAA")
  expect_equal(got[-1L], c(1 / sqrt(3) + 1 / 3, 2 / 3, 1 / 3 + 1 / sqrt(3), 1 / sqrt(3) + 1, 0, 0, 0))
  expect_equal(got[[1L]], 1 / sqrt(3))
  expect_identical(ib("AAAAAAAA"), rep(0, 8))
})

test_that("invariants reproduce the JAR's edge cases and undefined values", {
  # s: A=0, R=2, N=-3, D=5, C=0. JAR values, legacy mode (-9999 = undefined).
  s <- custom_values(c(0, 2, -3, 5, 0), c("A", "R", "N", "D", "C"))
  inv <- c("N1", "N2", "N3", "Ar", "P2", "P3", "M", "G", "V", "CV", "Q3", "S", "RA", "MN", "K", "Q1", "MX", "DE", "Q2", "I50",
           "SI5", "MI5", "TI5")
  seqs <- c(one = "R", two = "RN", four = "RNDR", const = "GGGG", zeros = "AACR", negodd = "NNNR", allzero = "AC")
  got <- pdc_calculate(seqs, paste0("s_NO_PRT_", inv), mode = "legacy", properties = list(s = s))
  jar <- rbind(
    one = c(2, 2, 2, 2, 2, 2, 2, 2, -9999, -9999, 2, -9999, 0, 2, -9999, 2, 2, -9999, 2, 2, -9999, -9999, -9999),
    two = c(-1, 3.605551, -2.668402, -0.5, 2.549510, -2.117912, 12, -2.449490, 12.5, -7.071068, 2, -9999, 5, -3, -9999,
            -3, 2, 3.535534, 2, 5, 1, 1, 2),
    four = c(6, 6.4807407, 4.8488076, 1.5, 3.2403703, 3.0545574, 4.6153846, -2.7831577, 11, 2.2110832, 5, -0.6578429, 8,
             -3, 28.3698347, 2, 5, 3.3166248, 2, 3, 0.75, 1.5, 6),
    const = c(4, 2, 1.587401, 1, 1, 1, 1, 1, 0, 0, 1, -9999, 0, 1, -9999, 1, 1, 0, 1, 0, 0, 0, 0),
    zeros = c(2, 2, 2, 0.5, 1, 1.2599210, 8, 1.1892071, 1, 2, 2, 1.5, 2, 0, 42.75, 0, 2, 1, 0, 2, 0.4056391, 0.8112781,
              3.2451125),
    negodd = c(-7, 5.5677644, -4.1793392, -1.75, 2.7838822, -2.6328187, -8, -2.7108060, 6.25, -1.4285714, 2, 1.5, 5, -3,
               79.4166667, -3, 2, 2.5, -3, 5, 0.4056391, 0.8112781, 3.2451125),
    allzero = c(0, 0, 0, 0, 0, 0, -9999, 0, 0, -9999, 0, -9999, 0, 0, -9999, 0, 0, 0, 0, 0, 0, 0, 0))
  expect_equal(unname(as.matrix(got[, -1L])), unname(jar), tolerance = 1e-6)
  # Empty group: everything undefined.
  empty <- pdc_calculate(c(a = "AC"), paste0("s_NO_TRP_", inv), mode = "legacy", properties = list(s = s))
  expect_true(all(unlist(empty[, -1L]) == -9999))
  # Corrected mode reports undefined values as NA.
  expect_true(all(is.na(unlist(pdc_calculate(c(a = "AC"), paste0("s_NO_TRP_", inv), properties = list(s = s))[, -1L]))))
})

test_that("corrected S and K are the standard G1 and G2; legacy keeps the JAR formulas", {
  set.seed(3)
  values <- stats::setNames(round(stats::rnorm(20), 2), pdc_aa1)
  sequence <- paste(sample(pdc_aa1, 60, replace = TRUE), collapse = "")
  x <- unname(values[strsplit(sequence, "")[[1L]]])
  corrected <- pdc_calculate(c(p = sequence), c("v_NO_PRT_S", "v_NO_PRT_K"), properties = list(v = values))
  expect_equal(corrected$v_NO_PRT_S, published_skewness(x), tolerance = 1e-12)
  expect_equal(corrected$v_NO_PRT_K, published_kurtosis(x), tolerance = 1e-12)
  legacy <- pdc_calculate(c(p = sequence), c("v_NO_PRT_S", "v_NO_PRT_K"), mode = "legacy", properties = list(v = values))
  visit <- pdc_group_rows(one_protein(sequence), "PRT", NA, engine_ctx(), TRUE)
  expect_equal(legacy$v_NO_PRT_S, engine_skewness(x), tolerance = 1e-12)
  expect_equal(legacy$v_NO_PRT_K, engine_kurtosis(x[visit]), tolerance = 1e-12)
  # The legacy kurtosis overflows from 1,293 residues (D027); corrected does not.
  long <- paste(rep_len(pdc_aa1, 1293), collapse = "")
  y <- unname(values[strsplit(long, "")[[1L]]])
  order_long <- pdc_group_rows(one_protein(long), "PRT", NA, engine_ctx(), TRUE)
  k <- pdc_calculate(c(p = long), "v_NO_PRT_K", mode = "legacy", properties = list(v = values))$v_NO_PRT_K
  expect_equal(k, engine_kurtosis(y[order_long]), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(k, engine_kurtosis(y[order_long], wrap = prod))))
  expect_equal(pdc_calculate(c(p = long), "v_NO_PRT_K", properties = list(v = values))$v_NO_PRT_K, published_kurtosis(y),
               tolerance = 1e-10)
})

test_that("legacy visiting order follows the Java hash table and the group's residue order", {
  expect_identical(pdc_java_hash("A0"), 2063)
  expect_identical(pdc_java_hash("polygenelubricants"), 0)  # Integer.MIN_VALUE, sign bit masked
  # The model validated against the JAR on dev (test-native-formulas.R).
  model <- function(letters) {
    size <- 11
    slots <- vector("list", size)
    put <- function(key) {
      hash <- Reduce(function(h, code) (h * 31 + code) %% 2^32, utf8ToInt(key), 0) %% 2^31
      slot <- hash %% size + 1
      slots[[slot]] <<- c(key, slots[[slot]])
    }
    keys <- c("", paste0(letters, seq_along(letters) - 1L))
    for (i in seq_along(keys)) {
      if (i - 1 >= floor(size * 0.75)) {
        old <- slots
        size <- 2 * size + 1
        slots <- vector("list", size)
        for (slot in rev(seq_along(old))) for (key in old[[slot]]) put(key)
      }
      put(keys[[i]])
    }
    order <- match(unlist(rev(slots)), keys) - 1L
    order[order > 0L]
  }
  set.seed(5)
  for (n in c(1, 2, 8, 9, 30, 200)) {
    letters <- sample(pdc_aa1, n, replace = TRUE)
    expect_identical(pdc_hashtable_order(letters), model(letters), info = n)
  }
  protein <- one_protein("KAQELKAH")
  rows <- pdc_group_rows(protein, "AHR", NA, engine_ctx(), TRUE)
  expect_identical(protein$residues[rows], c("A", "A", "Q", "K", "K", "H", "E", "L")[order(match(c("A", "A", "Q", "K", "K", "H", "E", "L"), strsplit("ALMCQKHE", "")[[1L]]))])
  expect_identical(pdc_group_rows(protein, "AHR", NA, engine_ctx(), FALSE), 1:8)
})

test_that("mean options and the geometric mean follow ProtDCal 4.0", {
  s <- custom_values(c(0, 2, -3), c("A", "R", "N"))
  tags <- c("s_NO_PRT_G", "s_NO_PRT_M")
  run <- function(g, h, sequence = "AARN") {
    unlist(pdc_calculate(c(p = sequence), tags, mode = "legacy", properties = list(s = s),
                         settings = list(geometric_zero = g, harmonic_zero = h))[, -1L])
  }
  expect_equal(run(0, 0), c(-(6^(1 / 4)), 4 / (1 / 2 - 1 / 3)), ignore_attr = TRUE)
  expect_equal(run(1, 1), c(0, 4 / (1 / 2 - 1 / 3)), ignore_attr = TRUE)
  expect_equal(run(2, 2), c(-(6^(1 / 2)), 2 / (1 / 2 - 1 / 3)), ignore_attr = TRUE)
  # No overflow: roots are taken before the product (JAR: Mw_AC1_PRT_G finite).
  long <- paste(rep("W", 400), collapse = "")
  expect_equal(pdc_calculate(c(p = long), "Mw_NO_PRT_G", mode = "legacy")$Mw_NO_PRT_G, 186)
  # D024 (opt-in): a negative product with an even count is undefined.
  expect_true(is.na(pdc_calculate(c(p = "RN"), "s_NO_PRT_G", corrections = c(D024 = TRUE), properties = list(s = s))$s_NO_PRT_G))
  expect_error(pdc_calculate(c(p = "AR"), "Mw_NO_PRT_G", settings = list(geometric_zero = 3)), class = "protdcal_invalid_argument")
})

test_that("opt-in corrections change only their own descriptors", {
  seqs <- c(a = "MKTAYIAKQRQISFVKSHFSRQ", b = "ACDEFGHIKLMNPQRSTVWY")
  tags <- c("Mw_KH3_PRT_N1", "Mw_IB_PRT_N1", "Z1_NO_PRT_N1", "Z1_NO_PRT_N3", "Mw_NO_PRT_MI7", "Mw_AC12_PRT_N1", "Mw_NO_PRT_Ar")
  base <- pdc_calculate(seqs, tags)
  changed <- function(id) {
    other <- pdc_calculate(seqs, tags, corrections = stats::setNames(TRUE, id))
    names(base)[-1L][vapply(names(base)[-1L], function(t) !isTRUE(all.equal(base[[t]], other[[t]])), logical(1))]
  }
  expect_identical(changed("D005"), "Mw_KH3_PRT_N1")
  expect_identical(changed("D006"), "Mw_IB_PRT_N1")
  expect_identical(changed("D015"), c("Z1_NO_PRT_N1", "Z1_NO_PRT_N3"))
  expect_identical(changed("D001"), "Mw_NO_PRT_MI7")
  expect_identical(changed("D004"), "Mw_AC12_PRT_N1")
  expect_equal(pdc_calculate(seqs, "Mw_IB_PRT_N1", corrections = c(D006 = TRUE))[[2L]], 2 * base$Mw_IB_PRT_N1)
  expect_error(pdc_corrections("corrected", c(D999 = TRUE)), class = "protdcal_invalid_argument")
  expect_error(pdc_calculate(c(a = "AC"), "Mw_NO_PRT_N1", mode = "fixed"), class = "protdcal_invalid_argument")
})

test_that("custom properties and groups are validated and used", {
  s <- custom_values(c(10, 20), c("A", "C"))
  g <- list(first = c(1, 2), split = rbind(c(1, 1), c(4, 5)), far = c(10, 12))
  got <- pdc_calculate(c(p = "ACACA"), c("s_NO_first_N1", "s_NO_split_N1", "s_NO_far_N1", "Mw_NO_split_Ar"),
                       mode = "legacy", properties = list(s = s), groups = g)
  expect_identical(unlist(got[, -1L], use.names = FALSE), c(30, 10 + 20 + 10, -9999, (71 + 103 + 71) / 3))
  # D030: a range ending after the last residue is ignored (JAR), or truncated.
  tail <- list(tail = rbind(c(1, 1), c(4, 9)))
  expect_identical(pdc_calculate(c(p = "ACACA"), "s_NO_tail_N1", properties = list(s = s), groups = tail)$s_NO_tail_N1, 10)
  expect_identical(pdc_calculate(c(p = "ACACA"), "s_NO_tail_N1", corrections = c(D030 = TRUE), properties = list(s = s),
                                 groups = tail)$s_NO_tail_N1, 40)
  three <- stats::setNames(rep(1, 20), pdc_aa3)
  expect_identical(pdc_calculate(c(p = "AC"), "t_NO_PRT_N1", properties = list(t = three))$t_NO_PRT_N1, 2)
  bad_properties <- list(list(Mw = s), list(`1x` = s), list(a_b = s), list(s = s[-1]), list(s = replace(s, 1, NA)),
                         list(s = unname(s)))
  for (p in bad_properties) expect_error(pdc_calculate(c(p = "AC"), "Mw_NO_PRT_N1", properties = p), class = "protdcal_invalid_resource")
  expect_error(pdc_calculate(c(p = "AC"), "s_NO_PRT_N1", mode = "legacy", properties = list(s = replace(s, 1, -9999))),
               "D026", class = "protdcal_invalid_resource")
  expect_identical(pdc_calculate(c(p = "AC"), "s_NO_PRT_N1", properties = list(s = replace(s, 1, -9999)))$s_NO_PRT_N1, -9979)
  for (bad in list(list(PRT = c(1, 2)), list(g = c(2, 1)), list(g = c(0, 1)), list(g = c(1.5, 2)), list(g = "a"))) {
    expect_error(pdc_calculate(c(p = "AC"), "Mw_NO_PRT_N1", groups = bad), class = "protdcal_invalid_resource")
  }
})

test_that("sequence input is validated and FASTA files are read", {
  expect_error(pdc_calculate(c(p = "ACX"), "Mw_NO_PRT_N1"), class = "protdcal_invalid_sequences")
  expect_error(pdc_calculate(c(p = "acd"), "Mw_NO_PRT_N1"), class = "protdcal_invalid_sequences")
  expect_error(pdc_calculate(c(p = "AC", p = "AC"), "Mw_NO_PRT_N1"), class = "protdcal_invalid_sequences")
  expect_error(pdc_calculate(c(" p" = "AC"), "Mw_NO_PRT_N1"), class = "protdcal_invalid_sequences")
  expect_error(pdc_calculate("ACD", "Mw_NO_PRT_N1"), class = "protdcal_file_error")
  expect_error(pdc_calculate(c(p = "AC"), "A_NO_PRT_N1"), class = "protdcal_input_error")
  dir <- withr::local_tempdir()
  writeLines(c(">first protein|x", "ACD", "EF", "", ">second", "GH"), file.path(dir, "a.fasta"))
  writeLines(c(">third", "KL"), file.path(dir, "b.fa"))
  expect_identical(pdc_read_fasta(dir), c("first protein|x" = "ACDEF", second = "GH", third = "KL"))
  got <- pdc_calculate(file.path(dir, "a.fasta"), "Mw_NO_PRT_N1")
  expect_identical(got$id, c("first protein|x", "second"))
  expect_identical(got$Mw_NO_PRT_N1, c(71 + 103 + 115 + 129 + 147, 57 + 137))
  writeLines(c("ACD"), file.path(dir, "bad.fasta"))
  expect_error(pdc_read_fasta(file.path(dir, "bad.fasta")), class = "protdcal_invalid_sequences")
})

test_that("parallel workers give exactly the serial result", {
  set.seed(11)
  seqs <- vapply(c(5, 40, 7, 90, 13, 61, 2, 33), function(n) paste(sample(pdc_aa1, n, TRUE), collapse = ""), "")
  names(seqs) <- paste0("p", seq_along(seqs))
  tags <- c("Mw_ES_PRT_K", "HP_KH3_NPR_MI7", "Gw(U)_AC2_PLR_S", "Energy_IB_PRT_Ar", "Z1_GR1_ALA_N1")
  serial <- pdc_calculate(seqs, tags, mode = "legacy")
  parallel <- pdc_calculate(seqs, tags, mode = "legacy", workers = 2)
  expect_identical(parallel, serial)
  expect_identical(serial$id, names(seqs))
  expect_identical(attr(serial, "mode"), "legacy")
})
