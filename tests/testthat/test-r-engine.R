# The R engine without Java: grammar, formulas and validation.
# Numbers marked "JAR" were read from ProtDCal 4.0 at raw precision; they pin
# the behaviour the R engine shares with ProtDCal 4.0 where no JAR is
# available.

engine_ctx <- function(properties = list(), groups = list(), settings = list()) {
  pdc_context(properties, groups, settings)
}
one_protein <- function(sequence) pdc_as_proteins(c(p = sequence))[[1L]]
custom_values <- function(values, letters) {
  all <- stats::setNames(rep(1, 20), pdc_aa1)
  all[letters] <- values
  all
}

test_that("descriptor tags are parsed into their parts", {
  parsed <- pdc_parse_descriptors(c("Mw_NO_PRT_N1", "Gw(U)_AC12_NPR_MI50", "Pa_KH3_ALA_TI7", "wNc(HP)_NO_INT5_Ar",
                                    "HP_IB_SUP12.5_K", "s_ES_g1_V"), properties = "s", groups = "g1")
  expect_identical(parsed$index, c("Mw", "Gw(U)", "Pa", "wNc", "HP", "s"))
  expect_identical(parsed$weight, c(NA, NA, NA, "HP", NA, NA))
  expect_identical(parsed$modifier, c("NO", "AC", "KH", "NO", "IB", "ES"))
  expect_identical(parsed$modifier_parameter, c(NA, 12L, 3L, NA, NA, NA))
  expect_identical(parsed$group, c("PRT", "NPR", "ALA", "INT", "SUP", "g1"))
  expect_identical(parsed$group_parameter, c(NA, NA, NA, 5, 12.5, NA))
  expect_identical(parsed$invariant, c("N1", "MI", "TI", "Ar", "K", "V"))
  expect_identical(parsed$bins, c(NA, 50L, 7L, NA, NA, NA))
  expect_identical(parsed$family, c("property", "sequence_thermo", "property", "contact", "property", "custom"))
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
  index <- pdc_catalog("index")
  index <- index[index$r, , drop = FALSE]
  expect_identical(as.vector(table(index$family)[c("property", "sequence_thermo", "structure_thermo", "topographic", "contact")]),
                   c(15L, 3L, 10L, 6L, 17L))
  expect_setequal(unique(index$family), c("property", "sequence_thermo", "structure_thermo", "topographic", "contact"))
  expect_false(anyNA(index$description))
  expect_false(anyDuplicated(index$id) > 0)
  expect_true(all(lengths(pdc_residue_properties) == 20L))
  expect_identical(nrow(pdc_catalog("invariant")), 23L)
  expect_identical(sum(pdc_catalog("group")$r), 20L + 11L + 1L + 6L)
  expect_identical(unname(pdc_constant("water", "count")), c(0, 5, 4, 4, 0, 4, 4, 0, 2, 0, 0, 3, 0, 0, 0, 3, 3, 1, 2, 0))
  expect_equal(pdc_constant("thermodynamics", "RT"), 8.314 * 298.15 / 1000, tolerance = 1e-4)
  # Gs(U) = HP * A^U, with the unfolded areas of D066: those of the chain
  # ends for the first and last residue, the internal ones for the others.
  one_each <- list(residues = pdc_aa1, chain = rep("A", 20L))
  au <- c(pdc_unfolded_areas("total", "chain_start")[[1L]], pdc_unfolded_areas("total")[2:19],
          pdc_unfolded_areas("total", "chain_end")[[20L]])
  expect_equal(pdc_sequence_thermo(one_each, "Gs(U)"), unname(pdc_residue_properties$HP * au), tolerance = 1e-12)
  # Every residue a chain of its own: the isolated values.
  apart <- list(residues = pdc_aa1, chain = LETTERS[1:20])
  expect_equal(pdc_sequence_thermo(apart, "Gs(U)"), unname(pdc_residue_properties$HP * pdc_unfolded_areas("total", "isolated")),
               tolerance = 1e-12)
})

test_that("GLN and GLU have their own values in IP, Pa, Pb, Z1-Z3 and ECI (D018)", {
  seqs <- c(q = "Q", e = "E")
  tags <- paste0(c("IP", "Pa", "Pb", "Z1", "Z2", "Z3", "ECI", "Mw", "HP", "ISA", "Pt"), "_NO_PRT_N1")
  got <- pdc_calculate(seqs, tags)
  # JAR: GLN 3.22 1.44 0.75 3.08 0.39 -0.07 1.31 and GLU 5.65 1.27 0.80 2.18 0.53 -1.14 1.36
  # (exchanged; ECI checked against Collantes and Dunn 1995).
  expect_identical(unlist(got[1, 2:8], use.names = FALSE), c(5.65, 1.27, 0.80, 2.18, 0.53, -1.14, 1.36))
  expect_identical(unlist(got[2, 2:8], use.names = FALSE), c(3.22, 1.44, 0.75, 3.08, 0.39, -0.07, 1.31))
  # Mw and HP are correct in the JAR; so is ISA (confirmed against the same source).
  expect_identical(unlist(got[, 9:11], use.names = FALSE), c(128, 129, -3.5, -3.5, 19.53, 30.19))
  # Pt: Levitt's LEVM780103 (JAR: GLN 1.00, GLU 0.97, of unknown source).
  expect_identical(got$Pt_NO_PRT_N1, c(0.98, 0.99))
  expect_identical(pdc_residue_properties$Pt, c(0.77, 0.88, 1.28, 1.41, 0.81, 0.98, 0.99, 1.64, 0.68, 0.51, 0.58, 0.96, 0.41,
                                                0.59, 1.91, 1.32, 1.04, 0.76, 1.05, 0.47))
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
  # The JAR's GR keeps x_i when the neighbours sum to exactly 1 (Pt of KPAVNQIIQPVV, position 11,
  # with the JAR's Pt column; the R engine's Pt is Levitt's LEVM780103, D018). The residue has
  # neighbours, so the R engine applies the operator (D028).
  jar_pt <- stats::setNames(c(0.78, 0.88, 1.28, 1.41, 0.8, 1, 0.97, 1.64, 0.69, 0.51, 0.59, 0.96, 0.39, 0.58, 1.91, 1.33,
                              1.03, 0.75, 1.05, 0.47), pdc_aa1)
  pt_ctx <- engine_ctx(properties = list(ptj = jar_pt))
  pt <- matrix(pdc_index_values(one_protein("KPAVNQIIQPVV"), "ptj", NA, "custom", pt_ctx))
  expect_equal(pdc_apply_modifier(pt, "GR", 2L, pt_ctx)[11L, 1L], 0.47 / 24)  # JAR: 0.47
  # Without a neighbour at distance k the value is kept (D004, as in ProtDCal).
  expect_identical(pdc_calculate(c(p = "AC"), c("Mw_AC2_PRT_N1", "Mw_GR2_PRT_N1"))[1, -1L],
                   data.frame(Mw_AC2_PRT_N1 = 174, Mw_GR2_PRT_N1 = 174))
})

test_that("IB keeps the unmodified value where it cannot be applied (D029, D007)", {
  s <- custom_values(c(0, 3), c("A", "R"))
  ctx <- engine_ctx(properties = list(s = s))
  ib <- function(sequence) {
    pdc_apply_modifier(matrix(pdc_index_values(one_protein(sequence), "s", NA, "custom", ctx)), "IB", NA, ctx)[, 1L]
  }
  # A residue with a zero sum S among its terms keeps its value, which is 0.
  # JAR: RAAAAAAA -> 3.5 * (1/3, 1/3 + 1/sqrt(3), 1/sqrt(3) + 1, 0, ...), counting S = 0 as 1.
  expect_equal(ib("RAAAAAAA") / 3.5, c(1 / 3, 0, 0, 0, 0, 0, 0, 0))
  # JAR: AARAAAAA -> 3.5 * (0, 1/sqrt(3) + 1/3, 2/3, 1/3 + 1/sqrt(3), 1/sqrt(3) + 1, 0, 0, 0).
  expect_equal(ib("AARAAAAA") / 3.5, c(0, 0, 2 / 3, 0, 0, 0, 0, 0))
  expect_identical(ib("AAAAAAAA"), rep(0, 8))
  # Without zeros the values follow the formula, and summed over the chain they
  # give the IB index of SI Table SM-10 (factor (N - 1)/2 per residue, D006).
  v <- c(2, 5, 1, 4)
  s4 <- c(v[1] + v[2], v[1] + v[2] + v[3], v[2] + v[3] + v[4], v[3] + v[4])
  got <- pdc_apply_modifier(matrix(v), "IB", NA, ctx)[, 1L]
  expect_equal(sum(got), (4 - 1) * sum((s4[-4] * s4[-1])^(-1 / 2)))
  # A chain of one has no vicinity: the value is kept (the JAR's factor 0 gives 0).
  expect_identical(pdc_apply_modifier(matrix(7), "IB", NA, ctx)[, 1L], 7)
  # Chains of two and three residues (lost by the JAR) follow the formula.
  expect_equal(pdc_apply_modifier(matrix(c(2, 5)), "IB", NA, ctx)[, 1L], c(0.5, 0.5) / 7)
})

test_that("KH on a chain shorter than m keeps the unmodified values (D007)", {
  got <- pdc_calculate(c(p = "AC"), c("Mw_KH3_PRT_N1", "Mw_KH2_PRT_N1", "Mw_NO_PRT_N1"))
  expect_identical(got$Mw_KH3_PRT_N1, got$Mw_NO_PRT_N1)  # JAR: 0 in IDL runs, 174 in projects
  # KH2 of AC: each residue has its own segment and the pair: sqrt(x) + (71 * 103)^(1/4).
  expect_equal(got$Mw_KH2_PRT_N1, sqrt(71) + sqrt(103) + 2 * (71 * 103)^(1 / 4))
})

test_that("invariants reproduce the JAR's edge cases and undefined values", {
  # s: A=0, R=2, N=-3, D=5, C=0. JAR values (-9999 = undefined); the columns
  # S and K are replaced below by the published G1 and G2 (D016, D017).
  s <- custom_values(c(0, 2, -3, 5, 0), c("A", "R", "N", "D", "C"))
  inv <- c("N1", "N2", "N3", "Ar", "P2", "P3", "M", "G", "V", "CV", "Q3", "S", "RA", "MN", "K", "Q1", "MX", "DE", "Q2", "I50",
           "SI5", "MI5", "TI5")
  seqs <- c(one = "R", two = "RN", four = "RNDR", const = "GGGG", zeros = "AACR", negodd = "NNNR", allzero = "AC")
  got <- pdc_calculate(seqs, paste0("s_NO_PRT_", inv), properties = list(s = s))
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
  jar[jar == -9999] <- NA
  # G of an all-zero group is undefined (D003; the JAR gives 0).
  jar["allzero", inv == "G"] <- NA
  # G takes the sign of the majority of the non-zero values (D024; the JAR
  # the sign of the product): two (-3, 2) is a tie, four (2, -3, 5, 2) mostly positive.
  jar[c("two", "four"), inv == "G"] <- abs(jar[c("two", "four"), inv == "G"])
  values <- list(four = c(2, -3, 5, 2), zeros = c(0, 0, 0, 2), negodd = c(-3, -3, -3, 2))
  for (id in names(values)) {
    jar[id, inv == "S"] <- published_skewness(values[[id]])
    jar[id, inv == "K"] <- published_kurtosis(values[[id]])
  }
  expect_equal(unname(as.matrix(got[, -1L])), unname(jar), tolerance = 1e-6)
  # Empty group: everything undefined (NA; ProtDCal 4.0 writes -9999, D026).
  empty <- pdc_calculate(c(a = "AC"), paste0("s_NO_TRP_", inv), properties = list(s = s))
  expect_true(all(is.na(unlist(empty[, -1L]))))
})

test_that("S and K are the standard G1 and G2, without overflow (D016, D017, D027)", {
  set.seed(3)
  values <- stats::setNames(round(stats::rnorm(20), 2), pdc_aa1)
  sequence <- paste(sample(pdc_aa1, 60, replace = TRUE), collapse = "")
  x <- unname(values[strsplit(sequence, "")[[1L]]])
  got <- pdc_calculate(c(p = sequence), c("v_NO_PRT_S", "v_NO_PRT_K"), properties = list(v = values))
  expect_equal(got$v_NO_PRT_S, published_skewness(x), tolerance = 1e-12)
  expect_equal(got$v_NO_PRT_K, published_kurtosis(x), tolerance = 1e-12)
  # K does not depend on the order of the residues (ProtDCal 4.0's does).
  shuffled <- paste(rev(strsplit(sequence, "")[[1L]]), collapse = "")
  expect_equal(pdc_calculate(c(p = shuffled), "v_NO_PRT_K", properties = list(v = values))$v_NO_PRT_K, got$v_NO_PRT_K,
               tolerance = 1e-12)
  # ProtDCal 4.0's K overflows from 1,293 residues; this one does not.
  long <- paste(rep_len(pdc_aa1, 1293), collapse = "")
  y <- unname(values[strsplit(long, "")[[1L]]])
  expect_equal(pdc_calculate(c(p = long), "v_NO_PRT_K", properties = list(v = values))$v_NO_PRT_K, published_kurtosis(y),
               tolerance = 1e-10)
  # Its S overflows from 46,342 residues (n(n - 2) as a 32-bit integer).
  longer <- paste(rep_len(pdc_aa1, 46342), collapse = "")
  z <- unname(values[strsplit(longer, "")[[1L]]])
  expect_equal(pdc_calculate(c(p = longer), "v_NO_PRT_S", properties = list(v = values))$v_NO_PRT_S, published_skewness(z),
               tolerance = 1e-10)
  expect_true(is.na(suppressWarnings(46342L * 46340L)))  # what 32-bit sizes would give
})

test_that("I50 of a one-residue group is the value itself (D060, as in ProtDCal)", {
  got <- pdc_calculate(c(a = "W", b = "WA"), c("Mw_NO_PRT_I50", "Mw_NO_PRT_Q1", "Mw_NO_PRT_Q3"))
  expect_identical(got$Mw_NO_PRT_I50, c(186, 115))
  expect_identical(got$Mw_NO_PRT_Q3[2] - got$Mw_NO_PRT_Q1[2], 115)
})

test_that("groups hold their residues in sequence order", {
  protein <- one_protein("KAQELKAHGW")
  expect_identical(pdc_group_rows(protein, "AHR", NA, engine_ctx()), 1:8)
  expect_identical(pdc_group_rows(protein, "LYS", NA, engine_ctx()), c(1L, 6L))
  expect_identical(pdc_group_rows(protein, "UFR", NA, engine_ctx()), 9L)
  expect_identical(pdc_group_rows(protein, "PRT", NA, engine_ctx()), 1:10)
  expect_identical(pdc_group_rows(protein, "TRP", NA, engine_ctx()), 10L)
  expect_identical(pdc_group_rows(protein, "CYS", NA, engine_ctx()), integer())
})

test_that("G and M: zeros skipped, empty and all-zero groups undefined (D003); sign of G by majority (D024)", {
  s <- custom_values(c(0, 2, -3), c("A", "R", "N"))
  tags <- c("s_NO_PRT_G", "s_NO_PRT_M")
  run <- function(g, h, sequence = "AARN") {
    unlist(pdc_calculate(c(p = sequence), tags, properties = list(s = s),
                         settings = list(geometric_zero = g, harmonic_zero = h))[, -1L])
  }
  # Options 0 and 1: zeros left out of the product and the sum, counted in N.
  # JAR, option 1: G = 0 when a value is 0; M as with option 0. One positive
  # and one negative value: no majority, G positive (JAR: negative product).
  expect_equal(run(0, 0), c(6^(1 / 4), 4 / (1 / 2 - 1 / 3)), ignore_attr = TRUE)
  expect_identical(run(1, 1), run(0, 0))  # option 1: an alias of option 0
  # Option 2: zeros removed from N.
  expect_equal(run(2, 2), c(6^(1 / 2), 2 / (1 / 2 - 1 / 3)), ignore_attr = TRUE)
  # An all-zero group is undefined under every option (JAR: G = 0, M = -9999).
  for (option in 0:2) expect_true(all(is.na(run(option, option, "AAA"))))
  # A sum of reciprocals of 0 leaves M undefined, as in the JAR.
  s2 <- custom_values(c(2, -2), c("A", "R"))
  expect_true(is.na(pdc_calculate(c(p = "AR"), "s_NO_PRT_M", properties = list(s = s2))$s_NO_PRT_M))
  # No overflow: roots are taken before the product (JAR: Mw_AC1_PRT_G finite).
  long <- paste(rep("W", 400), collapse = "")
  expect_equal(pdc_calculate(c(p = long), "Mw_NO_PRT_G")$Mw_NO_PRT_G, 186)
  # D024: G is negative when most non-zero values are negative, whatever the
  # sign of the product (JAR: the sign of the product).
  g <- function(sequence) pdc_calculate(c(p = sequence), "s_NO_PRT_G", properties = list(s = s))$s_NO_PRT_G
  expect_equal(g("NNR"), -(18^(1 / 3)))       # two negative, one positive (JAR: positive)
  expect_equal(g("NRR"), 12^(1 / 3))          # one negative, two positive (JAR: negative)
  expect_equal(g("NNNR"), -(54^(1 / 4)))      # three negative (JAR: negative as well)
  expect_equal(g("RN"), sqrt(6))              # tie: positive
  expect_error(pdc_calculate(c(p = "AR"), "Mw_NO_PRT_G", settings = list(geometric_zero = 3)), class = "protdcal_invalid_argument")
})

test_that("information content uses k bins with the maximum in the last (D001)", {
  s <- custom_values(c(0, 1, 2), c("A", "R", "N"))
  info <- function(sequence, tags) unlist(pdc_calculate(c(p = sequence), tags, properties = list(s = s))[, -1L])
  # One bin holds every value (the JAR gives the maximum a second bin).
  expect_identical(info("AARN", c("s_NO_PRT_MI1", "s_NO_PRT_TI1")), c(s_NO_PRT_MI1 = 0, s_NO_PRT_TI1 = 0))
  # Two bins [0, 1) and [1, 2]: counts 1 and 2 (the JAR: 1, 1, 1 in three bins, log2(3)).
  p <- c(1, 2) / 3
  expect_equal(info("ARN", c("s_NO_PRT_MI2", "s_NO_PRT_SI2", "s_NO_PRT_TI2")),
               c(-sum(p * log2(p)), -sum(p * log2(p)) / log2(3), -3 * sum(p * log2(p))), ignore_attr = TRUE)
  # A value on an inner edge belongs to the upper bin.
  expect_equal(info("ARNN", "s_NO_PRT_MI2"), -(0.25 * log2(0.25) + 0.75 * log2(0.75)), ignore_attr = TRUE)
})

test_that("modifiers act on each chain separately (D058)", {
  tags <- c("Mw_AC1_PRT_N1", "Mw_GR1_PRT_N1", "Mw_KH2_PRT_N1", "Mw_IB_PRT_N1", "Mw_ES_PRT_N1", "Mw_NO_PRT_N1")
  ctx <- engine_ctx()
  req <- pdc_compile_request(tags, ctx)
  chains <- c(A = "MKTAYIAKQR", B = "GSWYP")
  residues <- unlist(strsplit(chains, ""), use.names = FALSE)
  both <- pdc_protein("AB", residues, rep(names(chains), nchar(chains)))
  separate <- vapply(chains, function(x) pdc_evaluate_protein(one_protein(x), req, ctx), numeric(length(tags)))
  expect_equal(pdc_evaluate_protein(both, req, ctx), rowSums(separate))
  # As one chain the values differ (residues of the two chains become neighbours).
  expect_false(isTRUE(all.equal(pdc_evaluate_protein(one_protein(paste(chains, collapse = "")), req, ctx)[1:5],
                                rowSums(separate)[1:5])))
  # Structures: 1UBQ with residues 39-76 relabelled as chain B gives the sums of the two halves.
  lines <- readLines(testthat::test_path("fixtures", "1UBQ.pdb"))
  atom <- startsWith(lines, "ATOM  ")
  second <- which(atom)[as.integer(substr(lines[atom], 23, 26)) >= 39L]
  substr(lines[second], 22, 22) <- "B"
  path <- file.path(tempfile(), "1UBQ_AB.pdb")
  dir.create(dirname(path))
  writeLines(lines, path)
  ubq <- pdc_read_pdb(path)[[1L]]
  halves <- tapply(ubq$residues, ubq$chain, paste, collapse = "")
  got <- unlist(pdc_calculate(path, tags)[1, -1L])
  expect_equal(unname(got), unname(colSums(as.matrix(pdc_calculate(halves, tags)[, -1L]))))
})

test_that("custom properties and groups are validated and used", {
  s <- custom_values(c(10, 20), c("A", "C"))
  g <- list(first = c(1, 2), split = rbind(c(1, 1), c(4, 5)), far = c(10, 12))
  got <- pdc_calculate(c(p = "ACACA"), c("s_NO_first_N1", "s_NO_split_N1", "s_NO_far_N1", "Mw_NO_split_Ar"),
                       properties = list(s = s), groups = g)
  expect_identical(unlist(got[, -1L], use.names = FALSE), c(30, 10 + 20 + 10, NA, (71 + 103 + 71) / 3))
  # D030: a range ending after the last residue keeps its residues up to the
  # end (the JAR ignores the whole range and gives 10); a range that starts
  # after the end is empty.
  tail <- list(tail = rbind(c(1, 1), c(4, 9)))
  expect_identical(pdc_calculate(c(p = "ACACA"), "s_NO_tail_N1", properties = list(s = s), groups = tail)$s_NO_tail_N1, 40)
  three <- stats::setNames(rep(1, 20), pdc_aa3)
  expect_identical(pdc_calculate(c(p = "AC"), "t_NO_PRT_N1", properties = list(t = three))$t_NO_PRT_N1, 2)
  bad_properties <- list(list(Mw = s), list(`1x` = s), list(a_b = s), list(s = s[-1]), list(s = replace(s, 1, NA)),
                         list(s = unname(s)))
  for (p in bad_properties) expect_error(pdc_calculate(c(p = "AC"), "Mw_NO_PRT_N1", properties = p), class = "protdcal_invalid_resource")
  # -9999 is an ordinary value (ProtDCal 4.0 drops such residues, D026).
  expect_identical(pdc_calculate(c(p = "AC"), "s_NO_PRT_N1", properties = list(s = replace(s, 1, -9999)))$s_NO_PRT_N1, -9979)
  for (bad in list(list(PRT = c(1, 2)), list(g = c(2, 1)), list(g = c(0, 1)), list(g = c(1.5, 2)), list(g = "a"))) {
    expect_error(pdc_calculate(c(p = "AC"), "Mw_NO_PRT_N1", groups = bad), class = "protdcal_invalid_resource")
  }
})

test_that("custom properties are read from delimited files in either layout", {
  dir <- withr::local_tempdir()
  file <- function(name, lines) {
    path <- file.path(dir, name)
    writeLines(lines, path, useBytes = TRUE)
    path
  }
  p1 <- stats::setNames(as.double(1:20), pdc_aa1)
  p2 <- stats::setNames((1:20) / 8, pdc_aa1)
  # One residue per line, comma-separated, with comments and blank lines.
  long <- file("long.csv", c("# two properties", "residue,P1,P2", "", paste(pdc_aa1, p1, p2, sep = ",")))
  expect_identical(pdc_read_properties(long), list(P1 = p1, P2 = p2))
  # One property per line, tab-separated, three-letter codes in another order.
  order <- sample(20L)
  wide <- file("wide.tsv", c(paste(c("name", pdc_aa3[order]), collapse = "\t"), paste(c("P1", p1[order]), collapse = "\t")))
  expect_identical(pdc_read_properties(wide), list(P1 = p1))
  # Semicolons with decimal commas, lower-case codes, a byte-order mark and quotes.
  euro <- file("euro.csv", c("\ufeff\"Residue\";\"P2\"", paste0("\"", tolower(pdc_aa3), "\";", sub(".", ",", format(p2), fixed = TRUE))))
  expect_identical(pdc_read_properties(euro), list(P2 = p2))
  # ProtDCal's PropertyIndices.idx: blanks, HYS for histidine, trailing blanks.
  idx <- file("PropertyIndices.idx", c(paste(c("NombreIDX", sub("HIS", "HYS", pdc_aa3)), collapse = "  "),
                                       paste(c("idx1", p1, ""), collapse = " ")))
  expect_identical(pdc_read_properties(idx), list(idx1 = p1))
  # Several files; the descriptors use the values of the file.
  expect_identical(pdc_read_properties(c(wide, euro)), list(P1 = p1, P2 = p2))
  got <- pdc_calculate(c(s = "ACDKLW"), c("P1_NO_PRT_N1", "P2_NO_PRT_Ar"), properties = long)
  expect_equal(unlist(got[1, -1L], use.names = FALSE), c(sum(p1[c("A", "C", "D", "K", "L", "W")]), mean(p2[c("A", "C", "D", "K", "L", "W")])))
  project <- pdc_project(c("Mw", "P1"), groups = "PRT", invariants = "N1", properties = long)
  expect_identical(project$properties$P1, p1)
  strict <- tempfile(fileext = ".proj")
  pdc_project_write(project, strict)
  expect_identical(pdc_calculate(c(s = "ACDKLW"), project = strict, properties = long)$P1_NO_PRT_N1, got$P1_NO_PRT_N1)
  # Names that only ProtDCal reserves are free custom names here.
  fuk <- file("fuk.csv", c("residue,Fuk", paste(pdc_aa1, p1, sep = ",")))
  expect_identical(pdc_calculate(c(s = "AC"), "Fuk_NO_PRT_N1", properties = fuk)$Fuk_NO_PRT_N1, 6)
  # Refused: missing, repeated or unnamed residues, non-numbers, built-in or
  # repeated names, a property in two files.
  bad <- list(
    missing = c("residue,P1", paste(pdc_aa1[-1], 1:19, sep = ",")),
    repeated = c("residue,P1", paste(c(pdc_aa1[-1], "R"), 1:20, sep = ",")),
    unnamed = c("a,b", paste(1:20, 1:20, sep = ",")),
    text = c("residue,P1", paste(pdc_aa1, c(1:19, "x"), sep = ",")),
    infinite = c("residue,P1", paste(pdc_aa1, c(1:19, "Inf"), sep = ",")),
    builtin = c("residue,HP", paste(pdc_aa1, 1:20, sep = ",")),
    twice = c("residue,P1,P1", paste(pdc_aa1, 1:20, 1:20, sep = ",")),
    header = "residue,P1")
  for (name in names(bad)) {
    expect_error(pdc_read_properties(file(paste0(name, ".csv"), bad[[name]])), class = "protdcal_invalid_resource", info = name)
  }
  expect_error(pdc_read_properties(c(long, long)), "more than one file", class = "protdcal_invalid_resource")
  expect_error(pdc_read_properties(file.path(dir, "none.csv")), class = "protdcal_file_error")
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
  tags <- c("Mw_ES_PRT_K", "HP_KH3_NPR_MI7", "Gw(U)_AC2_PLR_S", "ISA_IB_PRT_Ar", "Z1_GR1_ALA_N1")
  serial <- pdc_calculate(seqs, tags)
  parallel <- pdc_calculate(seqs, tags, workers = 2)
  expect_identical(parallel, serial)
  expect_identical(serial$id, names(seqs))
  expect_identical(attr(serial, "engine")$constants, pdc_constants_provenance())
  expect_identical(attr(serial, "engine")$engine, "r")
})

test_that("parallel workers search the libraries of the session first", {
  library <- withr::local_tempdir()
  cluster <- parallel::makePSOCKcluster(1L)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  withr::with_libpaths(library, action = "prefix",
                       expect_equal(pdc_calculate(c(p = "ACDEFGHIK"), "Mw_NO_PRT_N1", cluster = cluster)$Mw_NO_PRT_N1, 1000))
  expect_identical(parallel::clusterEvalQ(cluster, .libPaths()[1L])[[1L]], normalizePath(library, "/"))
})
