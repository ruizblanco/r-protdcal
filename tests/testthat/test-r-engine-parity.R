# The R engine against ProtDCal 4.0 (sequences), for the descriptors no
# correction applies to: no S or K (D016, D017, D027), no information content
# (D001; compared below with the JAR's bins) and none of IP, Pa, Pb, Z1-Z3,
# ECI, Pt (D018; ECI and Pt are compared below with the JAR's columns).
# Undefined values (NA here, -9999 in 4.0, D026) agree. Agreement means a
# relative difference of at most 1e-9. The corrections that only the data
# trigger (D003, D007, D028, D029, D030) are identified so that any other
# difference fails; so is D024, the sign of G (the majority of the non-zero
# values in R, the sign of the product in the JAR), with the JAR's magnitude.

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
  bad <- parity_differences(r, jar)
  m <- as.matrix(r[, -1L])
  rownames(m) <- r$id
  list(bad = bad, r = m[cbind(rownames(bad), tags[bad[, 2L]])], jar = jar[bad])
}

# D024: G with the JAR's magnitude and the other sign.
parity_g_sign <- function(tags, r, jar) {
  grepl("_G$", tags) & !is.na(r) & sign(r) == -sign(jar) & abs(abs(r) - abs(jar)) <= 1e-9 * pmax(1, abs(jar))
}

# D024: the sign of G in the R engine, from the group's values.
parity_majority_sign <- function(x) {
  x <- x[x != 0]
  if (sum(x < 0) > sum(x > 0)) -1 else 1
}

# Information content as ProtDCal 4.0 computes it (D001): the bin edges advance
# by repeated addition of the width while the lower edge does not exceed the
# maximum, so the maximum normally gets a bin k + 1 of its own.
parity_legacy_information <- function(x, k) {
  if (length(x) < 2L) return(NA_real_)
  if (max(x) == min(x)) return(0)
  low <- min(x)
  width <- abs(max(x) - low) / k
  edges <- edge <- low
  while (edge <= max(x) && length(edges) <= k + 4L) {
    edge <- edge + width
    edges <- c(edges, edge)
  }
  share <- tabulate(findInterval(x, edges), nbins = length(edges) - 1L) / length(x)
  share <- share[share > 0]
  -sum(share * log2(share))
}

# D028: whether the JAR leaves some residue of `sequence` undivided in GR<k>
# because its neighbours at distance k sum to exactly 1 (x * sum == x, with the
# JAR's order of additions). `values`: residue values by one-letter code.
parity_gr_unit_sum <- function(sequence, values, k) {
  x <- unname(values[strsplit(sequence, "")[[1L]]])
  n <- length(x)
  any(vapply(seq_len(n), function(i) {
    if (i + k > n && i - k < 1L) return(FALSE)
    s <- 0
    if (i + k <= n) s <- s + x[i + k]
    if (i - k >= 1L) s <- s + x[i - k]
    x[i] != 0 && x[i] * s == x[i]
  }, logical(1)))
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
                  "Q2", "I50")
  # Gs(U) is left out: the R engine uses the unfolded areas of D066 (next test).
  tags <- parity_tags(c("Mw", "HP", "ISA", "Ap", "L1-9", "DHf", "Xi", "Gw(U)", "W(U)", "SIK", "EP3", "Energy"),
                      c("NO", "AC1", "AC3", "GR2", "KH3", "IB", "ES"),
                      c("PRT", "AHR", "NPR", "PCR", "NCR", "UFR", "PLR", "BSR", "ARM", "ALA", "LYS"), invariants)
  cmp <- parity_compare(sequences, tags)
  bad <- cmp$bad
  # D007: on the one-residue protein the JAR gives 0 for KH3 (IDL) and IB
  # (factor 0); the R engine keeps the unmodified value, as the operators
  # cannot be applied. D029: IB next to zero sums (Gw(U) is 0 for residues
  # without water molecules). D028: GR2 where some neighbours sum to exactly 1.
  # D003: G of an all-zero group, undefined in R and 0 in the JAR.
  bad_tags <- tags[bad[, 2L]]
  bad_ids <- names(sequences)[match(rownames(bad), names(sequences))]
  short <- grepl("_(KH3|IB)_", bad_tags) & bad_ids == "s1"
  bad_index <- sub("_.*$", "", bad_tags)
  unit_sum <- grepl("_GR2_", bad_tags) & bad_index %in% names(pdc_residue_properties)
  unit_sum[unit_sum] <- mapply(function(id, index) {
    parity_gr_unit_sum(sequences[[id]], stats::setNames(pdc_residue_properties[[index]], pdc_aa1), 2L)
  }, bad_ids[unit_sum], bad_index[unit_sum])
  all_zero <- grepl("_G$", bad_tags) & is.na(cmp$r) & cmp$jar == 0
  g_sign <- parity_g_sign(bad_tags, cmp$r, cmp$jar)
  known <- grepl("^Gw\\(U\\)_IB_", bad_tags) | short | unit_sum | all_zero | g_sign
  expect_gt(sum(unit_sum), 0L)
  expect_gt(sum(g_sign), 0L)
  expect_identical(bad_tags[!known], character())
  # D003, D007, D024 and D028 are identified exactly; D029 stays rare.
  expect_lt(sum(known & !short & !unit_sum & !all_zero & !g_sign), 0.01 * length(tags) * length(sequences))
})

test_that("Gs(U) is HP times the unfolded area: ProtDCal's own areas in the JAR, those of D066 in R", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- parity_sequences(c(1, 12, 78), seed = 3)
  tags <- c("Gs(U)_NO_PRT_N1", "Gs(U)_NO_PRT_MX")
  jar <- oracle_idl(list(a = tags), sequences = sequences)$tables$a
  r <- pdc_calculate(sequences, tags)
  hp <- stats::setNames(pdc_residue_properties$HP, pdc_aa1)
  for (id in names(sequences)) {
    aa <- strsplit(sequences[[id]], "")[[1L]]
    legacy <- unname(hp[aa] * pdc_constant("legacy", "area_unfolded")[aa])
    new <- unname(hp[aa]) * pdc_residue_unfolded(pdc_as_proteins(sequences[id])[[1L]])
    expect_equal(unname(jar[id, tags]), c(sum(legacy), max(legacy)), tolerance = 1e-9, info = id)
    expect_equal(unname(unlist(r[r$id == id, tags])), c(sum(new), max(new)), tolerance = 1e-12, info = id)
  }
})

test_that("information content differs from ProtDCal 4.0 only by its bins (D001)", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- parity_sequences(c(1, 4, 7, 12, 30, 78, 150), seed = 5)
  indices <- c("Mw", "HP", "ISA", "Xi", "Gw(U)", "W(U)")
  groups <- c("PRT", "NPR", "PCR", "UFR")
  invariants <- c("MI3", "SI5", "TI50")
  tags <- parity_tags(indices, "NO", groups, invariants)
  jar <- oracle_idl(list(a = tags), sequences = sequences)$tables$a
  r <- pdc_calculate(sequences, tags)
  m <- as.matrix(r[, -1L])
  rownames(m) <- r$id
  # The same group values with the JAR's bins give the JAR's values.
  ctx <- pdc_context(NULL, list(), list(), list())
  parsed <- pdc_parse_descriptors(tags)
  legacy <- jar
  for (id in names(sequences)) {
    protein <- pdc_as_proteins(sequences[id])[[1L]]
    protein$cache <- new.env(parent = emptyenv())
    for (j in seq_along(tags)) {
      x <- pdc_index_values(protein, parsed$index[[j]], NA, parsed$family[[j]], ctx)
      x <- x[pdc_group_rows(protein, parsed$group[[j]], NA, ctx)]
      n <- length(x)
      mi <- if (n == 0L) NA_real_ else parity_legacy_information(x, parsed$bins[[j]])
      legacy[id, j] <- switch(parsed$invariant[[j]], MI = mi, TI = n * mi, SI = if (n < 2L) NA_real_ else mi / log2(n))
    }
  }
  legacy[is.na(legacy)] <- -9999
  expect_lt(max(abs(legacy - jar) / pmax(1, abs(jar))), 1e-9)
  # The R engine's k bins: a different value wherever the maximum shares the last bin.
  differs <- !(abs(m[rownames(jar), tags] - jar) / pmax(1, abs(jar)) <= 1e-9)
  differs[is.na(m[rownames(jar), tags]) & jar == -9999] <- FALSE
  expect_gt(mean(differs), 0.1)
})

test_that("G and M with zeros differ from ProtDCal 4.0 only as D003 corrects them", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- c(p1 = "AACDRNKLE", p2 = "RNDQEHIKLM", p3 = "ACAGCAGRR")
  # z is 0 for A, C, G and D: groups with and without zeros, and all-zero ranges.
  z <- stats::setNames(rep(1.5, 20), pdc_aa1)
  z[c("A", "C", "G", "D")] <- 0
  z[c("R", "N", "E")] <- c(-2, 3, 0.5)
  groups <- list(head = c(1, 3), all = c(1, 9))
  tags <- c(paste0("z_NO_", rep(c("PRT", "head", "all"), each = 2L), c("_G", "_M")), "z_AC1_PRT_G")
  for (means in list(c(0, 0), c(1, 1), c(2, 2))) {
    settings <- list(geometric_zero = means[1], harmonic_zero = means[2])
    jar <- oracle_idl(list(a = tags), sequences = sequences, properties = list(z = z),
                      groups = lapply(groups, function(g) list(c(g[1L], 0, g[2L], 0))),
                      params = list(geometricMeanOption = means[1], armonicMeanOption = means[2]))$tables$a
    r <- pdc_calculate(sequences, tags, properties = list(z = z), groups = groups, settings = settings)
    m <- as.matrix(r[, -1L])
    rownames(m) <- r$id
    m <- m[rownames(jar), tags]
    values <- lapply(sequences, function(x) unname(z[strsplit(x, "")[[1L]]]))
    zeros <- vapply(rownames(jar), function(id) {
      x <- values[[id]]
      c(any(x == 0), any(x[1:3] == 0), any(x == 0))
    }, logical(3))
    all_zero <- vapply(rownames(jar), function(id) {
      x <- values[[id]]
      c(all(x == 0), all(x[1:3] == 0), all(x == 0))
    }, logical(3))
    for (id in rownames(jar)) {
      for (g in 1:3) {
        gtag <- tags[2L * g - 1L]
        mtag <- tags[2L * g]
        x <- values[[id]][list(seq_along(values[[id]]), 1:3, seq_along(values[[id]]))[[g]]]
        sign_r <- parity_majority_sign(x)
        if (all_zero[g, id]) {
          # Undefined in R; the JAR gives G = 0 and M = -9999.
          expect_true(is.na(m[id, gtag]) && is.na(m[id, mtag]))
          expect_identical(unname(jar[id, c(gtag, mtag)]), c(0, -9999))
        } else if (means[1] == 1 && zeros[g, id]) {
          # Option 1: the JAR gives G = 0 when a value is 0; R skips it, as option 0.
          expect_identical(unname(jar[id, gtag]), 0)
          expect_identical(unname(sign(m[id, gtag])), sign_r)
          expect_equal(unname(m[id, c(gtag, mtag)]),
                       unname(as.matrix(pdc_calculate(sequences[id], c(gtag, mtag), properties = list(z = z), groups = groups)[, -1L]))[1L, ])
          expect_equal(unname(m[id, mtag]), unname(jar[id, mtag]), tolerance = 1e-9)
        } else {
          # G: the JAR's magnitude, with the sign of the majority (D024).
          expect_equal(unname(m[id, c(gtag, mtag)]), unname(c(sign_r * abs(jar[id, gtag]), jar[id, mtag])), tolerance = 1e-9)
        }
      }
    }
    if (means[1] != 1) expect_equal(abs(unname(m[, "z_AC1_PRT_G"])), abs(unname(jar[, "z_AC1_PRT_G"])), tolerance = 1e-9)
  }
})

test_that("ECI and Pt differ from ProtDCal 4.0 only by their residue values (D018)", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- parity_sequences(c(5, 12, 30, 78), seed = 3)
  # The JAR's columns: ECI with GLN and GLU exchanged, Pt of unknown source.
  jar_columns <- list(ECI = pdc_residue_properties$ECI[c(1:5, 7L, 6L, 8:20)],
                      Pt = c(0.78, 0.88, 1.28, 1.41, 0.8, 1, 0.97, 1.64, 0.69, 0.51, 0.59, 0.96, 0.39, 0.58, 1.91, 1.33,
                             1.03, 0.75, 1.05, 0.47))
  for (index in names(jar_columns)) {
    tags <- parity_tags(index, c("NO", "AC1", "GR2", "KH3", "ES"), c("PRT", "PCR", "NCR", "UFR", "GLU"),
                        c("N1", "Ar", "G", "V", "MX", "I50"))
    jar <- oracle_idl(list(a = tags), sequences = sequences)$tables$a
    # The R engine with the JAR's column as a custom property gives the JAR's values...
    custom <- stats::setNames(list(stats::setNames(jar_columns[[index]], pdc_aa1)), paste0(index, "j"))
    r <- pdc_calculate(sequences, sub(paste0("^", index, "_"), paste0(index, "j_"), tags), properties = custom)
    names(r)[-1L] <- tags
    bad <- parity_differences(r, jar)
    m <- as.matrix(r[, -1L])
    rownames(m) <- r$id
    # D028: GR2 differs only where the JAR's neighbours sum to exactly 1; D024: sign of G.
    hit <- vapply(sequences, parity_gr_unit_sum, logical(1), values = custom[[1L]], k = 2L)
    allowed <- (grepl("_GR2_", tags[bad[, 2L]]) & hit[rownames(bad)]) |
      parity_g_sign(tags[bad[, 2L]], m[cbind(rownames(bad), tags[bad[, 2L]])], jar[bad])
    expect_identical(sum(!allowed), 0L, info = index)
    # ...and its built-in column does not.
    expect_gt(nrow(parity_differences(pdc_calculate(sequences, tags), jar)), 0L, label = index)
  }
})

test_that("custom properties, custom groups and settings equal ProtDCal 4.0", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  sequences <- parity_sequences(c(9, 20, 41, 66), seed = 2)
  set.seed(4)
  properties <- list(sp = stats::setNames(round(stats::rnorm(20, sd = 3), 3), pdc_aa1))
  groups <- list(head = c(1, 5), mid = rbind(c(3, 4), c(8, 15)))
  tags <- c(parity_tags("sp", c("NO", "AC2", "GR1", "KH2", "ES"), c("PRT", "head", "mid", "PLR"),
                        c("N1", "N3", "G", "M", "V", "Q1", "I50")),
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
    m <- as.matrix(r[, -1L])
    rownames(m) <- r$id
    bad <- parity_differences(r, jar)
    bad_tags <- tags[bad[, 2L]]
    g_sign <- parity_g_sign(bad_tags, m[cbind(rownames(bad), bad_tags)], jar[bad])
    # D030: on the 9-residue protein the range 8-15 of `mid` ends after the
    # last residue; the JAR ignores it, the R engine keeps positions 8-9.
    d030 <- rownames(bad) == "s9" & grepl("_mid_", bad_tags)
    expect_identical(bad_tags[!g_sign & !d030], character(), info = paste(means, collapse = "/"))
    mid <- grep("_mid_", tags, value = TRUE)
    legacy <- pdc_calculate(sequences["s9"], mid, properties = properties, groups = list(mid = c(3, 4)), settings = settings)
    expect_equal(abs(unlist(legacy[1, -1L])), abs(jar["s9", mid]), tolerance = 1e-9, ignore_attr = TRUE)
    expect_false(isTRUE(all.equal(unlist(r[r$id == "s9", mid]), jar["s9", mid], check.attributes = FALSE)))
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
