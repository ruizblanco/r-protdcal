# Aggregation operators ("invariants"). pdc_aggregate() takes the values of
# one group (rows, in visiting order) for several columns and returns one row
# per requested invariant; undefined results are NA. Formulas follow ProtDCal
# 4.0 as established on the JAR (ENGINE_DISCREPANCIES.md, NATIVE_CONTRACT.md
# 7, R_ENGINE_PLAN.md findings), except for its confirmed errors.

pdc_signed_cbrt <- function(x) sign(x) * abs(x)^(1 / 3)

# Information content with k bins of width (max - min)/k, closed below; the
# maximum falls in the last bin (D001, corrected: ProtDCal advances the edges
# by repeated addition until the lower edge exceeds the maximum, which gives
# the maximum a bin k + 1 of its own).
pdc_bin_counts <- function(x, k) {
  low <- min(x)
  width <- (max(x) - low) / k
  tabulate(pmin(floor((x - low) / width), k - 1) + 1L, nbins = k)
}

pdc_information <- function(x, k) {
  if (length(x) < 2L) return(NA_real_)
  if (max(x) == min(x)) return(0)
  share <- pdc_bin_counts(x, k)
  share <- share[share > 0] / length(x)
  -sum(share * log2(share))
}

# Geometric mean G and harmonic mean M with zeros (D003, corrected): an empty
# or all-zero group is undefined. Otherwise zeros are left out of the product
# (G) or the sum of reciprocals (M) and, with options 0 and 1, still counted
# in N (option 1 is an alias of option 0, decided); option 2 removes them
# from N. ProtDCal gives G = 0 for an all-zero
# group and, with option 1, for any group with a zero.
# Sign (D024, corrected): G is negative when most of the non-zero values are
# negative (a tie gives a positive G); its magnitude is the geometric mean of
# the absolute values. ProtDCal gives G the sign of the product.
pdc_geometric <- function(x, option) {
  nonzero <- x[x != 0]
  if (!length(nonzero)) return(NA_real_)
  m <- if (option == 2L) length(nonzero) else length(x)
  negative <- sum(nonzero < 0) > sum(nonzero > 0)
  # Roots before the product, as in ProtDCal 4.0, which therefore never overflows.
  (if (negative) -1 else 1) * prod(abs(nonzero)^(1 / m))
}

pdc_harmonic <- function(x, option) {
  nonzero <- x[x != 0]
  if (!length(nonzero)) return(NA_real_)
  (if (option == 2L) length(nonzero) else length(x)) / sum(1 / nonzero)
}

# Order statistic at position [pN + 1/2], rounded half up (D020).
pdc_quartile <- function(sorted, p) {
  n <- nrow(sorted)
  sorted[floor(p * n + 1), ]
}

# Sample skewness G1 and excess kurtosis G2, as published (SI Table SM-8).
# ProtDCal 4.0 divides S by n(n - 2) (D016), sums squared running totals in K
# (D017) and multiplies sizes as 32-bit integers (D027). Here the sizes are
# doubles, so their products cannot overflow (R integers are 32-bit too).
pdc_skewness <- function(x) {
  n <- as.double(nrow(x))
  d <- sweep(x, 2L, colMeans(x))
  v <- colSums(d^2) / (n - 1)
  out <- n * colSums(d^3) / ((n - 1) * (n - 2) * v^1.5)
  out[v == 0 | n < 3L] <- NA_real_
  out
}

pdc_kurtosis <- function(x) {
  n <- as.double(nrow(x))
  d2 <- sweep(x, 2L, colMeans(x))^2
  total <- colSums(d2)
  v <- total / (n - 1)
  out <- (n * (n + 1) * colSums(d2^2) - 3 * total^2 * (n - 1)) / ((n - 1) * (n - 2) * (n - 3) * v^2)
  out[v == 0 | n < 4L] <- NA_real_
  out
}

# x: rows = residues of one group (visiting order), columns = descriptors.
# specs: data frame with columns invariant and bins.
pdc_aggregate <- function(x, specs, ctx) {
  n <- nrow(x)
  out <- matrix(NA_real_, nrow(specs), ncol(x))
  if (n == 0L) return(out)
  # A column with an undefined residue value has undefined invariants.
  undefined <- colSums(!is.finite(x)) > 0L
  x[, undefined] <- 0
  have <- function(id) id %in% specs$invariant
  cache <- list()
  get <- function(id) {
    if (!is.null(cache[[id]])) return(cache[[id]])
    value <- switch(id,
      # Signed sums (D015, decided as in ProtDCal; SI Table SM-6 has |L|).
      N1 = colSums(x),
      N2 = sqrt(colSums(x^2)),
      N3 = pdc_signed_cbrt(colSums(x^3)),
      Ar = colMeans(x),
      P2 = sqrt(colMeans(x^2)),
      P3 = pdc_signed_cbrt(colMeans(x^3)),
      M = apply(x, 2L, pdc_harmonic, option = ctx$harmonic_zero),
      G = apply(x, 2L, pdc_geometric, option = ctx$geometric_zero),
      V = if (n < 2L) rep(NA_real_, ncol(x)) else colSums(sweep(x, 2L, colMeans(x))^2) / (n - 1),
      DE = sqrt(get("V")),
      CV = { ar <- get("Ar"); ifelse(ar == 0, NA_real_, get("DE") / ar) },
      sorted = apply(x, 2L, sort, method = "radix") |> matrix(nrow = n),
      Q1 = pdc_quartile(get("sorted"), 0.25),
      Q2 = pdc_quartile(get("sorted"), 0.5),
      Q3 = pdc_quartile(get("sorted"), 0.75),
      # A group of one residue gives the value itself (D060, decided as in
      # ProtDCal; Q3 - Q1 would give 0).
      I50 = if (n == 1L) x[1L, ] else get("Q3") - get("Q1"),
      MN = get("sorted")[1L, ],
      MX = get("sorted")[n, ],
      RA = get("MX") - get("MN"),
      S = pdc_skewness(x),
      K = pdc_kurtosis(x))
    cache[[id]] <<- value
    value
  }
  for (r in seq_len(nrow(specs))) {
    id <- specs$invariant[[r]]
    if (id %in% c("MI", "SI", "TI")) {
      k <- specs$bins[[r]]
      key <- paste0("MI", k)
      if (is.null(cache[[key]])) cache[[key]] <- apply(x, 2L, pdc_information, k = k)
      mi <- cache[[key]]
      out[r, ] <- switch(id, MI = mi, TI = n * mi, SI = if (n < 2L) NA_real_ else mi / log2(n))
    } else {
      out[r, ] <- get(id)
    }
  }
  out[, undefined] <- NA_real_
  out
}
