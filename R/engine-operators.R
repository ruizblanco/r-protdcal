# Aggregation operators ("invariants"). pdc_aggregate() takes the values of
# one group (rows, in visiting order) for several columns and returns one row
# per requested invariant. Undefined results are NA here; legacy output turns
# them into -9999 later. Formulas of ProtDCal 4.0 were established on the JAR
# (ENGINE_DISCREPANCIES.md, NATIVE_CONTRACT.md 7, R_ENGINE_PLAN.md findings).

pdc_signed_cbrt <- function(x) sign(x) * abs(x)^(1 / 3)

# Products of sizes as ProtDCal 4.0 computes them: 32-bit integers that wrap
# around (D027), unless corrected.
pdc_size_product <- function(..., ctx) {
  factors <- c(...)
  if (ctx$fix[["D027"]]) return(prod(factors))
  Reduce(function(a, b) (a * b + 2^31) %% 2^32 - 2^31, factors)
}

# Information content with k bins. Legacy (D001): the bin edges advance by
# repeated addition of the width while the lower edge does not exceed the
# maximum, so the maximum normally gets a bin of its own.
pdc_bin_counts <- function(x, k, ctx) {
  low <- min(x)
  high <- max(x)
  width <- abs(high - low) / k
  if (ctx$fix[["D001"]]) {
    return(tabulate(pmin(floor((x - low) / width), k - 1) + 1L, nbins = k))
  }
  edges <- low
  edge <- low
  limit <- k + 3L
  while (edge <= high) {
    edge <- edge + width
    edges <- c(edges, edge)
    if (length(edges) > limit + 1L) break
  }
  tabulate(findInterval(x, edges), nbins = length(edges) - 1L)
}

pdc_information <- function(x, k, ctx) {
  if (length(x) < 2L) return(NA_real_)
  if (max(x) == min(x)) return(0)
  share <- pdc_bin_counts(x, k, ctx)
  share <- share[share > 0] / length(x)
  -sum(share * log2(share))
}

pdc_geometric <- function(x, option, ctx) {
  n <- length(x)
  nonzero <- x[x != 0]
  if (!length(nonzero)) return(0)
  if (option == 1L && length(nonzero) < n) return(0)
  m <- if (option == 2L) length(nonzero) else n
  negative <- sum(nonzero < 0) %% 2 == 1
  if (ctx$fix[["D024"]] && negative && m %% 2 == 0) return(NA_real_)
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

pdc_skewness <- function(x, ctx) {
  n <- nrow(x)
  d <- sweep(x, 2L, colMeans(x))
  v <- colSums(d^2) / (n - 1)
  denominator <- if (ctx$fix[["D016"]]) (n - 1) * (n - 2) else pdc_size_product(n, n - 2, ctx = ctx)
  out <- n * colSums(d^3) / (denominator * v^1.5)
  out[v == 0 | n < 3L] <- NA_real_
  out
}

pdc_kurtosis <- function(x, ctx) {
  n <- nrow(x)
  d2 <- sweep(x, 2L, colMeans(x))^2
  total <- colSums(d2)
  v <- total / (n - 1)
  # D017: ProtDCal 4.0 adds the square of the running total of squares.
  fourth <- if (ctx$fix[["D017"]]) colSums(d2^2) else colSums(matrix(apply(d2, 2L, cumsum), nrow = n)^2)
  numerator <- pdc_size_product(n, n + 1, ctx = ctx) * fourth - 3 * total^2 * (n - 1)
  out <- numerator / (pdc_size_product(n - 1, n - 2, n - 3, ctx = ctx) * v^2)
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
  absolute <- ctx$fix[["D015"]]
  cache <- list()
  get <- function(id) {
    if (!is.null(cache[[id]])) return(cache[[id]])
    value <- switch(id,
      N1 = colSums(if (absolute) abs(x) else x),
      N2 = sqrt(colSums(x^2)),
      N3 = pdc_signed_cbrt(colSums(if (absolute) abs(x)^3 else x^3)),
      Ar = colMeans(x),
      P2 = sqrt(colMeans(x^2)),
      P3 = pdc_signed_cbrt(colMeans(x^3)),
      M = apply(x, 2L, pdc_harmonic, option = ctx$harmonic_zero),
      G = apply(x, 2L, pdc_geometric, option = ctx$geometric_zero, ctx = ctx),
      V = if (n < 2L) rep(NA_real_, ncol(x)) else colSums(sweep(x, 2L, colMeans(x))^2) / (n - 1),
      DE = sqrt(get("V")),
      CV = { ar <- get("Ar"); ifelse(ar == 0, NA_real_, get("DE") / ar) },
      sorted = apply(x, 2L, sort, method = "radix") |> matrix(nrow = n),
      Q1 = pdc_quartile(get("sorted"), 0.25),
      Q2 = pdc_quartile(get("sorted"), 0.5),
      Q3 = pdc_quartile(get("sorted"), 0.75),
      # ProtDCal 4.0 gives the value itself for a group of one residue.
      I50 = if (n == 1L) x[1L, ] else get("Q3") - get("Q1"),
      MN = get("sorted")[1L, ],
      MX = get("sorted")[n, ],
      RA = get("MX") - get("MN"),
      S = pdc_skewness(x, ctx),
      K = pdc_kurtosis(x, ctx))
    cache[[id]] <<- value
    value
  }
  for (r in seq_len(nrow(specs))) {
    id <- specs$invariant[[r]]
    if (id %in% c("MI", "SI", "TI")) {
      k <- specs$bins[[r]]
      key <- paste0("MI", k)
      if (is.null(cache[[key]])) cache[[key]] <- apply(x, 2L, pdc_information, k = k, ctx = ctx)
      mi <- cache[[key]]
      out[r, ] <- switch(id, MI = mi, TI = n * mi, SI = if (n < 2L) NA_real_ else mi / log2(n))
    } else {
      out[r, ] <- get(id)
    }
  }
  out[, undefined] <- NA_real_
  out
}
