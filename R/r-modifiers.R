# Modification operators ("Windex"). Each takes a residue x column matrix and
# returns a matrix of the same shape. Formulas are those of ProtDCal 4.0 as
# established on the JAR (NATIVE_CONTRACT.md 7.3 and the R engine probes in
# R_ENGINE_PLAN.md); opt-in corrections give the published variants.
#
# Loops follow the natural order of the per-residue formulas, so that sums are
# accumulated in the same order as in ProtDCal 4.0 where it is known. The last
# bits decide information-content bins when a bin edge meets the maximum (D001).

pdc_shift_rows <- function(x, d) {
  # Row i of the result is row i + d of x, or NA outside the matrix.
  n <- nrow(x)
  out <- matrix(NA_real_, n, ncol(x))
  if (abs(d) < n) {
    i <- seq_len(n)
    ok <- i + d >= 1L & i + d <= n
    out[ok, ] <- x[i[ok] + d, , drop = FALSE]
  }
  out
}

# AC<k>: x_i (x_{i-k} + x_{i+k}); GR<k>: the same divided by k N. A residue
# without a neighbour at distance k keeps x_i (D004: 0 when corrected).
pdc_mod_autocorrelation <- function(x, k, gravitational, ctx) {
  before <- pdc_shift_rows(x, -k)
  after <- pdc_shift_rows(x, k)
  none <- is.na(before) & is.na(after)
  total <- ifelse(is.na(before), 0, before) + ifelse(is.na(after), 0, after)
  out <- x * total
  if (ctx$fix[["D004"]]) {
    if (gravitational) out <- out / (k * nrow(x))
    return(out)
  }
  # ProtDCal 4.0 detects "no neighbour" by comparing the product with x_i, so
  # GR also leaves x_i undivided whenever the neighbours sum to exactly 1.
  unchanged <- none | out == x
  if (gravitational) out <- out / (k * nrow(x))
  out[unchanged] <- x[unchanged]
  out
}

# KH<m>: every segment of L = 1..m consecutive residues that contains residue
# i contributes |product of its non-zero values|^(1/(2L)); a segment of zeros
# contributes 0. D005 (published): sqrt(|product|), zeros included.
# Contributions are added per residue by increasing L, then by increasing start.
pdc_mod_kier_hall <- function(x, m, ctx) {
  n <- nrow(x)
  m <- min(m, n)
  published <- ctx$fix[["D005"]]
  contributions <- vector("list", m)
  product <- NULL
  nonzero <- NULL
  for (L in seq_len(m)) {
    starts <- seq_len(n - L + 1L)
    last <- x[starts + L - 1L, , drop = FALSE]
    factor <- if (published) last else ifelse(last == 0, 1, last)
    product <- if (L == 1L) factor else product[starts, , drop = FALSE] * factor
    nonzero <- if (L == 1L) last != 0 else nonzero[starts, , drop = FALSE] | last != 0
    # exp(log()/2L) reproduces the last bits of ProtDCal 4.0 more often than ^.
    contribution <- if (published) sqrt(abs(product)) else exp(log(abs(product)) / (2 * L))
    contribution[!nonzero] <- 0
    contributions[[L]] <- contribution
  }
  out <- matrix(0, n, ncol(x))
  i <- seq_len(n)
  for (L in seq_len(m)) {
    for (back in (L - 1L):0) {
      start <- i - back
      ok <- start >= 1L & start + L - 1L <= n
      out[ok, ] <- out[ok, , drop = FALSE] + contributions[[L]][start[ok], , drop = FALSE]
    }
  }
  out
}

# IB: (N - 1)/2 sum over adjacent j of (S_i S_j)^(-1/2), with S_i the sum of
# |x| over residue i and its neighbours. D006 (SM-10): factor N - 1.
# S = 0 (a residue and its neighbours all 0) makes the formula undefined.
# ProtDCal 4.0 counts such an S as 1 next to a non-zero S and gives 0 inside
# longer zero stretches, not symmetrically (D029). Here a residue gets 0 when
# S is 0 on it and on all its neighbours, and S = 0 counts as 1 otherwise.
pdc_mod_ivanciuc_balaban <- function(x, ctx) {
  n <- nrow(x)
  a <- abs(x)
  before <- pdc_shift_rows(a, -1L)
  after <- pdc_shift_rows(a, 1L)
  s <- a + ifelse(is.na(before), 0, before) + ifelse(is.na(after), 0, after)
  s_before <- pdc_shift_rows(s, -1L)
  s_after <- pdc_shift_rows(s, 1L)
  isolated <- s == 0 & (is.na(s_before) | s_before == 0) & (is.na(s_after) | s_after == 0)
  one <- function(v) ifelse(v == 0, 1, v)
  term <- function(other) ifelse(is.na(other), 0, (one(s) * one(other))^(-1 / 2))
  factor <- if (ctx$fix[["D006"]]) n - 1 else (n - 1) / 2
  out <- factor * (term(s_before) + term(s_after))
  out[isolated] <- 0
  out
}

# ES: x_i + sum over j of (x_i - x_j) / (|i - j| + 1)^2, summed over
# increasing j.
pdc_mod_electrotopological <- function(x) {
  n <- nrow(x)
  total <- matrix(0, n, ncol(x))
  i <- seq_len(n)
  for (j in i) {
    weight <- (abs(i - j) + 1)^2
    total <- total + (x - matrix(x[j, ], n, ncol(x), byrow = TRUE)) / weight
  }
  x + total
}

pdc_apply_modifier <- function(x, modifier, parameter, ctx) {
  switch(modifier,
    NO = x,
    AC = pdc_mod_autocorrelation(x, parameter, FALSE, ctx),
    GR = pdc_mod_autocorrelation(x, parameter, TRUE, ctx),
    KH = pdc_mod_kier_hall(x, parameter, ctx),
    IB = pdc_mod_ivanciuc_balaban(x, ctx),
    ES = pdc_mod_electrotopological(x))
}
