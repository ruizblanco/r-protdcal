# Modification operators ("Windex"). Each takes a residue x column matrix and
# returns a matrix of the same shape. Formulas are those of ProtDCal 4.0 as
# established on the JAR (NATIVE_CONTRACT.md 7.3 and the R engine probes in
# R_ENGINE_PLAN.md) and documented in docs/tables/sm10-modifiers.Rmd.
# Rule decided by the author: an operator that cannot be applied to a residue
# (no vicinity, too short a chain, a zero denominator) returns the residue's
# unmodified value (D004, D007, D028, D029). Modifiers act on each chain
# separately: N is the length of the chain, and residues of different chains
# are never neighbours (D058; pdc_chain_runs()).
#
# Loops follow the natural order of the per-residue formulas, so that sums are
# accumulated in the same order as in ProtDCal 4.0 where it is known, and the
# values stay comparable with the JAR to the last bits.

# Rows of each chain: runs of consecutive residues with the same chain label
# (one run for a sequence).
pdc_chain_runs <- function(chain) {
  if (!length(chain)) return(list())
  run <- cumsum(c(TRUE, chain[-1L] != chain[-length(chain)]))
  unname(split(seq_along(chain), run))
}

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
# without a neighbour at distance k keeps x_i (D004, as in ProtDCal). ProtDCal
# detects "no neighbour" in GR by comparing the product with x_i, so it also
# leaves x_i undivided when the neighbours sum to exactly 1 (D028, corrected).
pdc_mod_autocorrelation <- function(x, k, gravitational, ctx) {
  before <- pdc_shift_rows(x, -k)
  after <- pdc_shift_rows(x, k)
  none <- is.na(before) & is.na(after)
  total <- ifelse(is.na(before), 0, before) + ifelse(is.na(after), 0, after)
  out <- x * total
  if (gravitational) out <- out / (k * nrow(x))
  out[none] <- x[none]
  out
}

# KH<m>: every segment of L = 1..m consecutive residues that contains residue
# i contributes |product of its non-zero values|^(1/(2L)), the square root of
# their geometric mean (D005, as in ProtDCal); a segment of zeros contributes
# 0. A chain shorter than m keeps its unmodified values (D007; ProtDCal does
# this in projects and gives 0 in IDL runs).
# Contributions are added per residue by increasing L, then by increasing start.
pdc_mod_kier_hall <- function(x, m, ctx) {
  n <- nrow(x)
  if (m > n) return(x)
  contributions <- vector("list", m)
  product <- NULL
  nonzero <- NULL
  for (L in seq_len(m)) {
    starts <- seq_len(n - L + 1L)
    last <- x[starts + L - 1L, , drop = FALSE]
    factor <- ifelse(last == 0, 1, last)
    product <- if (L == 1L) factor else product[starts, , drop = FALSE] * factor
    nonzero <- if (L == 1L) last != 0 else nonzero[starts, , drop = FALSE] | last != 0
    # exp(log()/2L) reproduces the last bits of ProtDCal 4.0 more often than ^.
    contribution <- exp(log(abs(product)) / (2 * L))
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
# |x| over residue i and its neighbours. The factor is half of SM-10's because
# each adjacent pair enters the values of both residues: summed over the chain
# the values give SM-10's index (D006, as in ProtDCal).
# The formula cannot be applied to a residue without neighbours (a chain of
# one) or when one of its sums S is 0; the residue then keeps x_i (which is 0
# in the second case, since every such S contains x_i). ProtDCal counts a zero
# S as 1, tests zeros on a wider window, and fails on chains of one to three
# residues (D029, D007, corrected).
pdc_mod_ivanciuc_balaban <- function(x, ctx) {
  n <- nrow(x)
  if (n == 1L) return(x)
  a <- abs(x)
  before <- pdc_shift_rows(a, -1L)
  after <- pdc_shift_rows(a, 1L)
  s <- a + ifelse(is.na(before), 0, before) + ifelse(is.na(after), 0, after)
  s_before <- pdc_shift_rows(s, -1L)
  s_after <- pdc_shift_rows(s, 1L)
  zero <- s == 0 | (!is.na(s_before) & s_before == 0) | (!is.na(s_after) & s_after == 0)
  term <- function(other) ifelse(is.na(other), 0, (s * other)^(-1 / 2))
  out <- (n - 1) / 2 * (term(s_before) + term(s_after))
  out[zero] <- x[zero]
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
