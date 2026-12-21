# Contact indices of structures (checkpoint R08 in R_ENGINE_PLAN.md).
# Residues i and j are in contact when |i - j| >= t_cont and their C-alpha
# atoms are at most s_cont apart. The weight of a pair is the product of the
# residue weights (1 for None). Rules recovered from ProtDCal 4.0 are marked
# with their register entry.

pdc_contact_index <- function(protein, index, weight, ctx) {
  d <- pdc_ca_distances(protein)
  n <- nrow(d)
  sep <- abs(row(d) - col(d))
  contact <- sep >= ctx$t_cont & d <= ctx$s_cont & sep > 0L
  contact[is.na(contact)] <- FALSE
  if (identical(weight, "TopDist")) {
    pair <- sep * 1
  } else {
    w <- pdc_weight_values(protein, weight, ctx)[seq_len(n)]
    pair <- outer(w, w)
  }
  weighted <- contact * pair
  total <- sum(contact)
  switch(index,
    wNc = 0.5 * rowSums(weighted),
    # D036: the image formula of the help, without the sequence separation of
    # Plaxco's contact order; the opt-in correction weights each contact by it
    # (wCO(TopDist) already does).
    wCO = rowSums(if (ctx$fix[["D036"]] && !identical(weight, "TopDist")) weighted * sep else weighted) / (n * total),
    wLCO = ifelse(rowSums(contact) > 0, rowSums(weighted) / (n * rowSums(contact)), 0),
    # D052: ProtDCal 4.0 gives no wRWCO values.
    wRWCO = if (ctx$fix[["D052"]]) rowSums(weighted) / n else rep(NA_real_, n),
    wCTP = rowSums(contact * pair^2) / (n * total),
    wCLQ = pdc_cliquishness(contact, pair, triangles_only = !ctx$fix[["D050"]]),
    wFLC = , wNLC = {
      # D051: local contacts are 2 <= |i - j| <= 4 within s_cont; wFLC divides
      # by the weighted contacts with |i - j| >= 2 within s_cont (help: from 1).
      near <- sep >= 2L & d <= ctx$s_cont
      near[is.na(near)] <- FALSE
      local <- near & sep <= 4L
      if (index == "wNLC") 0.5 * rowSums(local * pair) else rowSums(local * pair) / sum(near * pair)
    },
    wR2 = {
      ca <- protein$structure$backbone$CA
      centre <- colSums(ca * w) / sum(w)
      w * colSums((t(ca) - centre)^2) / sum(w)
    })
}

# Weighted clustering coefficient: over the pairs (j, l) of contacts of i,
# sum w_ij w_il w_jl delta_jl / sum w_ij w_il. D050: ProtDCal 4.0 sums the
# denominator over the connected pairs only, which makes the unweighted
# index 1 for every residue with at least one triangle.
pdc_cliquishness <- function(contact, pair, triangles_only) {
  n <- nrow(contact)
  vapply(seq_len(n), function(i) {
    nb <- which(contact[i, ])
    if (length(nb) < 2L) return(0)
    pr <- utils::combn(nb, 2L)
    linked <- contact[cbind(pr[1L, ], pr[2L, ])]
    keep <- if (triangles_only) linked else rep(TRUE, length(linked))
    if (!any(linked)) return(0)
    a <- pair[cbind(i, pr[1L, keep])] * pair[cbind(i, pr[2L, keep])]
    num <- sum((a * pair[cbind(pr[1L, keep], pr[2L, keep])])[linked[keep]])
    den <- sum(a)
    if (den == 0) NA_real_ else num / den
  }, numeric(1))
}
