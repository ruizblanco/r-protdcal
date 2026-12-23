# Contact indices of structures (checkpoint R08 in R_ENGINE_PLAN.md).
# Residues i and j are in contact when their topological distance d_ij is at
# least t_cont and their C-alpha atoms are at most s_cont apart, also when
# they belong to different chains (D062). The weight of a pair is the product
# of the residue weights (1 for None); TopDist weights a pair by d_ij itself.
# Residue-level values are defined so that their sum over the protein gives
# the published formula: a pair counts for both residues, so per-residue sums
# over contacts carry a factor 1/2 (rule of the author). Rules recovered from
# ProtDCal 4.0 are marked with their register entry.

# Topological distance of every pair of residues. Within a chain: the
# difference of the PDB residue numbers, as in ProtDCal 4.0 (D063), so
# missing residues count. Between chains: the shorter of the two chains
# concatenated in either order, each chain spanning its first to its last
# residue number (D062, author's rule): min(d_ij(AB), d_ij(BA)).
pdc_topological_distances <- function(protein) {
  pdc_structure_cache(protein, "topological_distances", function() {
    n <- nrow(protein$structure$backbone$CA)
    num <- as.numeric(protein$structure$residue_number[seq_len(n)])
    chain <- protein$chain[seq_len(n)]
    sep <- abs(outer(num, num, "-"))
    other <- outer(chain, chain, "!=")
    if (any(other)) {
      first <- tapply(num, chain, min)[chain]
      last <- tapply(num, chain, max)[chain]
      ab <- outer(last - num, num - first, "+") + 1
      sep[other] <- pmin(ab, t(ab))[other]
    }
    unname(sep)
  })
}

pdc_contact_index <- function(protein, index, weight, ctx) {
  d <- pdc_ca_distances(protein)
  n <- nrow(d)
  sep <- pdc_topological_distances(protein)
  contact <- sep >= ctx$t_cont & d <= ctx$s_cont & sep > 0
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
    # Weighted contact order, as in ProtDCal (IDL runs): sum over the
    # contacts of i of w_ij, divided by N times the number of ordered contact
    # pairs (2 Nc, the factor 1/2 of a pair counted for both residues). The
    # topological distance enters only as the weight: wCO(TopDist) is
    # Plaxco's relative contact order. ProtDCal gives no values in project
    # runs (D036).
    wCO = rowSums(weighted) / (n * total),
    wLCO = ifelse(rowSums(contact) > 0, rowSums(weighted) / (n * rowSums(contact)), 0),
    # ProtDCal 4.0 gives no wRWCO values (D052).
    wRWCO = rowSums(weighted) / n,
    wCTP = rowSums(contact * pair^2) / (n * total),
    wCLQ = pdc_cliquishness(contact, pair),
    wFLC = , wNLC = {
      # D051: local contacts are 2 <= |i - j| <= 4 within s_cont; wFLC divides
      # by the weighted contacts with |i - j| >= 2 within s_cont (help: from 1).
      near <- sep >= pdc_constant("contacts", "local_min") & d <= ctx$s_cont
      near[is.na(near)] <- FALSE
      local <- near & sep <= pdc_constant("contacts", "local_max")
      if (index == "wNLC") 0.5 * rowSums(local * pair) else rowSums(local * pair) / sum(near * pair)
    },
    wR2 = {
      ca <- protein$structure$backbone$CA
      centre <- colSums(ca * w) / sum(w)
      w * colSums((t(ca) - centre)^2) / sum(w)
    })
}

# Weighted clustering coefficient: over the pairs (j, l) of contacts of i,
# sum w_ij w_il w_jl delta_jl / sum w_ij w_il. ProtDCal 4.0 sums the
# denominator over the connected pairs only, which makes the unweighted index
# 1 for every residue with at least one triangle (D050).
pdc_cliquishness <- function(contact, pair) {
  n <- nrow(contact)
  vapply(seq_len(n), function(i) {
    nb <- which(contact[i, ])
    if (length(nb) < 2L) return(0)
    pr <- utils::combn(nb, 2L)
    linked <- contact[cbind(pr[1L, ], pr[2L, ])]
    if (!any(linked)) return(0)
    a <- pair[cbind(i, pr[1L, ])] * pair[cbind(i, pr[2L, ])]
    num <- sum((a * pair[cbind(pr[1L, ], pr[2L, ])])[linked])
    den <- sum(a)
    if (den == 0) NA_real_ else num / den
  }, numeric(1))
}
