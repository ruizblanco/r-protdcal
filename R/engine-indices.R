# Residue-level values of sequence indices. Structure indices are added by
# R/engine-structure.R through pdc_structure_index().

# Properties in which ProtDCal 4.0 has the GLN and GLU values exchanged (D018).
pdc_gln_glu_exchanged <- c("IP", "Pa", "Pb", "Z1", "Z2", "Z3")

# Table of one residue property (named by one-letter code) under the
# corrections in force.
pdc_property_table <- function(name, ctx) {
  values <- if (name %in% names(pdc_legacy_properties)) {
    pdc_legacy_properties[[name]]
  } else if (name %in% names(pdc_tae_properties)) {
    pdc_tae_properties[[name]]
  } else if (name %in% names(ctx$properties)) {
    ctx$properties[[name]]
  } else {
    pdc_abort(sprintf("Unknown residue property `%s`.", name), class = "protdcal_descriptor_error")
  }
  values <- stats::setNames(as.double(values), pdc_aa1)
  if (ctx$fix[["D018"]] && name %in% pdc_gln_glu_exchanged) values[c("Q", "E")] <- values[c("E", "Q")]
  values
}

# Sum of x over the window i - width ... i + width, inside each chain.
pdc_window_sum <- function(x, chain, width) {
  n <- length(x)
  out <- numeric(n)
  for (shift in -width:width) {
    j <- seq_len(n) + shift
    ok <- j >= 1L & j <= n
    ok[ok] <- chain[j[ok]] == chain[ok]
    out[ok] <- out[ok] + x[j[ok]]
  }
  out
}

# -RT ln(W! / (W - N)!) per residue, as the sum of ln k for k = W - N + 1 ...
# W in increasing order: this reproduces ProtDCal 4.0 to the last bit. 0 when
# the residue binds no water or has fewer than N waters around it.
pdc_water_free_energy <- function(w, n) {
  log_ratio <- vapply(seq_along(w), function(i) {
    if (n[[i]] == 0 || w[[i]] < n[[i]]) return(0)
    total <- 0
    for (k in seq.int(w[[i]] - n[[i]] + 1, w[[i]])) total <- total + log(k)
    total
  }, numeric(1))
  -pdc_rt * log_ratio
}

pdc_sequence_thermo <- function(protein, index) {
  aa <- protein$residues
  water <- stats::setNames(pdc_water_count, pdc_aa1)[aa]
  switch(index,
    "W(U)" = pdc_window_sum(unname(water), protein$chain, 2L),
    "Gw(U)" = pdc_water_free_energy(pdc_window_sum(unname(water), protein$chain, 2L), unname(water)),
    "Gs(U)" = unname(stats::setNames(pdc_gs_unfolded, pdc_aa1)[aa]))
}

# Values of one (index, weight) column for one protein.
pdc_index_values <- function(protein, index, weight, family, ctx) {
  switch(family,
    property = , tae = , custom = unname(pdc_property_table(index, ctx)[protein$residues]),
    sequence_thermo = pdc_sequence_thermo(protein, index),
    pdc_structure_index(protein, index, weight, ctx))
}
