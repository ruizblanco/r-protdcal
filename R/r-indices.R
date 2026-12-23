# Residue-level values of sequence indices. Structure indices are added by
# R/r-structure.R through pdc_structure_index().

# Table of one residue property (named by one-letter code). The built-in
# tables have GLN and GLU in place (D018; see data-raw/residue-tables.R).
pdc_property_table <- function(name, ctx) {
  values <- if (name %in% names(pdc_residue_properties)) {
    pdc_residue_properties[[name]]
  } else if (name %in% names(pdc_tae_properties)) {
    pdc_tae_properties[[name]]
  } else if (name %in% names(ctx$properties)) {
    ctx$properties[[name]]
  } else {
    pdc_abort(sprintf("Unknown residue property `%s`.", name), class = "protdcal_descriptor_error")
  }
  stats::setNames(as.double(values), pdc_aa1)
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
  -pdc_constant("thermodynamics", "RT") * log_ratio
}

# Gs(U) = HP A^U with the unfolded areas of the R engine (D066), by residue
# type and position in the chain; ProtDCal uses its own areas (constants
# file, legacy/area_unfolded).
pdc_sequence_thermo <- function(protein, index) {
  aa <- protein$residues
  water <- unname(pdc_constant("water", "count")[aa])
  width <- pdc_constant("water", "unfolded_window")
  switch(index,
    "W(U)" = pdc_window_sum(water, protein$chain, width),
    "Gw(U)" = pdc_water_free_energy(pdc_window_sum(water, protein$chain, width), water),
    "Gs(U)" = unname(stats::setNames(pdc_residue_properties$HP, pdc_aa1)[aa]) * pdc_residue_unfolded(protein))
}

# Values of one (index, weight) column for one protein.
pdc_index_values <- function(protein, index, weight, family, ctx) {
  switch(family,
    property = , tae = , custom = unname(pdc_property_table(index, ctx)[protein$residues]),
    sequence_thermo = pdc_sequence_thermo(protein, index),
    pdc_structure_index(protein, index, weight, ctx))
}
