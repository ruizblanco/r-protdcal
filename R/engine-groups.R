# Residue groups. A group is the vector of residue positions it contains.

pdc_protein_cache <- function(protein, key, compute) {
  cache <- protein$cache
  if (!is.null(cache) && exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache))
  value <- compute()
  if (!is.null(cache)) assign(key, value, envir = cache)
  value
}

# Positions of the residues of a group, in sequence order.
pdc_group_rows <- function(protein, group, parameter, ctx) {
  aa <- protein$residues
  n <- length(aa)
  if (group %in% pdc_aa3) return(which(aa == pdc_aa1[match(group, pdc_aa3)]))
  if (group %in% names(pdc_property_groups)) return(which(aa %in% strsplit(pdc_property_groups[[group]], "")[[1L]]))
  if (group == "PRT") return(seq_len(n))
  if (group %in% names(ctx$groups)) {
    ranges <- ctx$groups[[group]]
    # D030 (open): ProtDCal 4.0 ignores a range that ends after the last
    # residue; the correction keeps its residues up to the end.
    if (!ctx$fix[["D030"]]) ranges <- ranges[ranges[, 2L] <= n, , drop = FALSE]
    rows <- unlist(lapply(seq_len(nrow(ranges)), function(r) seq.int(ranges[r, 1L], ranges[r, 2L])))
    return(as.integer(rows[rows <= n]))
  }
  pdc_structure_group_rows(protein, group, parameter, ctx)
}
