# Residue groups. A group is the vector of residue positions it contains, in
# the order in which ProtDCal 4.0 visits them when legacy order matters (only
# the legacy kurtosis, D017, depends on it).

# Fixed order of residue types in the built-in groups of ProtDCal 4.0
# (ENGINE_DISCREPANCIES.md D017). PCR, NCR and UFR were inferred in the R
# engine work (R_ENGINE_PLAN.md, findings log).
pdc_visit_types <- c(PRT = "ARNDCQEGHILKMFPSTWYV", AHR = "ALMCQKHE", BSR = "IVFWTY", RTR = "PNGSD",
                     UCR = "NCSTYQ", ARM = "FWYH", ALR = "PIAVLMG", NPR = "PIAVLFWMG", PLR = "NCSTYQKHRDE",
                     PCR = "KHR", NCR = "DE", UFR = "PG")

# java.lang.String.hashCode() of ASCII keys, as a non-negative double after
# masking the sign bit (hash & 0x7FFFFFFF).
pdc_java_hash <- function(key) {
  h <- 0
  for (code in utf8ToInt(key)) h <- (h * 31 + code) %% 4294967296
  h %% 2147483648
}

# Iteration order of a java.util.Hashtable (initial capacity 11, load factor
# 0.75, growth to 2n + 1) filled with the keys "", "A0", "R1", ... (residue
# letter + position from 0). Returns 1-based residue positions.
pdc_hashtable_order <- function(letters) {
  keys <- c("", paste0(letters, seq_along(letters) - 1L))
  hashes <- vapply(keys, pdc_java_hash, numeric(1), USE.NAMES = FALSE)
  size <- 11
  slots <- vector("list", size)
  count <- 0L
  put <- function(i) {
    slot <- hashes[[i]] %% size + 1
    slots[[slot]] <<- c(i, slots[[slot]])
  }
  for (i in seq_along(keys)) {
    if (count >= floor(size * 0.75)) {
      old <- slots
      size <- 2 * size + 1
      slots <- vector("list", size)
      for (slot in rev(seq_along(old))) for (j in old[[slot]]) put(j)
    }
    put(i)
    count <- count + 1L
  }
  order <- unlist(rev(slots)) - 1L
  order[order > 0L]
}

pdc_protein_cache <- function(protein, key, compute) {
  cache <- protein$cache
  if (!is.null(cache) && exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache))
  value <- compute()
  if (!is.null(cache)) assign(key, value, envir = cache)
  value
}

# Positions of the group, optionally in the visiting order of ProtDCal 4.0.
pdc_group_rows <- function(protein, group, parameter, ctx, legacy_order) {
  aa <- protein$residues
  n <- length(aa)
  if (group %in% pdc_aa3) {
    types <- pdc_aa1[match(group, pdc_aa3)]
  } else if (group %in% names(pdc_property_groups)) {
    types <- strsplit(pdc_visit_types[[group]], "", fixed = TRUE)[[1L]]
  } else if (group == "PRT") {
    types <- pdc_aa1
  } else if (group %in% names(ctx$groups)) {
    ranges <- ctx$groups[[group]]
    # D030: ProtDCal 4.0 ignores a range that ends after the last residue;
    # the opt-in correction keeps its residues up to the end.
    if (!ctx$fix[["D030"]]) ranges <- ranges[ranges[, 2L] <= n, , drop = FALSE]
    rows <- unlist(lapply(seq_len(nrow(ranges)), function(r) seq.int(ranges[r, 1L], ranges[r, 2L])))
    return(as.integer(rows[rows <= n]))
  } else {
    return(pdc_structure_group_rows(protein, group, parameter, ctx))
  }
  if (!legacy_order) return(which(aa %in% types))
  first <- pdc_protein_cache(protein, "hashtable_order", function() pdc_hashtable_order(aa))
  first <- first[aa[first] %in% types]
  first[order(match(aa[first], types))]
}

# D032: ProtDCal 4.0 lists every residue twice when the chain of a structure
# is not A (or blank); indices are then calculated on the repeated residue
# list (windows run across the junction) and PRT, residue and property groups
# contain both copies. Secondary-structure groups refer to the first copy.
pdc_chain_doubled <- function(protein, ctx) {
  !is.null(protein$structure) && !ctx$fix[["D032"]] && !protein$chain[[1L]] %in% c("A", " ", "")
}

pdc_double_protein <- function(protein) {
  n <- length(protein$residues)
  protein$residues <- c(protein$residues, protein$residues)
  protein$chain <- c(protein$chain, protein$chain)
  protein$structure$residue_count <- n
  protein
}
