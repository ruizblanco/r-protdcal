pdc_catalog_version <- "0.2.0"
pdc_registry_cache <- new.env(parent = emptyenv())
pdc_fasta_unavailable_index_group <- data.frame(
  index = "Gw(U)",
  group = c("ALA", "CYS", "GLY", "ILE", "LEU", "MET", "PHE", "PRO", "VAL", "ALR", "UFR"),
  stringsAsFactors = FALSE
)

pdc_catalog_rows <- function(type, category, ids, source, policy = "not_applicable",
                             validation_status = "documented_unverified",
                             limitations = "Not runtime-verified for this exact engine build.") {
  data.frame(
    id = ids, type = type, category = category, source = source,
    validation_status = validation_status, weighting_policy = policy,
    limitations = rep_len(limitations, length(ids)),
    stringsAsFactors = FALSE
  )
}

pdc_registry <- function() {
  if (exists("value", envir = pdc_registry_cache, inherits = FALSE)) {
    return(get("value", envir = pdc_registry_cache, inherits = FALSE))
  }
  rows <- list(
    pdc_catalog_rows("index", "sequence", c("Gw(U)", "Gs(U)", "W(U)",
      "Mw", "HP", "IP", "ECI", "Z1", "Z2", "Z3", "ISA", "Ap", "Pa", "Pb", "Pt"),
      "v4 project help", "sequence_operator"),
    pdc_catalog_rows("index", "sequence", c("Vm", "Anp", "At"),
      "v4.0 JAR runtime: explicitly reported as undefined", "not_available",
      "engine_unavailable", "This JAR logged that the index is not defined in one project run; verify against the exact engine build."),
    pdc_catalog_rows("index", "sequence", c("L1-9", "DHf", "Xi"),
      "v4 example project", "sequence_operator"),
    pdc_catalog_rows("index", "structure", c("DGc(F)", "Gw(F)", "Gs(F)", "W(F)",
      "DGs", "HBd", "DGel", "DGw", "DGLJ", "DGtor", "A", "DA", "DAnp", "lnfd", "Phi", "Psi"),
      "v4 project help", "no_modification_operator"),
    pdc_catalog_rows("index", "topographic_contact", c("wSp", "wR2", "wDHBd", "wNc", "wFLC", "wNLC", "wCO", "wLCO", "wRWCO", "wCTP", "wCLQ", "wPsiH", "wPsiS", "wPsiI", "wPhiH", "wPhiS", "wPhiI"),
      "v4 project help", "unit_contact_syntax_unverified"),
    pdc_catalog_rows("index", "topographic_contact", "wRG", "v4 index help", "unit_contact_syntax_unverified"),
    pdc_catalog_rows("group", "residue", c("ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"),
      "v4 project help and v4.0 JAR matrix execution", validation_status = "engine_characterized_limited",
      limitations = "The tested JAR emitted only N1, N2, and N3 for residue-type groups in the FASTA matrix fixture."),
    pdc_catalog_rows("group", "property", c("RTR", "BSR", "AHR", "ALR", "NPR", "ARM", "PLR", "PCR", "NCR", "UCR", "UFR"),
      "v4 project help and v4.0 JAR matrix execution", validation_status = "engine_characterized_fixture",
      limitations = "All cataloged invariants emitted for tested Mw/FASTA fixture; verify with other indices and engine versions."),
    pdc_catalog_rows("group", "structure", c("SHT", "HEX", "TRN", "RCL", "INT", "SUP"), "v4 project help"),
    pdc_catalog_rows("group", "whole_protein", "PRT", "v4 project help and v4.0 JAR matrix execution",
      validation_status = "engine_characterized_fixture",
      limitations = "All cataloged invariants emitted for tested Mw/FASTA fixture; verify with other indices and engine versions."),
    pdc_catalog_rows("compatibility", "fasta_index_group",
      paste(pdc_fasta_unavailable_index_group$index, pdc_fasta_unavailable_index_group$group, sep = "@"),
      "v4.0 JAR sequence index x FASTA group execution matrix", "not_available",
      "engine_unavailable", "The tested JAR omitted these descriptor columns from native project output."),
    pdc_catalog_rows("invariant", "aggregation", c("N1", "N2", "N3", "Ar", "P2", "P3", "M", "G", "V", "CV", "Q3", "S", "RA", "MN", "K", "Q1", "MX", "DE", "Q2", "I50", "SI", "MI", "TI"), "v4 project help"),
    pdc_catalog_rows("modifier", "none", "NO", "v4 IDL help"),
    pdc_catalog_rows("modifier", "electrotopological", "ES", "v4 example IDL")
  )
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result$catalog_version <- pdc_catalog_version
  result$evidence_jar_sha256 <- ifelse(
    result$validation_status %in% c("engine_unavailable", "engine_characterized_limited", "engine_characterized_fixture"),
    "ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c",
    NA_character_
  )
  assign("value", result, envir = pdc_registry_cache)
  result
}

#' ProtDCal capability catalog
#'
#' Lists identifiers found in the v4 documentation and supplied examples. This
#' preliminary catalog is not exhaustive and does not establish engine support,
#' descriptor correctness, or permission to execute a configuration. Custom
#' groups and properties are not yet modeled.
#'
#' @param type Optional registry type: `index`, `group`, `invariant`, `modifier`, or `compatibility`.
#' @return A data frame of evidence-labeled catalog records.
#' @export
pdc_catalog <- function(type = NULL) {
  if (!is.null(type) && (!is.character(type) || length(type) != 1L ||
      is.na(type) || !type %in% c("index", "group", "invariant", "modifier", "compatibility"))) {
    pdc_abort("`type` must be NULL, index, group, invariant, modifier, or compatibility.",
              class = "protdcal_invalid_argument")
  }
  result <- pdc_registry()
  if (!is.null(type)) result <- result[result$type == type, , drop = FALSE]
  rownames(result) <- NULL
  result
}
