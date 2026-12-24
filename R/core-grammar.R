# Catalog and descriptor grammar of the R engine.
#
# A descriptor tag is INDEX_MODIFIER_GROUP_INVARIANT, as in ProtDCal 4.0:
#   INDEX     a built-in or custom residue index; contact indices carry a
#             weight in parentheses, e.g. wNc(HP) or wNc(None)
#   MODIFIER  NO, ES, IB, AC<k>, GR<k>, KH<m>
#   GROUP     a residue type (ALA), a property group (NPR), PRT, a structure
#             group (HEX, SHT, TRN, RCL, INT<p>, SUP<p>) or a custom group
#   INVARIANT N1 ... I50, or MI<k>, SI<k>, TI<k> with k bins

pdc_index_families <- c(
  property = "Residue property (SI Table SM-4 and others)",
  sequence_thermo = "Thermodynamic index of the unfolded (extended) state",
  structure_thermo = "Thermodynamic index of the folded state (needs a structure)",
  topographic = "Topographic index (needs a structure)",
  contact = "Contact or angle index with a residue weight (needs a structure)",
  custom = "User-defined residue property")

pdc_index_descriptions <- c(
  Mw = "Molar weight", HP = "Kyte-Doolittle hydrophobicity", IP = "Isoelectric point",
  ECI = "Electronic charge index", Z1 = "z-scale 1 (hydrophilicity)", Z2 = "z-scale 2 (steric features)",
  Z3 = "z-scale 3 (electronic features)", ISA = "Isotropic surface area", Ap = "Ap (undocumented in the SI)",
  Pa = "Levitt alpha-helix propensity", Pb = "Levitt beta-sheet propensity", Pt = "Levitt beta-turn propensity",
  "L1-9" = "L1-9 (undocumented in the SI)", DHf = "Heat of formation", Xi = "Xi (undocumented in the SI)",
  "Gw(U)" = "Free energy of the first water shell, unfolded state", "Gs(U)" = "Interfacial free energy, unfolded state",
  "W(U)" = "Number of water molecules near the residue, unfolded state",
  "DGc(F)" = "Configurational free energy of folding (residue share of DGconf)", "Gw(F)" = "Free energy of the first water shell, folded state",
  "Gs(F)" = "Interfacial free energy, folded state", "W(F)" = "Number of water molecules near the residue, folded state",
  DGs = "Interfacial free energy change Gs(F) - Gs(U)", HBd = "Number of backbone hydrogen bonds",
  DGel = "Electrostatic free energy contribution", DGw = "Water-shell free energy change",
  DGLJ = "Lennard-Jones contribution", DGtor = "Backbone torsion potential",
  A = "Solvent accessible surface area", DA = "Buried area A(F) - A(U)", DAnp = "Buried non-polar area",
  lnFD = "Logarithm of the folding degree", Phi = "Dihedral angle phi", Psi = "Dihedral angle psi",
  wSp = "Solvent accessibility (surface residue)", wR2 = "Squared radius from the weighted centre",
  wDHBd = "Deficit of backbone hydrogen bonds", wNc = "Number of contacts", wFLC = "Fraction of local contacts",
  wNLC = "Number of local contacts", wCO = "Relative contact order", wLCO = "Local contact order",
  wRWCO = "Residue-wise contact order", wCTP = "Chain topology parameter", wCLQ = "Cliquishness",
  wPsiH = "Helix-like psi angle", wPsiS = "Sheet-like psi angle", wPsiI = "Irregular psi angle",
  wPhiH = "Helix-like phi angle", wPhiS = "Sheet-like phi angle", wPhiI = "Irregular phi angle")

pdc_contact_indices <- c("wSp", "wR2", "wDHBd", "wNc", "wFLC", "wNLC", "wCO", "wLCO", "wRWCO", "wCTP", "wCLQ",
                         "wPsiH", "wPsiS", "wPsiI", "wPhiH", "wPhiS", "wPhiI")

pdc_property_groups <- list(
  RTR = "NDGPS", BSR = "IFTWYV", AHR = "ACQEHLKM", ALR = "AGILMPV", NPR = "AGILMFPWV", ARM = "HFWY",
  PLR = "RNDCQEHKSTY", PCR = "RHK", NCR = "DE", UCR = "NCQSTY", UFR = "GP")

pdc_group_descriptions <- c(
  RTR = "Reverse-turn residues", BSR = "Beta-sheet residues", AHR = "Alpha-helix residues",
  ALR = "Aliphatic residues", NPR = "Non-polar residues", ARM = "Aromatic residues", PLR = "Polar residues",
  PCR = "Positively charged residues", NCR = "Negatively charged residues", UCR = "Uncharged polar residues",
  UFR = "Unfolding residues", PRT = "Whole protein", HEX = "Alpha-helix residues (structure)",
  SHT = "Beta-sheet residues (structure)", TRN = "Turn residues (structure)", RCL = "Random coil residues (structure)",
  INT = "Internal residues (structure; INT<p>, p = surface percentage cutoff)",
  SUP = "Surface residues (structure; SUP<p>, p = surface percentage cutoff)")

pdc_invariant_families <- c(
  N1 = "norm", N2 = "norm", N3 = "norm",
  Ar = "mean", P2 = "mean", P3 = "mean", M = "mean", G = "mean", V = "mean",
  CV = "statistic", Q3 = "statistic", S = "statistic", RA = "statistic", MN = "statistic", K = "statistic",
  Q1 = "statistic", MX = "statistic", DE = "statistic", Q2 = "statistic", I50 = "statistic",
  SI = "information", MI = "information", TI = "information")

pdc_invariant_descriptions <- c(
  N1 = "Sum (Minkowski norm 1)", N2 = "Euclidean norm", N3 = "Minkowski norm 3",
  Ar = "Arithmetic mean", P2 = "Quadratic mean", P3 = "Cubic mean", M = "Harmonic mean", G = "Geometric mean",
  V = "Variance (n - 1)", CV = "Coefficient of variation", Q3 = "Third quartile", S = "Skewness",
  RA = "Range", MN = "Minimum", K = "Kurtosis", Q1 = "First quartile", MX = "Maximum",
  DE = "Standard deviation", Q2 = "Median", I50 = "Interquartile range",
  SI = "Standardized information content (SI<k>, k bins)", MI = "Mean information content (MI<k>, k bins)",
  TI = "Total information content (TI<k>, k bins)")

pdc_modifier_descriptions <- c(
  NO = "No modification", AC = "Autocorrelation at distance k (AC<k>)",
  GR = "Gravitational at distance k (GR<k>)", KH = "Kier-Hall with segments of up to m residues (KH<m>)",
  IB = "Ivanciuc-Balaban", ES = "Electrotopological state")

# Index catalog of the R engine. `structure` says whether the index needs 3D
# coordinates; `weighted` marks contact indices, which take a weight.
pdc_index_catalog <- function() {
  rows <- list(
    data.frame(id = names(pdc_residue_properties), family = "property", stringsAsFactors = FALSE),
    data.frame(id = c("Gw(U)", "Gs(U)", "W(U)"), family = "sequence_thermo", stringsAsFactors = FALSE),
    data.frame(id = c("DGc(F)", "Gw(F)", "Gs(F)", "W(F)", "DGs", "HBd", "DGel", "DGw", "DGLJ", "DGtor"),
               family = "structure_thermo", stringsAsFactors = FALSE),
    data.frame(id = c("A", "DA", "DAnp", "lnFD", "Phi", "Psi"), family = "topographic", stringsAsFactors = FALSE),
    data.frame(id = pdc_contact_indices, family = "contact", stringsAsFactors = FALSE))
  result <- do.call(rbind, rows)
  result$structure <- result$family %in% c("structure_thermo", "topographic", "contact")
  result$weighted <- result$family == "contact"
  result$description <- unname(pdc_index_descriptions[result$id])
  rownames(result) <- NULL
  result
}

pdc_builtin_groups <- function() {
  c(pdc_aa3, names(pdc_property_groups), "PRT", "HEX", "SHT", "TRN", "RCL")
}

pdc_plain_invariants <- c("N1", "N2", "N3", "Ar", "P2", "P3", "M", "G", "V", "CV", "Q3", "S", "RA", "MN", "K",
                          "Q1", "MX", "DE", "Q2", "I50")

# The grammar of the R engine by catalog part: id, family, structure,
# parameter and description of every identifier it calculates.
pdc_grammar_catalog <- function(type = c("index", "modifier", "group", "invariant", "weight")) {
  type <- match.arg(type)
  result <- switch(type,
    weight = {
      ids <- pdc_contact_weights()
      data.frame(id = ids, family = ifelse(ids == "None", "none", ifelse(ids == "TopDist", "pair", "property")),
                 structure = TRUE, parameter = "",
                 description = ifelse(ids == "None", "Unweighted (weight 1)",
                                      ifelse(ids == "TopDist", "Topological distance of the two residues: difference of residue numbers; between chains the shorter of the two chain orders (pair-weighted contact indices only)",
                                             "Product of the property values of the two residues in contact")),
                 stringsAsFactors = FALSE)
    },
    index = {
      index <- pdc_index_catalog()
      data.frame(id = index$id, family = index$family, structure = index$structure, parameter = "",
                 description = index$description, stringsAsFactors = FALSE)
    },
    modifier = data.frame(id = names(pdc_modifier_descriptions), family = "modifier", structure = FALSE,
                          parameter = c("", "k", "k", "m", "", ""),
                          description = unname(pdc_modifier_descriptions), stringsAsFactors = FALSE),
    group = {
      ids <- c(pdc_builtin_groups(), "INT", "SUP")
      family <- ifelse(ids %in% pdc_aa3, "residue", ifelse(ids %in% names(pdc_property_groups), "property",
                       ifelse(ids == "PRT", "protein", "structure")))
      desc <- pdc_group_descriptions[ids]
      desc[ids %in% pdc_aa3] <- paste("Residues of type", ids[ids %in% pdc_aa3])
      data.frame(id = ids, family = family, structure = family == "structure",
                 parameter = ifelse(ids %in% c("INT", "SUP"), "p", ""), description = unname(desc),
                 stringsAsFactors = FALSE)
    },
    invariant = data.frame(id = names(pdc_invariant_families), family = unname(pdc_invariant_families),
                           structure = FALSE,
                           parameter = ifelse(names(pdc_invariant_families) %in% c("MI", "SI", "TI"), "k", ""),
                           description = unname(pdc_invariant_descriptions), stringsAsFactors = FALSE))
  rownames(result) <- NULL
  result
}

pdc_catalog_types <- c("index", "modifier", "group", "invariant", "weight", "compatibility")

# One part of the catalog: the R engine's grammar, the identifiers that only
# the JAR's catalog lists, and per identifier what each engine does with it.
pdc_catalog_part <- function(type) {
  jar <- pdc_registry(type)
  empty <- data.frame(id = character(), family = character(), structure = logical(), parameter = character(),
                      description = character(), stringsAsFactors = FALSE)
  rows <- if (type == "compatibility") empty else pdc_grammar_catalog(type)
  r_ids <- rows$id
  extra <- jar[!jar$id %in% rows$id, , drop = FALSE]
  if (nrow(extra)) {
    combination <- type == "compatibility"
    parts <- strsplit(extra$id, "@", fixed = TRUE)
    rows <- rbind(rows, data.frame(
      id = extra$id, family = if (combination) "combination" else NA_character_,
      structure = if (combination) FALSE else extra$category %in% c("structure", "topographic_contact"),
      parameter = "",
      description = if (combination) {
        vapply(parts, function(p) sprintf("Index %s over group %s", p[[1L]], p[[2L]]), "")
      } else "Listed in the ProtDCal 4 help; calculated by neither engine",
      stringsAsFactors = FALSE))
    # The R engine calculates every index over every group.
    if (combination) r_ids <- extra$id
  }
  m <- match(rows$id, jar$id)
  rows$r <- rows$id %in% r_ids
  rows$jar <- rows$id %in% pdc_jar_usable_ids(type)
  rows$jar_status <- jar$validation_status[m]
  rows$jar_source <- jar$source[m]
  rows$jar_limitations <- jar$limitations[m]
  rows$jar_evidence_sha256 <- jar$evidence_jar_sha256[m]
  cbind(data.frame(type = rep(type, nrow(rows)), stringsAsFactors = FALSE), rows)
}

#' Catalog of identifiers
#'
#' The help page is maintained by hand in man/pdc_calculate.Rd.
#' @export
pdc_catalog <- function(type = NULL) {
  if (!is.null(type) && (!is.character(type) || length(type) != 1L || is.na(type) || !type %in% pdc_catalog_types)) {
    pdc_abort(paste0("`type` must be NULL or one of ", paste(pdc_catalog_types, collapse = ", "), "."),
              class = "protdcal_invalid_argument")
  }
  result <- do.call(rbind, lapply(if (is.null(type)) pdc_catalog_types else type, pdc_catalog_part))
  rownames(result) <- NULL
  attr(result, "version") <- pdc_catalog_version
  result
}

pdc_descriptor_error <- function(tag, message) {
  pdc_abort(sprintf("Descriptor `%s`: %s", tag, message), class = c("protdcal_descriptor_error", "protdcal_parse_error"),
            tag = tag)
}

# The four fields of descriptor tags, as a 4 x n matrix. Used by both
# parsers: tags with spaces or non-ASCII characters, or without four
# nonempty fields, are refused.
pdc_tag_fields <- function(tags) {
  ascii <- grepl("^[!-~]+\\z", tags, perl = TRUE)
  if (!all(ascii)) pdc_descriptor_error(tags[!ascii][[1L]], "it contains spaces or non-ASCII characters.")
  pieces <- strsplit(tags, "_", fixed = TRUE)
  shaped <- lengths(pieces) == 4L & !endsWith(tags, "_") & vapply(pieces, function(p) all(nzchar(p)), logical(1))
  if (!all(shaped)) pdc_descriptor_error(tags[!shaped][[1L]], "it must have the form INDEX_MODIFIER_GROUP_INVARIANT.")
  matrix(as.character(unlist(pieces, use.names = FALSE)), nrow = 4L)
}

# Weights accepted by contact indices: None (= 1) and any residue property.
pdc_contact_weights <- function(custom = character()) {
  c("None", "TopDist", names(pdc_residue_properties), custom)
}

# Indices whose weight applies to residue pairs; only these accept TopDist,
# the sequence separation |i - j| of the pair (as in ProtDCal 4.0).
pdc_pair_weighted_indices <- c("wNc", "wCO", "wLCO", "wRWCO", "wCTP", "wCLQ", "wFLC", "wNLC")

#' Parse descriptor tags for the R engine
#'
#' @param tags Character vector of descriptor tags.
#' @param properties Names of custom residue properties.
#' @param groups Names of custom groups.
#' @return A data frame with one row per tag: index, weight, modifier and its
#'   parameter, group and its parameter, invariant and its bins.
#' @export
pdc_parse_descriptors <- function(tags, properties = character(), groups = character()) {
  if (!is.character(tags) || anyNA(tags) || any(!nzchar(tags))) {
    pdc_abort("`tags` must be a character vector without missing or empty values.",
              class = "protdcal_invalid_argument", argument = "tags")
  }
  catalog <- pdc_index_catalog()
  plain_indices <- c(catalog$id[!catalog$weighted], properties)
  field <- pdc_tag_fields(tags)
  # Each distinct field value is checked once; `first` names a tag for errors.
  each <- function(values, check) {
    unique_values <- unique(values)
    parsed <- lapply(unique_values, function(value) check(value, tags[match(value, values)]))
    parsed[match(values, unique_values)]
  }
  index <- each(field[1L, ], function(value, tag) {
    contact <- regmatches(value, regexec("^(w[A-Za-z0-9]+)\\((.+)\\)\\z", value, perl = TRUE))[[1L]]
    if (length(contact) && contact[[2L]] %in% pdc_contact_indices) {
      if (!contact[[3L]] %in% pdc_contact_weights(properties)) {
        pdc_descriptor_error(tag, sprintf("unknown weight `%s`; use None or a residue property.", contact[[3L]]))
      }
      if (contact[[3L]] == "TopDist" && !contact[[2L]] %in% pdc_pair_weighted_indices) {
        pdc_descriptor_error(tag, sprintf("the weight TopDist applies to residue pairs; `%s` weights single residues.", contact[[2L]]))
      }
      return(c(contact[[2L]], contact[[3L]]))
    }
    if (value %in% pdc_contact_indices) {
      pdc_descriptor_error(tag, sprintf("the contact index `%s` needs a weight, e.g. %s(None) or %s(HP).", value, value, value))
    }
    if (!value %in% plain_indices) pdc_descriptor_error(tag, sprintf("unknown index `%s`.", value))
    c(value, NA_character_)
  })
  modifier <- each(field[2L, ], function(value, tag) {
    found <- regmatches(value, regexec("^(NO|ES|IB|AC|GR|KH)([1-9][0-9]{0,3})?\\z", value, perl = TRUE))[[1L]]
    if (!length(found)) pdc_descriptor_error(tag, sprintf("unknown modifier `%s`.", value))
    needs <- found[[2L]] %in% c("AC", "GR", "KH")
    if (needs != nzchar(found[[3L]])) {
      pdc_descriptor_error(tag, if (needs) sprintf("the modifier %s needs a positive parameter, e.g. %s2.", found[[2L]], found[[2L]])
                                else sprintf("the modifier %s takes no parameter.", found[[2L]]))
    }
    list(found[[2L]], if (needs) as.integer(found[[3L]]) else NA_integer_)
  })
  known_groups <- c(pdc_builtin_groups(), groups)
  group <- each(field[3L, ], function(value, tag) {
    structural <- regmatches(value, regexec("^(INT|SUP)([0-9]+(\\.[0-9]+)?)\\z", value, perl = TRUE))[[1L]]
    if (length(structural)) {
      if (as.numeric(structural[[3L]]) > 100) pdc_descriptor_error(tag, "the surface percentage of INT and SUP must be from 0 to 100.")
      return(list(structural[[2L]], as.numeric(structural[[3L]])))
    }
    if (value %in% c("INT", "SUP")) {
      pdc_descriptor_error(tag, sprintf("the group %s needs a surface percentage, e.g. %s5.", value, value))
    }
    if (!value %in% known_groups) pdc_descriptor_error(tag, sprintf("unknown group `%s`.", value))
    list(value, NA_real_)
  })
  invariant <- each(field[4L, ], function(value, tag) {
    information <- regmatches(value, regexec("^(MI|SI|TI)([1-9][0-9]{0,4})\\z", value, perl = TRUE))[[1L]]
    if (length(information)) return(list(information[[2L]], as.integer(information[[3L]])))
    if (value %in% c("MI", "SI", "TI")) {
      pdc_descriptor_error(tag, sprintf("the invariant %s needs a number of bins, e.g. %s50.", value, value))
    }
    if (!value %in% pdc_plain_invariants) pdc_descriptor_error(tag, sprintf("unknown invariant `%s`.", value))
    list(value, NA_integer_)
  })
  pick <- function(x, i, type) vapply(x, function(v) v[[i]], type)
  result <- data.frame(tag = tags, index = pick(index, 1L, ""), weight = pick(index, 2L, ""),
                       modifier = pick(modifier, 1L, ""), modifier_parameter = pick(modifier, 2L, 0L),
                       group = pick(group, 1L, ""), group_parameter = pick(group, 2L, 0),
                       invariant = pick(invariant, 1L, ""), bins = pick(invariant, 2L, 0L),
                       stringsAsFactors = FALSE)
  family <- catalog$family[match(result$index, catalog$id)]
  family[result$index %in% properties & is.na(family)] <- "custom"
  result$family <- family
  result$structure <- result$family %in% c("structure_thermo", "topographic", "contact") |
    result$group %in% c("HEX", "SHT", "TRN", "RCL", "INT", "SUP")
  # Every index accepts every modifier. ProtDCal 4.0 accepts modifiers on
  # per-residue 3D indices and fails for contact indices (protein lost).
  result$jar <- pdc_jar_accepts(result$tag, properties, groups)
  rownames(result) <- NULL
  result
}
