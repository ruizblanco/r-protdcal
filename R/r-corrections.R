# Known errors of ProtDCal 4.0 and what the R engine does about them. IDs
# refer to ENGINE_DISCREPANCIES.md. ProtDCal 4.0 itself, errors included,
# remains available through the JAR wrapper (pdc_run()); the R engine has no
# mode that reproduces the errors.
#
# status "applied": confirmed errors, always corrected by the R engine.
# status "open": the help and ProtDCal 4.0 disagree and the author has not yet
#   decided which is intended. The R engine follows ProtDCal 4.0 by default
#   and each correction can be switched on (`corrections = c(D039 = TRUE)`).
#   When the author decides, the switch is removed and the decided behaviour
#   becomes the only one.

pdc_correction_registry <- data.frame(
  id = c("D018", "D016", "D017", "D027", "D026", "D032", "D033", "D034", "D040", "D044", "D050", "D052",
         "D007", "D028", "D029", "D001", "D003", "D058", "D024", "D030", "D041", "D061", "D036", "D062",
         "D038", "D048", "D057", "D066"),
  subject = c(
    "GLN and GLU values exchanged in IP, Pa, Pb, Z1, Z2, Z3, ECI; Pt of unknown source (Levitt LEVM780103 used)",
    "Skewness S divides by n(n - 2) instead of (n - 1)(n - 2)",
    "Kurtosis K sums squared running totals; depends on the order of residues",
    "Sizes in S and K multiplied as 32-bit integers (overflow above 1,292 residues for K)",
    "-9999 used both as a value and as the code for an undefined result",
    "Structures whose chain is not A: every residue counted twice in PRT, residue and property groups",
    "Structures with a blank chain identifier lose their secondary structure (HEX, SHT, TRN empty)",
    "A residue listed in several HELIX, SHEET or TURN records counts several times in its group",
    "IDL runs: SUP<p> holds the internal residues; INT<p> the superficial ones when no residue is internal",
    "Gc(F) is not calculated (projects refuse it, IDL prints 0)",
    "wCLQ divides by the weights of connected pairs only (unweighted index 0 or 1)",
    "wRWCO is not calculated (sums 0, other invariants -9999)",
    "KH<m> gives 0 for proteins shorter than m (IDL); IB loses proteins of one to three residues",
    "GR leaves x_i undivided when its neighbours at distance k sum to exactly 1",
    "IB counts a zero vicinity sum as 1 and tests zeros on another window than it uses (R: unmodified value, 0)",
    "Information content uses k + 1 bins: the maximum gets a bin of its own (R: k bins, the maximum in the last)",
    "Mean option 1 does not print -9999; G of an all-zero group is 0 (R: G, M undefined for empty and all-zero groups)",
    "Modifiers lose structures with several chains in IDL runs (R: each chain modified separately)",
    "G takes the sign of the product (R: the sign of the majority of the non-zero values)",
    "A custom range that ends after the last residue is ignored instead of truncated",
    "IDL runs: all INT tags share one group and all SUP tags another, whatever their thresholds",
    "dHSG has no effect: W(F), Gw(F) and DGw always use 9.4 A (R: the distance dHSG)",
    "wCO gives no values in project runs (R: the values of IDL runs)",
    "Contacts between chains are ignored (R: allowed, TopDist the shorter of the two chain orders)",
    "The neighbour list drops the first atom of every grid box: accessible areas too large (R: every neighbour)",
    "wDHBd, DGHBd: the bond search stops at the first bond of either kind (R: every bond searched)",
    "DGpack, DGfold, DGscr: torsion constant applied twice, electrostatic term with r_i^2 (R: the indices DGtor and DGel)",
    "DA, DAnp: folded residues exceed the unfolded areas (R: maximum exposure of the isolated model residue)"),
  status = rep("applied", 28),
  stringsAsFactors = FALSE)

pdc_open_corrections <- pdc_correction_registry$id[pdc_correction_registry$status == "open"]

# Entries where the author decided that ProtDCal's behaviour is the intended
# one: the R engine keeps it and only the documentation changes (docs/tables).
pdc_decided_as_engine <- c(D002 = "options field 2 is the geometric and field 3 the harmonic mean option, as the parser reads them",
                           D004 = "residues without a neighbour at distance k keep their value in AC and GR",
                           D005 = "each KH segment contributes the square root of its geometric mean",
                           D006 = "IB has the factor (N - 1)/2: each pair is counted for both residues",
                           D011 = "Ar is the arithmetic and M the harmonic mean",
                           D039 = "DA and DAnp are folded minus unfolded area, never positive; non-polar = C and S atoms, the amide hydrogen is polar",
                           D035 = "irregular torsion class = every angle neither helix nor sheet; weight = product over the two residues of the angle",
                           D015 = "N1 and N3 sum signed values; N3 is the signed cube root",
                           D043 = "water indices: superficial = area (two decimals) above a fixed 5 % of the unfolded area, for residue i and its neighbours",
                           D047 = "lnFD divides by N - 1 - x, as in SI Table SM-3 (x = 2 or 3 there)",
                           D060 = "I50 of a one-residue group is the residue's value",
                           D064 = "wDHBd and DGHBd: the nitrogen of proline (no amide hydrogen) is never an unpaired donor",
                           D065 = "DGHBd = 2.929 (N) and 11.715 (O) kJ/mol per unpaired buried atom (0.7 and 2.8 kcal/mol, Ruiz-Blanco et al. 2014)")

#' Known errors of ProtDCal 4.0 and the corrections of the R engine
#'
#' Lists the errors of ProtDCal 4.0 that the R engine corrects, with the
#' identifiers of the discrepancy register (`ENGINE_DISCREPANCIES.md`).
#' Confirmed errors (status `applied`) are always corrected. For `open`
#' entries the help and ProtDCal 4.0 disagree and the intended definition is
#' still to be decided: the R engine follows ProtDCal 4.0 unless the
#' correction is switched on. ProtDCal 4.0 itself, errors included, is
#' available through the JAR engine.
#'
#' @param corrections Optional named logical vector that switches open
#'   corrections on, by identifier (none is open at present).
#' @return A data frame with one row per error and a column `applied`.
#' @export
pdc_corrections <- function(corrections = NULL) {
  open <- pdc_resolve_corrections(corrections)
  result <- pdc_correction_registry
  result$applied <- result$status == "applied"
  result$applied[match(names(open), result$id)] <- unname(open)
  result
}

# Switches of the open corrections, by ID (FALSE = behaviour of ProtDCal 4.0).
pdc_resolve_corrections <- function(corrections = NULL) {
  applied <- stats::setNames(rep(FALSE, length(pdc_open_corrections)), pdc_open_corrections)
  if (is.null(corrections)) return(applied)
  if (!is.logical(corrections) || anyNA(corrections) || is.null(names(corrections)) || anyDuplicated(names(corrections))) {
    pdc_abort("`corrections` must be a named logical vector of open corrections, by identifier.",
              class = "protdcal_invalid_argument", argument = "corrections")
  }
  fixed <- intersect(names(corrections), pdc_correction_registry$id[pdc_correction_registry$status == "applied"])
  if (length(fixed)) {
    pdc_abort(sprintf("%s %s always corrected by the R engine; the JAR engine gives the values of ProtDCal 4.5 (the same as 4.0).",
                      paste(fixed, collapse = ", "), if (length(fixed) == 1L) "is" else "are"),
              class = "protdcal_invalid_argument", argument = "corrections")
  }
  decided <- intersect(names(corrections), names(pdc_decided_as_engine))
  if (length(decided)) {
    pdc_abort(sprintf("%s: decided by the author as the intended behaviour, which the R engine keeps (%s).",
                      paste(decided, collapse = ", "), paste(pdc_decided_as_engine[decided], collapse = "; ")),
              class = "protdcal_invalid_argument", argument = "corrections")
  }
  unknown <- setdiff(names(corrections), pdc_open_corrections)
  if (length(unknown)) {
    pdc_abort(sprintf("Unknown corrections: %s. Open corrections: %s.", paste(unknown, collapse = ", "),
                      if (length(pdc_open_corrections)) paste(pdc_open_corrections, collapse = ", ") else "none"),
              class = "protdcal_invalid_argument", argument = "corrections")
  }
  applied[names(corrections)] <- corrections
  applied
}
