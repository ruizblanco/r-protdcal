# Known errors of ProtDCal 4.0 and what the R engine does about them. IDs
# refer to ENGINE_DISCREPANCIES.md. ProtDCal 4.0 itself, errors included,
# remains available through the JAR wrapper (pdc_run()); the R engine has no
# mode that reproduces the errors.
#
# status "applied": confirmed errors, always corrected by the R engine.
# status "open": the help and ProtDCal 4.0 disagree and the author has not yet
#   decided which is intended. The R engine follows ProtDCal 4.0 by default
#   and each correction can be switched on (`corrections = c(D005 = TRUE)`).
#   When the author decides, the switch is removed and the decided behaviour
#   becomes the only one.

pdc_correction_registry <- data.frame(
  id = c("D018", "D016", "D017", "D027", "D026", "D032", "D033", "D034", "D040", "D044", "D050", "D052",
         "D001", "D004", "D005", "D006", "D015", "D024", "D030", "D039", "D047", "D036", "D060"),
  subject = c(
    "GLN and GLU values exchanged in IP, Pa, Pb, Z1, Z2, Z3, ECI; Pt of unknown source (Levitt LEVM780103 used)",
    "Skewness S divides by n(n - 2) instead of (n - 1)(n - 2)",
    "Kurtosis K sums squared running totals; depends on the order of residues",
    "Sizes in S and K multiplied as 32-bit integers (overflow above 1,292 residues for K)",
    "-9999 used both as a value and as the code for an undefined result",
    "Structures whose chain is not A: every residue counted twice in PRT, residue and property groups",
    "Structures with a blank chain identifier lose their secondary structure (HEX, SHT, TRN empty)",
    "A residue listed in several HELIX, SHEET or TURN records counts several times in its group",
    "SUP<p> holds the internal residues (the same set as INT<p>)",
    "Gc(F) is not calculated (projects refuse it, IDL prints 0)",
    "wCLQ divides by the weights of connected pairs only (unweighted index 0 or 1)",
    "wRWCO is not calculated (sums 0, other invariants -9999)",
    "Information content uses k + 1 bins (the maximum gets its own bin)",
    "AC and GR keep the unmodified value of residues without a neighbour at distance k",
    "KH: each segment contributes product^(1/(2L)) instead of the square root of the product",
    "IB: factor (N - 1)/2 instead of N - 1",
    "N1 and N3 sum signed values instead of absolute values",
    "Geometric mean of a negative product: signed root instead of undefined",
    "A custom range that ends after the last residue is ignored instead of truncated",
    "DA and DAnp are A - A(unfolded); the help describes A(unfolded) - A",
    "lnFD divides by N - 1 - x; the help gives N - x",
    "wCO ignores the sequence separation of the contact order",
    "I50 of a one-residue group is the value itself; the SI's P75 - P25 gives 0"),
  status = c(rep("applied", 12), rep("open", 11)),
  stringsAsFactors = FALSE)

pdc_open_corrections <- pdc_correction_registry$id[pdc_correction_registry$status == "open"]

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
#'   corrections on, for example `c(D005 = TRUE)`.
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
    pdc_abort("`corrections` must be a named logical vector, for example c(D005 = TRUE).",
              class = "protdcal_invalid_argument", argument = "corrections")
  }
  fixed <- intersect(names(corrections), pdc_correction_registry$id[pdc_correction_registry$status == "applied"])
  if (length(fixed)) {
    pdc_abort(sprintf("%s %s always corrected by the R engine; the JAR engine gives the values of ProtDCal 4.5 (the same as 4.0).",
                      paste(fixed, collapse = ", "), if (length(fixed) == 1L) "is" else "are"),
              class = "protdcal_invalid_argument", argument = "corrections")
  }
  unknown <- setdiff(names(corrections), pdc_open_corrections)
  if (length(unknown)) {
    pdc_abort(sprintf("Unknown corrections: %s. Open corrections: %s.", paste(unknown, collapse = ", "),
                      paste(pdc_open_corrections, collapse = ", ")),
              class = "protdcal_invalid_argument", argument = "corrections")
  }
  applied[names(corrections)] <- corrections
  applied
}
