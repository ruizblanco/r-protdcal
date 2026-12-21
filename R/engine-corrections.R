# Known errors of ProtDCal 4.0 and how each calculation mode treats them.
# IDs refer to ENGINE_DISCREPANCIES.md. `corrected` is the default of
# mode = "corrected"; legacy mode starts with every correction off.
# "pending" entries keep the 4.0 behavior in both modes until the author
# decides; they can be switched on one by one.

pdc_correction_registry <- data.frame(
  id = c("D018", "D016", "D017", "D027", "D026", "D032", "D033", "D034", "D040", "D044", "D050", "D052",
         "D001", "D004", "D005", "D006", "D015", "D024", "D030", "D039", "D047", "D036"),
  subject = c(
    "GLN and GLU values exchanged in IP, Pa, Pb, Z1, Z2, Z3",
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
    "wCO ignores the sequence separation of the contact order"),
  corrected = c(rep(TRUE, 12), rep(FALSE, 10)),
  status = c(rep("confirmed", 12), rep("pending", 10)),
  stringsAsFactors = FALSE)

#' Known errors of ProtDCal 4.0 and the corrections of the R engine
#'
#' Lists the errors of the original engine that the R engine can correct, with
#' the identifiers of the discrepancy register (`ENGINE_DISCREPANCIES.md`).
#' `mode = "corrected"` applies the confirmed corrections; `mode = "legacy"`
#' applies none, to reproduce ProtDCal 4.0. Pending entries keep the original
#' behavior in both modes until the author of ProtDCal decides; each can be
#' switched on with the `corrections` argument of [pdc_calculate()].
#'
#' @param mode `"corrected"` or `"legacy"`.
#' @param corrections Optional named logical vector that switches single
#'   corrections on or off, for example `c(D005 = TRUE)`.
#' @return A data frame with one row per correction and a column `applied`.
#' @export
pdc_corrections <- function(mode = "corrected", corrections = NULL) {
  applied <- pdc_resolve_corrections(mode, corrections)
  result <- pdc_correction_registry
  result$applied <- unname(applied[result$id])
  result
}

pdc_resolve_mode <- function(mode) {
  if (!is.character(mode) || length(mode) != 1L || is.na(mode) || !mode %in% c("corrected", "legacy")) {
    pdc_abort("`mode` must be \"corrected\" or \"legacy\".", class = "protdcal_invalid_argument", argument = "mode")
  }
  mode
}

pdc_resolve_corrections <- function(mode, corrections = NULL) {
  mode <- pdc_resolve_mode(mode)
  ids <- pdc_correction_registry$id
  applied <- stats::setNames(if (mode == "corrected") pdc_correction_registry$corrected else rep(FALSE, length(ids)), ids)
  if (!is.null(corrections)) {
    if (!is.logical(corrections) || anyNA(corrections) || is.null(names(corrections)) ||
        anyDuplicated(names(corrections)) || !all(names(corrections) %in% ids)) {
      pdc_abort(sprintf("`corrections` must be a named logical vector with names among: %s.", paste(ids, collapse = ", ")),
                class = "protdcal_invalid_argument", argument = "corrections")
    }
    applied[names(corrections)] <- corrections
  }
  applied
}
