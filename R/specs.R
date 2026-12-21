#' Create validated ProtDCal parameters
#'
#' @param t_cont Topological/contact separation cutoff.
#' @param s_cont Spatial contact cutoff.
#' @param n Root/power parameter.
#' @param percent_area Surface-area threshold.
#' @param dHSG Hydrophilic-group distance cutoff.
#' @param k Modification-operator distance parameter.
#' @param intervals Information-content bin count.
#' @param sub_graph_number Kier-Hall subgraph count.
#' @param decimals Output decimal precision.
#' @param geometric_mean_option Geometric-mean zero policy.
#' @param harmonic_mean_option Harmonic-mean zero policy.
#' @param output_order Native output ordering.
#' @return An object of class `protdcal_parameters`.
#' @export
pdc_parameters <- function(
    t_cont = 4,
    s_cont = 8,
    n = 3,
    percent_area = 5,
    dHSG = 9.4,
    k = 5,
    intervals = 50,
    sub_graph_number = 3,
    decimals = 3,
    geometric_mean_option = 0,
    harmonic_mean_option = 0,
    output_order = 1
) {
  numeric_values <- list(
    t_cont = t_cont, s_cont = s_cont, n = n, percent_area = percent_area,
    dHSG = dHSG, k = k, intervals = intervals, sub_graph_number = sub_graph_number,
    decimals = decimals, geometric_mean_option = geometric_mean_option,
    harmonic_mean_option = harmonic_mean_option, output_order = output_order
  )
  for (name in names(numeric_values)) {
    pdc_require_scalar_numeric(numeric_values[[name]], name)
  }
  if (t_cont < 0 || s_cont < 0 || n <= 0 || percent_area < 0 || percent_area > 100 ||
      intervals < 1 || intervals != as.integer(intervals) || k < 0 ||
      sub_graph_number < 1 || sub_graph_number != as.integer(sub_graph_number) ||
      decimals < -1 || decimals != as.integer(decimals) ||
      !geometric_mean_option %in% 0:2 || !harmonic_mean_option %in% 0:2 ||
      !output_order %in% 0:1) {
    pdc_abort("One or more ProtDCal parameters are outside the supported initial domain.",
              class = "protdcal_invalid_parameters")
  }
  structure(numeric_values, class = "protdcal_parameters")
}

#' Create a ProtDCal semantic specification
#'
#' This initial constructor deliberately models the safe boundary before native
#' project and IDL parsers are implemented.
#'
#' @param mode Either `exploration` or `inference`.
#' @param input_type Either `fasta` or `pdb`.
#' @param indices Character vector of native index IDs.
#' @param groups Character vector of group IDs.
#' @param invariants Character vector of invariant IDs.
#' @param modification_operator Modification operator ID; `none` is the only
#'   initial 3D option.
#' @param contact_weight Contact-weight policy. Only `unit` is accepted.
#' @param parameters A `protdcal_parameters` object.
#' @return An object of class `protdcal_spec`.
#' @export
pdc_spec <- function(
    mode = "exploration",
    input_type = "fasta",
    indices = character(),
    groups = character(),
    invariants = character(),
    modification_operator = "none",
    contact_weight = "unit",
    parameters = pdc_parameters()
) {
  if (!is.character(mode) || length(mode) != 1L ||
      !mode %in% c("exploration", "inference")) {
    pdc_abort("`mode` must be `exploration` or `inference`.", class = "protdcal_invalid_spec")
  }
  if (!is.character(input_type) || length(input_type) != 1L ||
      !input_type %in% c("fasta", "pdb")) {
    pdc_abort("`input_type` must be `fasta` or `pdb`.", class = "protdcal_invalid_spec")
  }
  validate_pdc_spec(list(
    mode = mode,
    input_type = input_type,
    indices = indices,
    groups = groups,
    invariants = invariants,
    modification_operator = modification_operator,
    contact_weight = contact_weight,
    parameters = parameters
  ))
}

#' Validate a ProtDCal semantic specification
#'
#' @param spec A list or `protdcal_spec` object.
#' @return A normalized object of class `protdcal_spec`.
#' @export
validate_pdc_spec <- function(spec) {
  if (!is.list(spec)) {
    pdc_abort("`spec` must be a list-like ProtDCal specification.",
              class = "protdcal_invalid_spec")
  }
  required <- c("mode", "input_type", "indices", "groups", "invariants",
                "modification_operator", "contact_weight", "parameters")
  missing <- setdiff(required, names(spec))
  if (length(missing)) {
    pdc_abort(sprintf("Specification is missing: %s.", paste(missing, collapse = ", ")),
              class = "protdcal_invalid_spec", fields = missing)
  }
  if (!identical(spec$mode, "exploration") && !identical(spec$mode, "inference")) {
    pdc_abort("`mode` must be `exploration` or `inference`.", class = "protdcal_invalid_spec")
  }
  if (!identical(spec$input_type, "fasta") && !identical(spec$input_type, "pdb")) {
    pdc_abort("`input_type` must be `fasta` or `pdb`.", class = "protdcal_invalid_spec")
  }
  for (name in c("indices", "groups", "invariants")) {
    value <- spec[[name]]
    if (!is.character(value) || anyNA(value) || any(!nzchar(value))) {
      pdc_abort(sprintf("`%s` must be a character vector without missing or empty values.", name),
                class = "protdcal_invalid_spec")
    }
  }
  pdc_require_scalar_character(spec$modification_operator, "modification_operator")
  pdc_require_scalar_character(spec$contact_weight, "contact_weight")
  if (!identical(spec$contact_weight, "unit")) {
    pdc_abort("Only unit contact weighting is available for the safe 3D boundary.",
              class = "protdcal_forbidden_weighting")
  }
  if (!inherits(spec$parameters, "protdcal_parameters")) {
    pdc_abort("`parameters` must be created by `pdc_parameters()`.",
              class = "protdcal_invalid_spec")
  }
  structure(spec, class = c("protdcal_spec", "list"))
}
