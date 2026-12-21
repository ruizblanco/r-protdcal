# Structure indices and groups of the R engine (checkpoints R05-R08 in
# R_ENGINE_PLAN.md).

pdc_structure_index <- function(protein, index, weight, ctx) {
  pdc_abort(sprintf("The structure index `%s` is not implemented in the R engine yet.", index),
            class = c("protdcal_not_implemented", "protdcal_descriptor_error"), index = index)
}

pdc_structure_group_rows <- function(protein, group, parameter, ctx) {
  pdc_abort(sprintf("The structure group `%s` is not implemented in the R engine yet.", group),
            class = c("protdcal_not_implemented", "protdcal_descriptor_error"), group = group)
}

#' Read protein structures from PDB files
#'
#' @param paths PDB files, or one directory of `.pdb` files.
#' @return Proteins for [pdc_calculate()].
#' @export
pdc_read_pdb <- function(paths) {
  pdc_abort("Reading PDB files is not implemented in the R engine yet.", class = "protdcal_not_implemented")
}
