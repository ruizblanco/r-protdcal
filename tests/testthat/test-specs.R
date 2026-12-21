test_that("safe specifications can be created", {
  spec <- pdc_spec(
    mode = "exploration",
    input_type = "fasta",
    indices = c("Mw", "HP"),
    groups = c("PRT", "ALA"),
    invariants = c("N1", "Ar")
  )

  expect_s3_class(spec, "protdcal_spec")
  expect_equal(spec$contact_weight, "unit")
  expect_equal(spec$modification_operator, "none")
})

test_that("both input types and both workflows are represented", {
  expect_s3_class(pdc_spec(mode = "exploration", input_type = "fasta"), "protdcal_spec")
  expect_s3_class(pdc_spec(mode = "inference", input_type = "pdb"), "protdcal_spec")
})

test_that("specification fields are strict", {
  expect_error(pdc_spec(mode = "other"), class = "protdcal_invalid_spec")
  expect_error(pdc_spec(input_type = "mmcif"), class = "protdcal_invalid_spec")
  expect_error(pdc_spec(indices = c("Mw", NA_character_)), class = "protdcal_invalid_spec")
  expect_error(pdc_spec(groups = ""), class = "protdcal_invalid_spec")
  expect_error(pdc_spec(modification_operator = character()), class = "protdcal_invalid_argument")
})

test_that("residue-property contact weights are forbidden", {
  expect_error(
    pdc_spec(input_type = "pdb", contact_weight = "HP"),
    class = "protdcal_forbidden_weighting"
  )
  expect_error(
    validate_pdc_spec(list(
      mode = "inference",
      input_type = "pdb",
      indices = "wCO",
      groups = "PRT",
      invariants = "N1",
      modification_operator = "none",
      contact_weight = "custom_property",
      parameters = pdc_parameters()
    )),
    class = "protdcal_forbidden_weighting"
  )
})

test_that("missing and malformed specifications are rejected", {
  expect_error(validate_pdc_spec(list()), class = "protdcal_invalid_spec")
  expect_error(validate_pdc_spec(NULL), class = "protdcal_invalid_spec")
  expect_error(
    validate_pdc_spec(list(
      mode = "inference",
      input_type = "fasta",
      indices = character(),
      groups = character(),
      invariants = character(),
      modification_operator = "none",
      contact_weight = "unit",
      parameters = list()
    )),
    class = "protdcal_invalid_spec"
  )
})
