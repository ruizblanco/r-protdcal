test_that("catalog exposes the safety boundary", {
  catalog <- pdc_catalog()

  expect_true(all(c("id", "type", "category", "source", "weighting_policy",
                    "validation_status", "catalog_version") %in% names(catalog)))
  documented <- catalog[catalog$validation_status == "documented_unverified", , drop = FALSE]
  expect_true(all(documented$validation_status == "documented_unverified"))
  expect_setequal(pdc_catalog("index")$id[pdc_catalog("index")$validation_status == "engine_unavailable"], c("Vm", "Anp", "At"))
  groups <- pdc_catalog("group")
  residue_groups <- groups[groups$category == "residue", , drop = FALSE]
  expect_true(all(residue_groups$validation_status == "engine_characterized_limited"))
  expect_true(all(nzchar(residue_groups$limitations)))
  expect_true(all(pdc_catalog("compatibility")$validation_status == "engine_unavailable"))
  expect_true(any(catalog$weighting_policy == "unit_contact_syntax_unverified"))
  expect_true(all(c("Mw", "Gw(U)", "wCO", "wPhiH") %in% pdc_catalog("index")$id))
  expect_true(all(c("PRT", "HEX", "ALA") %in% pdc_catalog("group")$id))
  expect_true(all(c("N1", "TI", "MI") %in% pdc_catalog("invariant")$id))
  expect_false(anyDuplicated(paste(catalog$type, catalog$id)) > 0)
  expect_error(pdc_catalog("unknown"), class = "protdcal_invalid_argument")
})

test_that("engine objects preserve paths without executing", {
  engine <- pdc_engine("not-installed/ProtDCal.jar")

  expect_s3_class(engine, "protdcal_engine")
  expect_false(engine$exists)
  expect_true(grepl("ProtDCal.jar", engine$jar, fixed = TRUE))
  expect_error(pdc_engine(character()), class = "protdcal_invalid_argument")
})
