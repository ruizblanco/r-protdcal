test_that("catalog exposes the safety boundary", {
  catalog <- pdc_catalog()

  expect_true(all(c("id", "type", "category", "source", "weighting_policy",
                    "validation_status", "catalog_version") %in% names(catalog)))
  expect_true(all(catalog$validation_status == "documented_unverified"))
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
