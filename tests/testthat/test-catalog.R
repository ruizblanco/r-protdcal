test_that("catalog exposes the safety boundary", {
  catalog <- pdc_catalog()

  expect_true(all(c("category", "capability", "support", "weighting_policy",
                    "validation_status") %in% names(catalog)))
  expect_true(any(catalog$support == "forbidden"))
  expect_true(any(grepl("residue_property_weights_rejected", catalog$weighting_policy)))
})

test_that("engine objects preserve paths without executing", {
  engine <- pdc_engine("not-installed/ProtDCal.jar")

  expect_s3_class(engine, "protdcal_engine")
  expect_false(engine$exists)
  expect_true(grepl("ProtDCal.jar", engine$jar, fixed = TRUE))
  expect_error(pdc_engine(character()), class = "protdcal_invalid_argument")
})
