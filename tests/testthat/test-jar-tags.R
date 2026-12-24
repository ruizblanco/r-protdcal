test_that("sequence tags are parsed without inventing parameter semantics", {
  tag <- pdc_parse_tag("Gs(U)_ES_PRT_TI50")
  expect_equal(tag$index, "Gs(U)")
  expect_equal(tag$modifier, "ES")
  expect_equal(tag$group, "PRT")
  expect_equal(tag$invariant, "TI")
  expect_equal(tag$invariant_suffix, "50")
  expect_equal(tag$tag_order, "index_first")
  expect_equal(tag$validation_status, "documented_unverified")
  expect_equal(pdc_parse_tag("PRT_Mw_NO_N1")$tag_order, "group_first")
  expect_true(is.na(pdc_parse_tag("Mw_NO_ALA_N1")$invariant_suffix))
})

test_that("unknown, malformed and ambiguous syntax is rejected", {
  for (tag in c("Mw_NO_ALA", "Mw__ALA_N1", "Mw_NO_ALA_N1_", "Mw NO ALA N1")) {
    expect_error(pdc_parse_tag(tag), class = "protdcal_parse_error")
  }
  for (tag in c("mw_NO_ALA_N1", "Mystery_NO_ALA_N1", "Mw_NO_Mystery_N1", "Mw_XX_ALA_N1", "Mw_NO_ALA_TI0")) {
    expect_error(pdc_parse_tag(tag), class = "protdcal_unknown_identifier")
  }
})

test_that("3D tags fail closed independently of their order", {
  for (tag in c("wCO_HP_PRT_N1", "PRT_wCO_HP_N1", "wPhiH_HP_PRT_N1")) {
    expect_error(pdc_parse_tag(tag), class = "protdcal_forbidden_weighting")
  }
  for (tag in c("wCO_NO_PRT_N1", "PRT_wCO_NO_N1", "A_NO_PRT_N1")) {
    expect_error(pdc_parse_tag(tag), class = "protdcal_unverified_descriptor")
  }
})

test_that("every accepted IDL tag contains ordered semantic metadata", {
  idl <- read_pdc_idl(test_path("fixtures", "minimal.idl"))
  expect_identical(idl$metadata$tag, idl$tags)
  expect_false(idl$execution_verified)
  expect_true(all(idl$metadata$catalog_version == pdc_catalog_version))
})
