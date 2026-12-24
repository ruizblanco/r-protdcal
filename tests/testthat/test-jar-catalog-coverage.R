test_that("cataloged sequence IDs work with both documented tag orders", {
  catalog <- pdc_registry("index")
  indices <- catalog$id[catalog$category == "sequence"]
  for (index in indices) {
    first <- pdc_parse_tag(paste(index, "NO", "PRT", "N1", sep = "_"))
    second <- pdc_parse_tag(paste("PRT", index, "NO", "N1", sep = "_"))
    expect_identical(first$index, index, info = index)
    expect_identical(second$index, index, info = index)
    expect_identical(first$group, second$group, info = index)
  }
})

test_that("cataloged group and invariant IDs parse without alteration", {
  for (group in pdc_registry("group")$id) {
    actual <- pdc_parse_tag(paste("Mw", "NO", group, "N1", sep = "_"))
    expect_identical(actual$group, group, info = group)
  }
  for (invariant in pdc_registry("invariant")$id) {
    actual <- pdc_parse_tag(paste("Mw", "NO", "PRT", invariant, sep = "_"))
    expect_identical(actual$invariant, invariant, info = invariant)
  }
})

test_that("all cataloged contact indices are refused until unit syntax is verified", {
  catalog <- pdc_registry("index")
  indices <- catalog$id[catalog$category == "topographic_contact"]
  for (index in indices) {
    expect_error(pdc_parse_tag(paste(index, "NO", "PRT", "N1", sep = "_")),
                 class = "protdcal_unverified_descriptor", info = index)
    expect_error(pdc_spec(input_type = "pdb", indices = index),
                 class = "protdcal_unverified_descriptor", info = index)
  }
})

test_that("IDL serializer rejects unvalidated and malformed tags", {
  path <- tempfile(fileext = ".idl")
  cases <- list(character(), NA_character_, "", "Mw_NO_ALA_N1 ",
                c("Mw_NO_ALA_N1", "Mw_NO_ALA_N1"), "unknown_NO_PRT_N1", c("Mw_NO_PRT_N1", "PRT_Mw_NO_N1"),
                "Mw_NO_PRT_MI", "wCO_NO_PRT_N1")
  for (tags in cases) {
    expect_error(pdc_idl_write(tags, path), class = "protdcal_error")
    expect_false(file.exists(path))
  }
})
