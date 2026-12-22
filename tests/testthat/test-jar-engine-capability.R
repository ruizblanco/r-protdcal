test_that("documented IDs remain visible with observed engine limitations", {
  indices <- pdc_catalog("index")
  observed <- indices[indices$validation_status == "engine_unavailable", , drop = FALSE]
  expect_setequal(observed$id, c("Vm", "Anp", "At"))
  expect_true(all(nzchar(observed$limitations)))
  for (index in observed$id) {
    expect_identical(pdc_parse_tag(paste(index, "NO", "PRT", "N1", sep = "_"))$index, index)
    expect_s3_class(pdc_spec(indices = index), "protdcal_spec")
  }
})

test_that("observed FASTA index/group gaps are documented, not generic prohibitions", {
  compatibility <- pdc_catalog("compatibility")
  expect_equal(nrow(compatibility), 11L)
  expect_true(all(compatibility$validation_status == "engine_unavailable"))
  expect_true(all(compatibility$evidence_jar_sha256 == "3a3fb574a34b646ac8f054c3403fa95aa7a75f6bcb00f8d63e3264d0e0c65446"))
  for (group in pdc_fasta_unavailable_index_group$group) {
    expect_s3_class(pdc_spec(indices = "Gw(U)", groups = group), "protdcal_spec")
  }
  expect_s3_class(pdc_spec(input_type = "pdb", indices = "Gw(U)", groups = "ALA"), "protdcal_spec")
})

test_that("residue-type group aggregation observations are visible", {
  groups <- pdc_catalog("group")
  residue <- groups[groups$category == "residue", , drop = FALSE]
  property <- groups[groups$category == "property", , drop = FALSE]
  expect_length(residue$id, 20L)
  expect_true(all(residue$validation_status == "engine_characterized_limited"))
  expect_true(all(grepl("N1, N2, and N3", residue$limitations, fixed = TRUE)))
  expect_true(all(property$validation_status == "engine_characterized_fixture"))
})
