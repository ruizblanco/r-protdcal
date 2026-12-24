test_that("protein tables preserve exact schema, values and raw tokens", {
  path <- test_path("fixtures", "protein-output.tsv")
  features <- c("Mw_NO_PRT_N1", "HP_NO_PRT_Ar", "Mw_NO_ALA_N1")
  result <- read_pdc_protein_output(path, "us", expected_descriptors = features,
                                    expected_ids = c("protein_alpha", "protein_beta"),
                                    expected_id_column = "FASTA_NAME")
  expect_s3_class(result, "protdcal_protein_output")
  expect_identical(names(result$data), c("FASTA_NAME", features))
  expect_identical(result$data[[1]], c("protein_alpha", "protein_beta"))
  expect_equal(result$data[[2]], c(2375, 640))
  expect_equal(result$data[[3]], c(-0.49, 0.7))
  expect_equal(result$data[[4]], c(71, -9999))
  expect_identical(unname(result$raw_tokens[1, 1]), "2,375.000")
  expect_identical(unname(result$raw_tokens[2, 2]), "7e-1")
  expect_true(result$sentinel_mask[2, 3])
  expect_equal(sum(result$sentinel_mask), 1)
  expect_true(result$metadata$descriptor_schema_checked)
  expect_true(result$metadata$id_schema_checked)
  expect_true(result$metadata$id_column_checked)
  expect_false(result$metadata$execution_approved)
})

test_that("sentinel conversion is deliberate and reversible through tokens", {
  path <- test_path("fixtures", "protein-output.tsv")
  result <- read_pdc_protein_output(path, "us", sentinel = "na")
  expect_true(is.na(result$data[[4]][2]))
  expect_identical(unname(result$raw_tokens[2, 3]), "-9999")
  expect_true(result$sentinel_mask[2, 3])
  expect_false(result$metadata$descriptor_schema_checked)
  expect_false(result$metadata$id_schema_checked)
  expect_false(result$metadata$id_column_checked)
  expect_error(read_pdc_protein_output(path, "us", sentinel = "impute"), class = "protdcal_invalid_argument")
})

test_that("exact expected schema rejects missing, extra, or reordered elements", {
  path <- test_path("fixtures", "protein-output.tsv")
  features <- c("Mw_NO_PRT_N1", "HP_NO_PRT_Ar", "Mw_NO_ALA_N1")
  for (bad in list(features[-1], rev(features), c(features, "extra"),
                   c("Mw_NO_PRT_N1", "HP_NO_PRT_Ar", "different"))) {
    expect_error(read_pdc_protein_output(path, "us", expected_descriptors = bad), class = "protdcal_output_error")
  }
  for (bad in list("protein_alpha", c("protein_beta", "protein_alpha"), c("protein_alpha", "missing"))) {
    expect_error(read_pdc_protein_output(path, "us", expected_ids = bad), class = "protdcal_output_error")
  }
  expect_error(read_pdc_protein_output(path, "us", expected_id_column = "PDB_Name"), class = "protdcal_output_error")
  expect_error(read_pdc_protein_output(path, "us", expected_ids = c("x", "x")), class = "protdcal_invalid_argument")
  expect_error(read_pdc_protein_output(path, "us", expected_descriptors = character()), class = "protdcal_invalid_argument")
})

test_that("explicit numeric style validates grouping, exponents, and finite range", {
  path <- tempfile(fileext = ".tsv")
  writeLines(c("id\tx", "001\t+1.25e+2", "002\t-.5", "003\t1,234.50"), path)
  expect_equal(read_pdc_protein_output(path, "us")$data$x, c(125, -0.5, 1234.5))
  expect_identical(read_pdc_protein_output(path, "us")$data$id, c("001", "002", "003"))
  expect_error(read_pdc_protein_output(path, "plain"), class = "protdcal_output_error")
  for (bad in c("1,23", "1.000,00", "1,234,56", " 5", "5 ", "NaN", "Inf", "1e9999", "", "1.2.3", "--1")) {
    writeLines(c("id\tx", paste0("p\t", bad)), path)
    expect_error(read_pdc_protein_output(path, "us"), class = "protdcal_output_error", info = bad)
  }
  expect_error(read_pdc_protein_output(path, "guess"), class = "protdcal_invalid_argument")
})

test_that("malformed tables and identifier problems fail closed", {
  path <- tempfile(fileext = ".tsv")
  cases <- list(character(), "id\tx", c("id\tx", ""), c("id\tx", "p"),
                c("id\tx", "p\t1\t2"), c("id\tx", "p\t"),
                c("id\tx\tx", "p\t1\t2"), c("id\t", "p\t1"),
                c("id\tx", "p\t1", "p\t2"), c("id\tx", " \t1"))
  for (lines in cases) {
    writeLines(lines, path)
    expect_error(read_pdc_protein_output(path, "plain"), class = "protdcal_output_error")
  }
  expect_error(read_pdc_protein_output(paste0(path, "missing"), "us"), class = "protdcal_file_error")
})

test_that("schema parsing does not imply execution approval", {
  path <- tempfile(fileext = ".tsv")
  writeLines(c("id\twCO_HP_PRT_N1", "p\t12"), path)
  result <- read_pdc_protein_output(path, "plain", expected_descriptors = "wCO_HP_PRT_N1")
  expect_equal(result$data[[2]], 12)
  expect_false(result$metadata$execution_approved)
})
