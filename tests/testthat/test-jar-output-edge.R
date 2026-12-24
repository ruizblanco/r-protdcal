test_that("single row and single descriptor retain matrix shape", {
  path <- tempfile(fileext = ".tsv")
  writeLines(c("id\tMw_NO_PRT_N1", "0001\t1,234"), path)
  result <- read_pdc_protein_output(path, "us", expected_ids = "0001", expected_descriptors = "Mw_NO_PRT_N1")
  expect_equal(dim(result$raw_tokens), c(1L, 1L))
  expect_equal(dim(result$sentinel_mask), c(1L, 1L))
  expect_identical(result$data$id, "0001")
  expect_equal(result$data[[2]], 1234)
})

test_that("all numeric representations of the sentinel are recorded", {
  path <- tempfile(fileext = ".tsv")
  writeLines(c("id\ta\tb\tc", "p\t-9999.000\t-9.999e3\t-9,999"), path)
  result <- read_pdc_protein_output(path, "us", sentinel = "na")
  expect_equal(sum(result$sentinel_mask), 3)
  expect_true(all(is.na(unlist(result$data[-1]))))
  expect_identical(unname(result$raw_tokens[1, ]), c("-9999.000", "-9.999e3", "-9,999"))
})

test_that("multiple row and column defects are not silently repaired", {
  path <- tempfile(fileext = ".tsv")
  cases <- list(c("id\tid", "p\t1"), c("id\tx", "p\t1", "p\t1"),
                c("id\tx", "p\t1", "q\t2\textra"), c("id\tx", "p\t1", "q\t"))
  for (lines in cases) {
    writeLines(lines, path)
    expect_error(read_pdc_protein_output(path, "plain"), class = "protdcal_output_error")
  }
})

test_that("unknown expected schemas and styles are diagnosed before reading", {
  path <- test_path("fixtures", "protein-output.tsv")
  for (ids in list(NA_character_, " ", c("a", "a"), 1)) {
    expect_error(read_pdc_protein_output(path, "us", expected_ids = ids), class = "protdcal_invalid_argument")
  }
  for (style in list(NULL, NA_character_, c("us", "plain"), "")) {
    expect_error(read_pdc_protein_output(path, style), class = "protdcal_invalid_argument")
  }
})

test_that("UTF-8 BOM and CRLF do not alter the schema", {
  path <- tempfile(fileext = ".tsv")
  con <- file(path, "wb")
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw("FASTA_NAME\tvalue\r\nprotein alpha\t1,234.50\r\n")), con)
  close(con)
  result <- read_pdc_protein_output(path, "us", expected_id_column = "FASTA_NAME",
                                    expected_ids = "protein alpha", expected_descriptors = "value")
  expect_identical(result$data$FASTA_NAME, "protein alpha")
  expect_equal(result$data$value, 1234.5)
  expect_true(result$metadata$utf8_bom)
})

test_that("padded labels and quoted numeric fields are not silently normalized", {
  path <- tempfile(fileext = ".tsv")
  for (lines in list(c("id\ta\t a", "p\t1\t2"), c("id \ta", "p\t1"),
                     c("id\ta", " p \t1"), c("id\ta", "p\t\"1\""))) {
    writeLines(lines, path)
    expect_error(read_pdc_protein_output(path, "us"), class = "protdcal_output_error")
  }
})
