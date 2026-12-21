test_that("IDL parsing preserves order and rejects duplicates", {
  idl <- read_pdc_idl(test_path("fixtures", "minimal.idl"))

  expect_s3_class(idl, "protdcal_idl")
  expect_equal(idl$tags, c("Mw_NO_ALA_N1", "HP_NO_PRT_Ar"))

  duplicate <- tempfile(fileext = ".idl")
  writeLines(c("Mw_NO_ALA_N1", "Mw_NO_ALA_N1"), duplicate)
  expect_error(read_pdc_idl(duplicate), class = "protdcal_duplicate_descriptor")
})

test_that("IDL parser rejects blank, whitespace, and empty records", {
  for (lines in list(character(), c("Mw_NO_ALA_N1", ""), c("Mw NO ALA N1"), c(""))) {
    path <- tempfile(fileext = ".idl")
    writeLines(lines, path)
    expect_error(read_pdc_idl(path), class = "protdcal_parse_error")
  }
})

test_that("IDL parser rejects forbidden residue-property weighted 3D tags", {
  path <- tempfile(fileext = ".idl")
  writeLines("wCO_HP_PRT_N1", path)

  expect_error(read_pdc_idl(path), class = "protdcal_forbidden_weighting")
})

test_that("IDL writing preserves exact tag order", {
  path <- tempfile(fileext = ".idl")
  idl <- read_pdc_idl(test_path("fixtures", "minimal.idl"))

  expect_silent(write_pdc_idl(idl, path))
  expect_identical(readLines(path, warn = FALSE), idl$tags)
})

test_that("project parsing extracts native sections", {
  project <- read_pdc_project(test_path("fixtures", "minimal.proj"))

  expect_s3_class(project, "protdcal_project")
  expect_equal(project$directory, "tests/testthat/fixtures")
  expect_equal(project$indices, "Mw")
  expect_equal(project$groups, "PRT")
  expect_equal(project$invariants, "N1")
  expect_length(project$parameters, 8)
  expect_length(project$options, 6)
  expect_length(project$weight_sections, 0)
})

test_that("project parser accepts native trailing commas", {
  path <- tempfile(fileext = ".proj")
  writeLines(c(
    "directory:", "data", "indices:", "Mw,HP,", "groups:", "ALA,PRT,",
    "invariants:", "N1,Ar,", "parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):",
    "4.0,8.0,5.0,9.4,3.0,50,5,3",
    "options(decimals,harmonicMeanType,geometricMeanType,windexID,datasetType,outputOrder):",
    "3,0,0,-1,fasta,true"
  ), path)
  project <- read_pdc_project(path)

  expect_equal(project$indices, c("Mw", "HP"))
  expect_equal(project$groups, c("ALA", "PRT"))
  expect_equal(project$invariants, c("N1", "Ar"))
})

test_that("project parser rejects missing and malformed sections", {
  expect_error(read_pdc_project(test_path("fixtures", "minimal.idl")), class = "protdcal_parse_error")

  for (lines in list(
    c("directory:", "data"),
    c("directory:", "data", "indices:", "Mw", "groups:", "PRT", "invariants:", "N1"),
    c("directory:", "data", "indices:", "Mw", "groups:", "PRT", "invariants:", "N1",
      "parameters(a):", "1", "options(a):", "1")
  )) {
    path <- tempfile(fileext = ".proj")
    writeLines(lines, path)
    expect_error(read_pdc_project(path), class = "protdcal_parse_error")
  }
})

test_that("project parser rejects residue-property weighted 3D sections", {
  path <- tempfile(fileext = ".proj")
  writeLines(c(
    "directory:", "data", "indices:", "wCO,", "wCO:", "HP,",
    "groups:", "PRT,", "invariants:", "N1,",
    "parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):", "4,8,5,9.4,3,50,5,3",
    "options(decimals,harmonicMeanType,geometricMeanType,windexID,datasetType,outputOrder):",
    "3,0,0,-1,fasta,true"
  ), path)

  expect_error(read_pdc_project(path), class = "protdcal_forbidden_weighting")
})

test_that("project parser never ignores unknown or duplicated sections", {
  base <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  path <- tempfile(fileext = ".proj")
  writeLines(c(base, "functions:", "DGfold,"), path)
  expect_error(read_pdc_project(path), class = "protdcal_unsupported_section")
  writeLines(c(base, "directory:", "other"), path)
  expect_error(read_pdc_project(path), class = "protdcal_duplicate_section")
  writeLines(c(base, "wCO:"), path)
  expect_error(read_pdc_project(path), class = "protdcal_parse_error")
  writeLines(sub("indices:", "indixes:", base, fixed = TRUE), path)
  expect_error(read_pdc_project(path), class = "protdcal_parse_error")
})

test_that("project indices and options cannot hide unrecognized values", {
  base <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  path <- tempfile(fileext = ".proj")
  for (value in c("Mw,,", "Mw,,HP", ",Mw")) {
    lines <- base
    lines[[4]] <- value
    writeLines(lines, path)
    expect_error(read_pdc_project(path), class = "protdcal_parse_error")
  }
  lines <- base
  lines[[4]] <- "wCO,"
  writeLines(lines, path)
  expect_error(read_pdc_project(path), class = "protdcal_unverified_descriptor")
  lines[[4]] <- "mystery,"
  writeLines(lines, path)
  expect_error(read_pdc_project(path), class = "protdcal_unknown_identifier")
  lines <- base
  lines[[9]] <- "parameters(invalid):"
  writeLines(lines, path)
  expect_error(read_pdc_project(path), class = "protdcal_parse_error")
})

test_that("IDL writer revalidates mutated objects before writing", {
  idl <- read_pdc_idl(test_path("fixtures", "minimal.idl"))
  idl$tags <- "PRT_wCO_HP_N1"
  path <- tempfile(fileext = ".idl")
  expect_error(write_pdc_idl(idl, path), class = "protdcal_forbidden_weighting")
  expect_false(file.exists(path))
})

test_that("project values and 3D modification operators are checked", {
  base <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  path <- tempfile(fileext = ".proj")
  for (value in c("not-a-number,8,5,9.4,3,50,5,3", "4,8,5,9.4,3,0,5,3")) {
    lines <- base
    lines[[10]] <- value
    writeLines(lines, path)
    expect_error(read_pdc_project(path), class = "protdcal_error")
  }
  for (value in c("3,0,0,9,fasta,true", "3,0,0,NaN,fasta,true", "3,0,0,-1,bad,true")) {
    lines <- base
    lines[[12]] <- value
    writeLines(lines, path)
    expect_error(read_pdc_project(path), class = "protdcal_parse_error")
  }
  lines <- base
  lines[[4]] <- "A,"
  lines[[12]] <- "3,0,0,4,pdb,true"
  writeLines(lines, path)
  expect_error(read_pdc_project(path), class = "protdcal_forbidden_weighting")
})
