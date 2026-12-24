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
  # D002: the header with the fields in the parser's order is read the same way.
  lines <- readLines(path)
  lines[11] <- "options(decimals,geometricMeanType,harmonicMeanType,windexID,datasetType,outputOrder):"
  writeLines(lines, path)
  again <- read_pdc_project(path)
  expect_identical(again[setdiff(names(again), "raw_lines")], project[setdiff(names(project), "raw_lines")])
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

test_that("public IDL entry points accept only forms the characterized engine honours", {
  path <- tempfile(fileext = ".idl")
  on.exit(unlink(path), add = TRUE)
  groups <- pdc_registry("group")$id
  indices <- pdc_registry("index")
  indices <- indices$id[indices$category == "sequence"]
  # Every index-first tag with a complete invariant is accepted; the same tag in
  # group-first order is rejected even though pdc_parse_tag() can parse it.
  index_first <- as.vector(outer(indices, groups, function(i, g) paste(i, "NO", g, "N1", sep = "_")))
  group_first <- as.vector(outer(indices, groups, function(i, g) paste(g, i, "NO", "N1", sep = "_")))
  for (chunk in split(index_first, ceiling(seq_along(index_first) / 200L))) {
    expect_silent(write_pdc_idl(chunk, path))
    expect_identical(read_pdc_idl(path)$tags, chunk)
  }
  for (tag in group_first) {
    expect_identical(pdc_parse_tag(tag)$tag_order, "group_first", info = tag)
    expect_error(write_pdc_idl(tag, path), class = "protdcal_unsupported_tag_form", info = tag)
  }
  # Bare information-content operators are renamed by the engine (MI -> MI50).
  for (operator in c("MI", "SI", "TI")) {
    tag <- paste("Mw", "NO", "PRT", operator, sep = "_")
    expect_identical(pdc_parse_tag(tag)$invariant, operator)
    expect_error(write_pdc_idl(tag, path), class = "protdcal_unsupported_tag_form", info = tag)
    expect_silent(write_pdc_idl(paste0(tag, "50"), path))
  }
  expect_error(write_pdc_idl(c("Mw_NO_PRT_N1", "PRT_Mw_NO_N1"), path), class = "protdcal_unsupported_tag_form")
  condition <- tryCatch(write_pdc_idl(c("Mw_NO_PRT_N1", "PRT_Mw_NO_N1", "Mw_NO_PRT_MI"), path),
                        protdcal_unsupported_tag_form = function(e) e)
  expect_identical(condition$tags, "PRT_Mw_NO_N1")
})

test_that("configuration files beginning with a byte order mark are rejected", {
  bom <- as.raw(c(0xef, 0xbb, 0xbf))
  idl <- tempfile(fileext = ".idl")
  proj <- tempfile(fileext = ".proj")
  on.exit(unlink(c(idl, proj)), add = TRUE)
  writeBin(c(bom, charToRaw("Mw_NO_PRT_N1\n")), idl)
  expect_error(read_pdc_idl(idl), class = "protdcal_parse_error")
  fixture <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  writeBin(c(bom, charToRaw(paste0(paste(fixture, collapse = "\n"), "\n"))), proj)
  expect_error(read_pdc_project(proj), class = "protdcal_parse_error")
  writeBin(charToRaw(paste0(paste(fixture, collapse = "\r\n"), "\r\n")), proj)
  expect_s3_class(read_pdc_project(proj), "protdcal_project")
  writeBin(charToRaw("Mw_NO_PRT_N1\r\nMw_NO_PRT_N2"), idl)
  expect_identical(read_pdc_idl(idl)$tags, c("Mw_NO_PRT_N1", "Mw_NO_PRT_N2"))
})

# The weight names compiled into the characterized JAR, plus forms it does not know.
test_that("no weighted 3D form enters a project or an IDL list, for any index and weight", {
  weights <- c("Mw", "HP", "IP", "ECI", "L1-9", "Z1", "Z2", "Z3", "ISA", "Xi", "NumAtoms", "DHf", "Ap", "TopDist", "Psi", "Phi",
               "None", "custom", "")
  indices <- pdc_registry("index")
  indices <- indices$id[indices$category == "topographic_contact"]
  expect_length(indices, 18L)
  base <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  path <- tempfile()
  on.exit(unlink(path))
  refused <- function(expression) inherits(tryCatch(expression, error = identity), "protdcal_error")
  for (index in indices) {
    results <- vapply(weights, function(weight) {
      name <- paste0(index, "(", weight, ")")
      project <- function(value, section = NULL) {
        lines <- replace(base, 4L, paste0(value, ","))
        writeLines(append(lines, section, 4L), path)
        refused(read_pdc_project(path))
      }
      plan <- function(value) refused(pdc_plan_request(list(indices = c("Mw", value), groups = "PRT", invariants = "N1",
                                                            modifier = "NO", bins = 5), list()))
      c(project(index), project(name), project(index, c(paste0(index, ":"), paste0(weight, ","))),
        project("Mw", c(paste0(index, ":"), paste0(weight, ","))), project("Mw", c("weighted index:", paste0(name, ","))),
        plan(index), plan(name),
        refused(pdc_plan_tags(paste0(name, "_NO_PRT_N1"), list())), refused(pdc_validate_idl_tags(paste0(name, "_NO_PRT_N1"))))
    }, logical(9))
    expect_true(all(results), info = index)
  }
  # The same helper accepts the unweighted sequence project it starts from.
  writeLines(base, path)
  expect_false(refused(read_pdc_project(path)))
})
