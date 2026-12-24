# Requests read from files reach the JAR engine only through its plan. The
# package reads projects and IDL files with the shared readers
# (pdc_project_read(), pdc_idl_read()); the plan refuses what the
# characterized engine does not calculate and writes its own files.

test_that("IDL forms the engine drops or rewrites are refused by the JAR plan and by the IDL writer", {
  path <- tempfile(fileext = ".idl")
  on.exit(unlink(path), add = TRUE)
  groups <- pdc_registry("group")$id
  indices <- pdc_registry("index")
  indices <- indices$id[indices$category == "sequence" & indices$validation_status != "engine_unavailable"]
  # Every index-first tag with a complete invariant is written and read back in
  # order; the same tag in group-first order, which the engine drops, is refused.
  index_first <- as.vector(outer(indices, pdc_jar_usable_ids("group"), function(i, g) paste(i, "NO", g, "N1", sep = "_")))
  group_first <- as.vector(outer(indices, groups, function(i, g) paste(g, i, "NO", "N1", sep = "_")))
  for (chunk in split(index_first, ceiling(seq_along(index_first) / 200L))) {
    expect_silent(pdc_idl_write(chunk, path))
    expect_identical(pdc_idl_read(path), chunk)
  }
  for (tag in group_first) {
    expect_identical(pdc_parse_tag(tag)$tag_order, "group_first", info = tag)
    expect_error(pdc_plan_tags(tag, list()), class = "protdcal_unsupported_tag_form", info = tag)
    expect_error(pdc_idl_write(tag, path), class = "protdcal_error", info = tag)
  }
  # Bare information-content operators are renamed by the engine (MI -> MI50).
  for (operator in c("MI", "SI", "TI")) {
    tag <- paste("Mw", "NO", "PRT", operator, sep = "_")
    expect_identical(pdc_parse_tag(tag)$invariant, operator)
    expect_error(pdc_plan_tags(tag, list()), class = "protdcal_unsupported_tag_form", info = tag)
    expect_error(pdc_idl_write(tag, path), class = "protdcal_error", info = tag)
    expect_silent(pdc_idl_write(paste0(tag, "50"), path))
    expect_identical(pdc_plan_tags(paste0(tag, "50"), list()), paste0(tag, "50"))
  }
  condition <- tryCatch(pdc_plan_tags(c("Mw_NO_PRT_N1", "PRT_Mw_NO_N1", "Mw_NO_PRT_MI"), list()),
                        protdcal_unsupported_tag_form = function(e) e)
  expect_identical(condition$tags, "PRT_Mw_NO_N1")
})

# The weight names compiled into the characterized JAR, plus forms it does not know.
test_that("no weighted 3D form enters a JAR plan, for any index and weight", {
  weights <- c("Mw", "HP", "IP", "ECI", "L1-9", "Z1", "Z2", "Z3", "ISA", "Xi", "NumAtoms", "DHf", "Ap", "TopDist", "Psi", "Phi",
               "None", "custom", "")
  indices <- pdc_registry("index")
  indices <- indices$id[indices$category == "topographic_contact"]
  expect_length(indices, 18L)
  refused <- function(expression) inherits(tryCatch(expression, error = identity), "protdcal_error")
  plan <- function(value) refused(pdc_plan_request(list(indices = c("Mw", value), groups = "PRT", invariants = "N1",
                                                        modifier = "NO", bins = 5), list()))
  for (index in indices) {
    results <- vapply(weights, function(weight) {
      name <- paste0(index, "(", weight, ")")
      c(plan(index), plan(name), refused(pdc_plan_tags(paste0(name, "_NO_PRT_N1"), list())),
        refused(pdc_plan_tags(paste0(index, "_", weight, "_PRT_N1"), list())))
    }, logical(4))
    expect_true(all(results), info = index)
  }
  # The same helper accepts the unweighted sequence request it starts from.
  expect_false(plan("HP"))
})

test_that("a project read by the shared reader runs on the JAR only within its allowlist", {
  path <- tempfile(fileext = ".proj")
  on.exit(unlink(path), add = TRUE)
  fixture <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  writeLines(fixture, path)
  project <- pdc_project_read(path)
  request <- list(indices = project$indices, groups = project$groups, invariants = project$invariants,
                  modifier = project$modifier, bins = project$settings$bins)
  expect_identical(pdc_plan_request(request, list())$descriptors, pdc_project_descriptors(project))
  # Weighted contact indices are read for the R engine and refused by the plan.
  weighted <- pdc_project(c("Mw", "wNc(HP)"), input = "pdb")
  request$indices <- c("Mw", "wNc(HP)")
  expect_error(pdc_plan_request(request, list()), class = "protdcal_error")
  expect_identical(pdc_project_descriptors(weighted)[[2L]], "wNc(HP)_NO_PRT_N1")
})
