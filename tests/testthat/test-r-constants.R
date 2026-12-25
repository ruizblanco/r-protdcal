# The constants file of the R engine (inst/constants/r-engine.yml).

constants_text <- function() readLines(pdc_constants_file(), encoding = "UTF-8")

# Replace the value line of one constant (`name` as indented in the file).
set_constant <- function(lines, name, value) {
  at <- which(lines == paste0("    ", name, ":"))
  stopifnot(length(at) == 1L, grepl("^      value: ", lines[at + 1L]))
  lines[at + 1L] <- paste0("      value: ", value)
  lines
}

write_constants <- function(lines) {
  path <- tempfile(fileext = ".yml")
  writeLines(lines, path, useBytes = TRUE)
  path
}

test_that("the constants file is read when the package loads and every constant has a unit and a source", {
  table <- pdc_constants()
  expect_true(file.exists(attr(table, "file")))
  expect_identical(attr(table, "version"), "7")
  expect_identical(attr(table, "sha256"), digest::digest(attr(table, "file"), algo = "sha256", file = TRUE))
  expect_true(all(nzchar(table$source)))
  expect_false(anyDuplicated(table$constant) > 0)
  expect_setequal(unique(sub("/.*$", "", table$constant)),
                  c("thermodynamics", "surface", "unfolded_state", "water", "hydrogen_bond", "torsion", "electrostatics",
                    "lennard_jones", "contacts", "conformation", "functions", "legacy"))
  expect_identical(pdc_constants("water")$constant, paste0("water/", c("count", "unfolded_window", "surface_fraction", "kw")))
  expect_error(pdc_constants("nope"), "Unknown section", class = "protdcal_invalid_argument")
  # Fitted constants (refitted for the R engine, D068-D076): one role per value.
  fitted <- table[nzchar(table$fitted), ]
  expect_setequal(fitted$constant, c("water/kw", "torsion/ktor", "electrostatics/kel", "lennard_jones/klj", "functions/knp",
                                     "functions/dgscr_pack", "functions/dgfold_w1", "functions/dgfold_w2",
                                     "functions/dgfold_w3", "functions/lnkf"))
  role <- strsplit(fitted$fitted, ", ", fixed = TRUE)
  expect_identical(lengths(role), lengths(fitted$value))
  expect_true(all(is.finite(unlist(fitted$value))))
  expect_true(all(unlist(role) %in% c("factor", "intercept")))
  expect_identical(pdc_constant("water/kw"), pdc_constant("water", "kw"))
  # Measured or physical constants keep their values.
  expect_identical(pdc_constant("hydrogen_bond", "energy_n"), 2.929)
  expect_identical(pdc_constant("conformation", "kconf"), 5.15456)
  expect_identical(pdc_constant("torsion", "psi_weight"), 0.256)
  # Residue tables come back in the order of pdc_aa1; N and Y stay residue
  # codes (YAML 1.1 would read them as booleans).
  expect_identical(names(pdc_constant("unfolded_state", "polar")), pdc_aa1)
  expect_error(pdc_constant("functions", "nonpolar_aromatic"), "Unknown constant", class = "protdcal_constants_error")
  expect_identical(pdc_constant("surface", "radius_element")[["N"]], 1.7)
  expect_error(pdc_constant("water", "nope"), "Unknown constant", class = "protdcal_constants_error")
  # The old constant objects are gone: the file is the only source.
  old <- c("pdc_knp", "pdc_kw", "pdc_kel", "pdc_klj", "pdc_ktor", "pdc_kconf", "pdc_rt", "pdc_hbd_energy", "pdc_fold_weights",
           "pdc_water_count", "pdc_gs_unfolded", "pdc_area_unfolded", "pdc_area_unfolded_np", "pdc_unfolded_total",
           "pdc_unfolded_nonpolar", "pdc_unfolded_polar", "pdc_surface_probe", "pdc_buried_area", "pdc_nonpolar_aromatic")
  expect_false(any(vapply(old, exists, logical(1), envir = asNamespace("protdcal"), inherits = FALSE)))
})

test_that("a malformed constants file is refused", {
  lines <- constants_text()
  refused <- function(edit, pattern) {
    expect_error(pdc_read_constants(write_constants(edit(lines))), pattern, class = "protdcal_constants_error")
  }
  refused(function(x) sub("^format: 1$", "format: 2", x), "`format` must be 1")
  refused(function(x) sub("\\{A: [0-9.]+, R:", "{R:", x), "unfolded_state/nonpolar.*20 residue types")
  refused(function(x) set_constant(x, "kw", ".inf"), "water/kw.*finite")
  refused(function(x) x[!grepl("by: element", x, fixed = TRUE)], "radius_element.*`by`")
  refused(function(x) set_constant(x, "kw", "{a: 1, b: [1, 2]}"), "water/kw.*one number")
  refused(function(x) sub("fitted: [factor, factor, factor, intercept]", "fitted: [factor, intercept]", x, fixed = TRUE),
          "functions/lnkf.*`fitted`")
  refused(function(x) sub("fitted: intercept", "fitted: offset", x, fixed = TRUE), "dgfold_w3.*`fitted`")
  expect_error(pdc_read_constants(file.path(tempdir(), "missing.yml")), "missing", class = "protdcal_constants_error")
})

test_that("editing the constants file changes the values: refitted constants need no code change", {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  tags <- c("DGw_NO_PRT_N1", "DGtor_NO_PRT_N1", "A_NO_PRT_N1")
  before <- unlist(pdc_calculate(path, tags)[1, tags])
  lines <- constants_text()
  kw <- pdc_constant("water", "kw")
  ktor <- pdc_constant("torsion", "ktor")
  lines <- set_constant(lines, "kw", 2 * kw)
  lines <- set_constant(lines, "ktor", 2 * ktor)
  lines <- sub("^version: 7$", "version: 8", lines)
  refit <- write_constants(lines)
  on.exit(pdc_load_constants(), add = TRUE)
  pdc_load_constants(refit)
  result <- pdc_calculate(path, tags)
  after <- unlist(result[1, tags])
  expect_equal(after[["DGw_NO_PRT_N1"]], 2 * before[["DGw_NO_PRT_N1"]], tolerance = 1e-12)
  expect_equal(after[["DGtor_NO_PRT_N1"]], 2 * before[["DGtor_NO_PRT_N1"]], tolerance = 1e-12)
  expect_identical(after[["A_NO_PRT_N1"]], before[["A_NO_PRT_N1"]])
  # The result records which constants it was calculated with.
  expect_identical(attr(result, "engine")$constants,
                   list(version = "8", sha256 = digest::digest(refit, algo = "sha256", file = TRUE)))
  pdc_load_constants()
  expect_identical(attr(pdc_calculate(path, "A_NO_PRT_N1"), "engine")$constants$version, "7")
})
