# Native runs below are test-only characterization, not the package's public
# execution interface. Only small, fixed, sequence-only fixtures are executed.
native_environment <- function() {
  jar <- Sys.getenv("PROTDCAL_TEST_JAR", unset = "")
  java <- Sys.getenv("PROTDCAL_TEST_JAVA", unset = "")
  required <- identical(tolower(Sys.getenv("PROTDCAL_TEST_REQUIRED", "false")), "true")
  if (!nzchar(jar) || !nzchar(java)) {
    if (required) stop("PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA must be configured")
    skip("Native engine integration requires PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA")
  }
  if (!file.exists(jar) || !file.exists(java)) stop("Configured native engine or Java executable does not exist")
  list(jar = normalizePath(jar, winslash = "/"), java = normalizePath(java, winslash = "/"))
}

stage_native_fixture <- function(env) {
  report <- pdc_doctor(pdc_engine(env$jar), java = env$java)
  if (!report$available) stop(paste(report$checks$detail[report$checks$status != "ok"], collapse = "; "))
  root <- tempfile("pdc native integration ")
  dir.create(root)
  for (dir in c("input", "projects", "idl", "project-output", "idl-output")) {
    if (!dir.create(file.path(root, dir))) stop("Failed to create test directory")
  }
  resources <- c("parameter.cfg", "groups.gdm", "PropertyIndices.idx")
  source_root <- dirname(env$jar)
  for (relative in c(basename(env$jar), report$manifest$classpath, resources)) {
    source <- if (identical(relative, basename(env$jar))) env$jar else file.path(source_root, relative)
    target <- file.path(root, relative)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(source, target, overwrite = TRUE)) stop(paste("Could not stage", relative))
  }
  if (!file.copy(test_path("fixtures", "minimal.fasta"), file.path(root, "input", "minimal.fasta"))) stop("Could not stage FASTA")
  project <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  if (!identical(project[[1L]], "directory:")) stop("Unexpected project fixture format")
  project[[2L]] <- normalizePath(file.path(root, "input"), winslash = "/")
  writeLines(project, file.path(root, "projects", "minimal.proj"), useBytes = TRUE)
  if (!file.copy(test_path("fixtures", "minimal.idl"), file.path(root, "idl", "minimal.idl"))) stop("Could not stage IDL")
  idl_path <- file.path(root, "idl", "minimal.idl")
  writeLines(c(readLines(idl_path, warn = FALSE), "Mw_NO_PRT_N1"), idl_path, useBytes = TRUE)
  list(root = normalizePath(root, winslash = "/"), java = env$java,
       jar = file.path(root, basename(env$jar)))
}

native_fixture_run <- function(stage, mode, launch = processx::run) {
  if (identical(mode, "project")) {
    project_path <- file.path(stage$root, "projects", "minimal.proj")
    read_pdc_project(project_path)
    args <- c("-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US", "-jar", stage$jar,
              "-p", file.path(stage$root, "projects"), "-o", file.path(stage$root, "project-output"))
  } else if (identical(mode, "idl")) {
    idl_path <- file.path(stage$root, "idl", "minimal.idl")
    read_pdc_idl(idl_path)
    args <- c("-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US", "-jar", stage$jar, "-f", "fasta",
              "-i", file.path(stage$root, "input"), "-x", file.path(stage$root, "idl"),
              "-o", file.path(stage$root, "idl-output"))
  } else {
    stop("Unknown native test mode")
  }
  launch(stage$java, args = args, wd = stage$root, timeout = 120000,
         error_on_status = FALSE, windows_hide_window = TRUE, cleanup_tree = TRUE)
}

read_native_protein_output <- function(stage, mode) {
  directory <- file.path(stage$root, paste0(mode, "-output"))
  files <- list.files(directory, pattern = "_Prot\\.txt$", full.names = TRUE, recursive = TRUE)
  if (length(files) != 1L) stop(paste("Expected one protein output; found", length(files)))
  utils::read.delim(files[[1L]], check.names = FALSE, stringsAsFactors = FALSE)
}

# Only for fixture assertions: accept the observed grouping convention and
# reject ambiguous numeric formatting instead of silently coercing tokens.
native_fixture_number <- function(value) {
  value <- as.character(value)
  if (any(!grepl("^-?([0-9]+|[0-9]{1,3}(,[0-9]{3})+)(\\.[0-9]+)?$", value))) {
    stop("Unexpected ProtDCal numeric token")
  }
  as.numeric(gsub(",", "", value, fixed = TRUE))
}

test_that("fixed FASTA fixtures execute through project and IDL modes", {
  env <- native_environment()
  stage <- stage_native_fixture(env)
  on.exit(unlink(stage$root, recursive = TRUE), add = TRUE)
  installation <- file.path(dirname(env$jar), c(basename(env$jar), "parameter.cfg", "groups.gdm", "PropertyIndices.idx"))
  original <- vapply(installation, digest::digest, character(1), algo = "sha256", file = TRUE)
  results <- lapply(c("project", "idl"), function(mode) native_fixture_run(stage, mode))
  for (i in seq_along(results)) {
    expect_false(isTRUE(results[[i]]$timeout), info = c("project", "idl")[[i]])
    expect_identical(results[[i]]$status, 0L, info = paste(results[[i]]$stdout, results[[i]]$stderr))
    expect_match(results[[i]]$stdout, "2 proteins", info = c("project", "idl")[[i]])
    expect_false(grepl("Unexpected error|Exception", paste(results[[i]]$stdout, results[[i]]$stderr)))
  }
  project <- read_native_protein_output(stage, "project")
  idl <- read_native_protein_output(stage, "idl")
  project_file <- list.files(file.path(stage$root, "project-output"), pattern = "_Prot\\.txt$", full.names = TRUE, recursive = TRUE)
  idl_file <- list.files(file.path(stage$root, "idl-output"), pattern = "_Prot\\.txt$", full.names = TRUE, recursive = TRUE)
  project_result <- read_pdc_protein_output(project_file, "us", expected_descriptors = "Mw_NO_PRT_N1", expected_id_column = "FASTA_NAME")
  idl_result <- read_pdc_protein_output(idl_file, "us", expected_descriptors = c("Mw_NO_ALA_N1", "HP_NO_PRT_Ar", "Mw_NO_PRT_N1"), expected_id_column = "FASTA_NAME")
  expect_setequal(project_result$data$FASTA_NAME, c("protein_alpha", "protein_beta"))
  expect_setequal(idl_result$data$FASTA_NAME, c("protein_alpha", "protein_beta"))
  expect_equal(project_result$data$Mw_NO_PRT_N1[match("protein_beta", project_result$data$FASTA_NAME)], 640)
  expect_equal(idl_result$data$Mw_NO_ALA_N1[match("protein_beta", idl_result$data$FASTA_NAME)], 355)
  expect_false(project_result$metadata$execution_approved)
  expect_false(idl_result$metadata$execution_approved)
  if (identical(Sys.getenv("PROTDCAL_TEST_DEBUG"), "true")) {
    print(project)
    print(idl)
  }
  expect_equal(nrow(project), 2L)
  expect_equal(nrow(idl), 2L)
  expect_setequal(project[[1L]], c("protein_alpha", "protein_beta"))
  expect_setequal(idl[[1L]], c("protein_alpha", "protein_beta"))
  expect_identical(names(project), c("FASTA_NAME", "Mw_NO_PRT_N1"))
  expect_identical(names(idl), c("FASTA_NAME", "Mw_NO_ALA_N1", "HP_NO_PRT_Ar", "Mw_NO_PRT_N1"))
  project <- project[match(c("protein_alpha", "protein_beta"), project[[1L]]), , drop = FALSE]
  idl <- idl[match(c("protein_alpha", "protein_beta"), idl[[1L]]), , drop = FALSE]
  # SM-4 gives Ala Mw=71, Gly Mw=57, Ala HP=1.8, Gly HP=-0.4.
  # beta is AAAAA GGGGG, so the exact expected values are hand-calculable.
  expect_equal(native_fixture_number(project[["Mw_NO_PRT_N1"]])[[2L]], 5 * 71 + 5 * 57)
  expect_equal(native_fixture_number(idl[["Mw_NO_ALA_N1"]]), c(71, 5 * 71))
  expect_equal(native_fixture_number(idl[["HP_NO_PRT_Ar"]])[[2L]], (5 * 1.8 + 5 * -0.4) / 10)
  expect_equal(native_fixture_number(project[["Mw_NO_PRT_N1"]]),
               native_fixture_number(idl[["Mw_NO_PRT_N1"]]))
  expect_true(any(grepl(",", project[["Mw_NO_PRT_N1"]], fixed = TRUE)))
  expect_identical(vapply(installation, digest::digest, character(1), algo = "sha256", file = TRUE), original)
})

test_that("fixture numeric parser rejects ambiguous native values", {
  expect_equal(native_fixture_number(c("2,375.000", "-0.49", "640")), c(2375, -0.49, 640))
  for (value in c("1,23", "1,2.3", "NaN", "", " 12", "1.000,00")) {
    expect_error(native_fixture_number(value), "Unexpected ProtDCal numeric token", info = value)
  }
})

test_that("unsafe configurations fail before the test harness launches Java", {
  env <- native_environment()
  stage <- stage_native_fixture(env)
  on.exit(unlink(stage$root, recursive = TRUE), add = TRUE)
  launched <- FALSE
  forbidden_launch <- function(...) { launched <<- TRUE; stop("process was launched") }
  project <- file.path(stage$root, "projects", "minimal.proj")
  lines <- readLines(project, warn = FALSE)
  lines[[4L]] <- "wCO,"
  writeLines(lines, project)
  expect_error(native_fixture_run(stage, "project", forbidden_launch), class = "protdcal_unverified_descriptor")
  expect_false(launched)
  idl <- file.path(stage$root, "idl", "minimal.idl")
  writeLines("wCO_HP_PRT_N1", idl)
  expect_error(native_fixture_run(stage, "idl", forbidden_launch), class = "protdcal_forbidden_weighting")
  expect_false(launched)
})
