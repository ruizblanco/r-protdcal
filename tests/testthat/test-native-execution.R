# Native runs are test-only characterization, not the package's public
# execution interface. Only fixed, small, sequence-only fixtures are executed.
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

native_matrix_run <- function(stage, indices = NULL, groups = NULL, invariants = NULL, name = "matrix") {
  index_catalog <- pdc_catalog("index")
  if (is.null(indices)) indices <- index_catalog$id[index_catalog$category == "sequence" & index_catalog$validation_status != "engine_unavailable"]
  group_catalog <- pdc_catalog("group")
  if (is.null(groups)) groups <- group_catalog$id[!group_catalog$category %in% "structure"]
  if (is.null(invariants)) invariants <- pdc_catalog("invariant")$id
  source <- readLines(test_path("fixtures", "minimal.proj"), warn = FALSE)
  if (!identical(source[[1L]], "directory:")) stop("Unexpected project fixture format")
  source[[2L]] <- normalizePath(file.path(stage$root, "input"), winslash = "/")
  source[[4L]] <- paste0(paste(indices, collapse = ","), ",")
  source[[6L]] <- paste0(paste(groups, collapse = ","), ",")
  source[[8L]] <- paste0(paste(invariants, collapse = ","), ",")
  project_dir <- file.path(stage$root, paste0(name, "-projects"))
  output_dir <- file.path(stage$root, paste0(name, "-output"))
  dir.create(project_dir)
  dir.create(output_dir)
  writeLines(source, file.path(project_dir, paste0(name, ".proj")), useBytes = TRUE)
  read_pdc_project(file.path(project_dir, paste0(name, ".proj")))
  result <- processx::run(stage$java,
                          args = c("-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US",
                                   "-jar", stage$jar, "-p", project_dir, "-o", output_dir),
                          wd = stage$root, timeout = 120000, error_on_status = FALSE,
                          windows_hide_window = TRUE, cleanup_tree = TRUE)
  list(result = result, indices = indices, groups = groups, invariants = invariants,
       output_dir = output_dir)
}

read_native_protein_file <- function(directory) {
  files <- list.files(directory, pattern = "_Prot\\.txt$", full.names = TRUE, recursive = TRUE)
  if (length(files) != 1L) stop(paste("Expected one protein output; found", length(files)))
  files[[1L]]
}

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
  project_file <- read_native_protein_file(file.path(stage$root, "project-output"))
  idl_file <- read_native_protein_file(file.path(stage$root, "idl-output"))
  project_result <- read_pdc_protein_output(project_file, "us", expected_descriptors = "Mw_NO_PRT_N1", expected_id_column = "FASTA_NAME")
  idl_result <- read_pdc_protein_output(idl_file, "us", expected_descriptors = c("Mw_NO_ALA_N1", "HP_NO_PRT_Ar", "Mw_NO_PRT_N1"), expected_id_column = "FASTA_NAME")
  expect_setequal(project_result$data$FASTA_NAME, c("protein_alpha", "protein_beta"))
  expect_setequal(idl_result$data$FASTA_NAME, c("protein_alpha", "protein_beta"))
  expect_equal(project_result$data$Mw_NO_PRT_N1[match("protein_beta", project_result$data$FASTA_NAME)], 640)
  expect_equal(idl_result$data$Mw_NO_ALA_N1[match("protein_beta", idl_result$data$FASTA_NAME)], 355)
  expect_equal(idl_result$data$HP_NO_PRT_Ar[match("protein_beta", idl_result$data$FASTA_NAME)],
               (5 * 1.8 + 5 * -0.4) / 10)
  project_order <- match(c("protein_alpha", "protein_beta"), project_result$data$FASTA_NAME)
  idl_order <- match(c("protein_alpha", "protein_beta"), idl_result$data$FASTA_NAME)
  expect_equal(project_result$data$Mw_NO_PRT_N1[project_order],
               idl_result$data$Mw_NO_PRT_N1[idl_order])
  expect_equal(idl_result$data$Mw_NO_ALA_N1[idl_order], c(71, 5 * 71))
  expect_true(any(grepl(",", project_result$raw_tokens[, "Mw_NO_PRT_N1"], fixed = TRUE)))
  expect_false(project_result$metadata$execution_approved)
  expect_false(idl_result$metadata$execution_approved)
  expect_identical(vapply(installation, digest::digest, character(1), algo = "sha256", file = TRUE), original)
})

test_that("native fixture numeric parser rejects ambiguous values", {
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

test_that("native project computes every supported sequence-index by FASTA-group pair", {
  env <- native_environment()
  stage <- stage_native_fixture(env)
  on.exit(unlink(stage$root, recursive = TRUE), add = TRUE)
  index_catalog <- pdc_catalog("index")
  indices <- index_catalog$id[index_catalog$category == "sequence" & index_catalog$validation_status != "engine_unavailable"]
  group_catalog <- pdc_catalog("group")
  groups <- group_catalog$id[!group_catalog$category %in% "structure"]
  blocked <- pdc_fasta_unavailable_index_group
  gw_groups <- setdiff(groups, blocked$group)
  plans <- list(
    native_matrix_run(stage, indices = setdiff(indices, "Gw(U)"), groups = groups,
                      invariants = "N1", name = "index-group-main"),
    native_matrix_run(stage, indices = "Gw(U)", groups = gw_groups,
                      invariants = "N1", name = "index-group-gw")
  )
  for (plan in plans) {
    expect_false(isTRUE(plan$result$timeout))
    expect_identical(plan$result$status, 0L,
                     info = paste(plan$result$stdout, plan$result$stderr))
    expect_false(grepl("Unexpected error|Exception", paste(plan$result$stdout, plan$result$stderr)))
  }
  outputs <- lapply(plans, function(plan) {
    read_pdc_protein_output(read_native_protein_file(plan$output_dir), "us",
                            expected_id_column = "FASTA_NAME")
  })
  for (output in outputs) {
    expect_equal(nrow(output$data), 2L)
    expect_setequal(output$data$FASTA_NAME, c("protein_alpha", "protein_beta"))
  }
  actual <- unlist(lapply(outputs, function(output) names(output$data)[-1L]), use.names = FALSE)
  expected_columns <- length(indices) * length(groups) - nrow(blocked)
  expect_equal(length(actual), expected_columns)
  expect_false(anyDuplicated(actual) > 0L)
  for (index in indices) {
    for (group in groups) {
      label <- paste(index, "NO", group, "N1", sep = "_")
      unavailable <- any(blocked$index == index & blocked$group == group)
      expect_identical(label %in% actual, !unavailable, info = paste(index, group))
    }
  }
  expect_true(all(vapply(outputs, function(value) nrow(value$sentinel_mask), integer(1)) == 2L))
  expect_equal(sum(vapply(outputs, function(value) ncol(value$sentinel_mask), integer(1))), length(actual))
  expect_false(output$metadata$execution_approved)
})

test_that("native project reports documented invariant availability by FASTA group type", {
  env <- native_environment()
  stage <- stage_native_fixture(env)
  on.exit(unlink(stage$root, recursive = TRUE), add = TRUE)
  group_catalog <- pdc_catalog("group")
  groups <- group_catalog$id[!group_catalog$category %in% "structure"]
  invariants <- pdc_catalog("invariant")$id
  plan <- native_matrix_run(stage, indices = "Mw", name = "group-invariant")
  result <- plan$result
  expect_false(isTRUE(result$timeout))
  expect_identical(result$status, 0L, info = paste(result$stdout, result$stderr))
  expect_false(grepl("Unexpected error|Exception", paste(result$stdout, result$stderr)))
  output <- read_pdc_protein_output(read_native_protein_file(plan$output_dir), "us",
                                    expected_id_column = "FASTA_NAME")
  expect_equal(nrow(output$data), 2L)
  expect_setequal(output$data$FASTA_NAME, c("protein_alpha", "protein_beta"))
  actual <- names(output$data)[-1L]
  residue_groups <- group_catalog$id[group_catalog$category == "residue"]
  distance_invariants <- c("N1", "N2", "N3")
  available <- stats::setNames(lapply(groups, function(group) {
    if (group %in% residue_groups) distance_invariants else invariants
  }), groups)
  expected <- unlist(lapply(groups, function(group) {
    values <- available[[group]]
    values[values %in% c("MI", "SI", "TI")] <- paste0(values[values %in% c("MI", "SI", "TI")], "50")
    paste("Mw", "NO", group, values, sep = "_")
  }), use.names = FALSE)
  expect_equal(length(actual), length(expected))
  expect_false(anyDuplicated(actual) > 0L)
  expect_setequal(actual, expected)
  for (group in groups) {
    expect_true(all(available[[group]] %in% invariants), info = group)
    for (invariant in available[[group]]) {
      label <- if (invariant %in% c("MI", "SI", "TI")) paste0(invariant, "50") else invariant
      expect_true(paste("Mw", "NO", group, label, sep = "_") %in% actual,
                  info = paste(group, invariant))
    }
  }
  expect_equal(ncol(output$sentinel_mask), length(actual))
  expect_false(output$metadata$execution_approved)
})
