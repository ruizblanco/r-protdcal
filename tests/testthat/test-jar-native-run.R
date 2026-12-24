# Real-engine runs through the JAR wrapper's own runner (pdc_run_plan()), without the front end.

run_native <- function(sequences = c(alpha = "ACDE", "b|2 x" = "WWYK", one = "A"), ...) {
  env <- native_contract_environment()
  jar_run(sequences, ..., engine = pdc_engine(env$jar), java = env$java)
}
native_run_plan <- function(sequences, tags, launch, ...) {
  env <- native_contract_environment()
  pdc_run_plan(pdc_plan(sequences, list(tags = tags), pdc_engine(env$jar), java = env$java, ...), launch = launch)
}
# Run the real engine, then change its output directory before it is read.
launch_then <- function(change) {
  function(command, args, wd, env, timeout) {
    result <- pdc_launch(command, args, wd, env, timeout)
    change(file.path(wd, "output", "request"))
    result
  }
}

test_that("both modes return independently calculated values with provenance", {
  # Residue masses and Kyte-Doolittle values, entered here by hand.
  mass <- c(A = 71, C = 103, D = 115, E = 129, W = 186, Y = 163, K = 128)
  hydropathy <- c(A = 1.8, C = 2.5, D = -3.5, E = -3.5, W = -0.9, Y = -1.3, K = -3.9)
  residues <- list(alpha = c("A", "C", "D", "E"), "b|2 x" = c("W", "W", "Y", "K"), one = "A")
  expected <- function(values, f) unname(vapply(residues, function(x) f(values[x]), numeric(1)))
  variance <- function(x) if (length(x) == 1L) -9999 else sum((x - mean(x))^2) / (length(x) - 1)
  columns <- list(Mw_NO_PRT_N1 = expected(mass, sum), Mw_NO_PRT_Ar = expected(mass, mean), Mw_NO_PRT_V = expected(mass, variance),
                  HP_NO_PRT_N1 = expected(hydropathy, sum), HP_NO_PRT_Ar = expected(hydropathy, mean),
                  HP_NO_PRT_V = expected(hydropathy, variance))
  runs <- list(tags = run_native(tags = names(columns), decimals = 6),
               project = run_native(project = list(indices = c("Mw", "HP"), groups = "PRT", invariants = c("N1", "Ar", "V")),
                                    decimals = 6))
  for (mode in names(runs)) {
    result <- runs[[mode]]
    expect_identical(names(result$data), c("FASTA_NAME", names(columns)), info = mode)
    expect_identical(result$data$FASTA_NAME, names(residues), info = mode)
    for (name in names(columns)) {
      expect_equal(result$data[[name]], columns[[name]], tolerance = 1e-6, info = paste(mode, name))
    }
    expect_identical(which(result$sentinel_mask), c(9L, 18L), info = mode)
    expect_identical(unname(result$provenance$engine$files["ProtDCal.jar"]), native_characterized_jar_sha256)
    expect_match(result$provenance$engine$java_version, "version")
  }
  expect_identical(runs$tags$raw_tokens, runs$project$raw_tokens)
  expect_identical(runs$tags$provenance$output_sha256, runs$project$provenance$output_sha256)
})

test_that("custom resources and settings reach the result", {
  z <- list(z = stats::setNames(1:20, pdc_property_order))
  result <- run_native(tags = c("z_NO_g1_N1", "z_NO_PRT_N1", "Mw_NO_g1_V"), properties = z, groups = list(g1 = cbind(2, 3)),
                       decimals = 0, sentinel = "na")
  # ALA 1, ASP 4, CYS 5, GLU 7, LYS 12, TRP 18, TYR 19 in the engine's order.
  expect_identical(result$data$z_NO_PRT_N1, c(17, 67, 1))
  expect_identical(result$data$z_NO_g1_N1[1:2], c(9, 37))
  expect_true(is.na(result$data$Mw_NO_g1_V[[3L]]))
  expect_identical(result$provenance$resources$properties$z, stats::setNames(as.double(1:20), pdc_property_order))
})

test_that("damage to real output is refused", {
  table <- "request_Prot.txt"
  damage <- list(
    protdcal_incomplete_output = function(d) writeLines(readLines(file.path(d, table))[-2L], file.path(d, table), sep = "\r\n"),
    protdcal_output_error = function(d) {
      writeLines(sub("Mw_NO", "Mw_ES", readLines(file.path(d, table))), file.path(d, table), sep = "\r\n")
    },
    protdcal_output_files = function(d) file.create(file.path(d, "extra.txt")),
    protdcal_engine_failure = function(d) writeLines("ERROR: x", file.path(d, "request.log")))
  for (class in names(damage)) {
    # writeLines() writes \r\r\n on Windows here; keep one \r.
    change <- function(d) {
      damage[[class]](d)
      path <- file.path(d, table)
      bytes <- readBin(path, "raw", file.size(path))
      writeBin(bytes[!(bytes == as.raw(13L) & c(bytes[-1L], as.raw(0L)) == as.raw(13L))], path)
    }
    error <- tryCatch(native_run_plan(c(a = "ACDE", b = "AC"), "Mw_NO_PRT_N1", launch_then(change)), error = identity)
    expect_s3_class(error, class)
    expect_s3_class(error$run, "protdcal_raw_run")
  }
})

test_that("an engine that runs out of memory is reported and its partial table withheld", {
  parent <- tempdir()
  before <- list.files(parent, pattern = "^pdc-run-")
  sequences <- c(ok = "ACDE", big = strrep("ACDEFGHIKL", 1e4), last = "AC")
  error <- tryCatch(run_native(sequences, tags = "Mw_NO_PRT_N1", memory_mb = 64), error = identity)
  expect_s3_class(error, "protdcal_out_of_memory")
  expect_match(conditionMessage(error), "limit 64 MB", fixed = TRUE)
  expect_false(error$run$status == 0L)
  # The first protein was written: the table alone would have looked valid.
  expect_match(rawToChar(error$run$files[[pdc_run_table]]), "ok\t418.000\r\n", fixed = TRUE)
  expect_identical(list.files(parent, pattern = "^pdc-run-"), before)
})

test_that("an engine killed from outside is reported and its partial table withheld", {
  sequences <- stats::setNames(rep(strrep("ACDEFGHIKLMNPQRSTVWY", 5), 3000), paste0("p", 1:3000))
  # Kill Java, as a user or the system could, once it has written some rows.
  kill <- function(command, args, wd, env, timeout) {
    processx::run(command, args = args, wd = wd, env = env, timeout = timeout, error_on_status = FALSE, cleanup_tree = TRUE,
                  windows_hide_window = TRUE, stdout_line_callback = function(line, process) {
                    if (!grepl("will be processed", line, fixed = TRUE)) return(invisible())
                    table <- file.path(wd, "output", pdc_run_table)
                    limit <- Sys.time() + 30
                    while (!isTRUE(file.size(table) > 200) && Sys.time() < limit) Sys.sleep(0.02)
                    tools::pskill(process$get_pid())
                  })
  }
  error <- tryCatch(native_run_plan(sequences, "Mw_NO_PRT_N1", kill, timeout = 60), error = identity)
  expect_s3_class(error, "protdcal_engine_failure")
  expect_match(conditionMessage(error), "stopped from outside", fixed = TRUE)
  rows <- pdc_text_lines(error$run$files[[pdc_run_table]])
  expect_gt(length(rows), 2L)
  expect_lt(length(rows), 3001L)
})

test_that("a Java machine that cannot start is reported", {
  bad_option <- function(command, args, wd, env, timeout) pdc_launch(command, c("-XX:NoSuchOption", args), wd, env, timeout)
  error <- tryCatch(native_run_plan(c(a = "AC"), "Mw_NO_PRT_N1", bad_option), error = identity)
  expect_s3_class(error, "protdcal_engine_failure")
  expect_length(error$run$files, 0L)
})

test_that("custom property names starting with a lowercase w abort IDL runs only (D025)", {
  env <- native_contract_environment()
  resource <- function(name) list(PropertyIndices.idx = c(paste(c("NAME", pdc_property_order), collapse = " "),
                                                          paste(c(name, 1:20), collapse = " ")))
  fasta <- c(">a", "AC")
  for (name in c("w", "wMine")) {
    idl <- native_batch(env, fasta, idls = list(x = paste0(name, "_NO_PRT_N1")), resources = resource(name))
    expect_match(idl$stderr[[1L]], "StringIndexOutOfBoundsException", info = name)
    expect_null(idl$tables$x, info = name)
    project <- native_batch(env, fasta, projects = list(x = list(user_defined = name)), resources = resource(name))
    expect_identical(unname(project$tables$x["a", paste0(name, "_NO_PRT_N1")]), "6.000", info = name)
    expect_error(run_native(tags = paste0(name, "_NO_PRT_N1"),
                            properties = stats::setNames(list(stats::setNames(1:20, pdc_property_order)), name)),
                 class = "protdcal_invalid_resource")
  }
  upper <- native_batch(env, fasta, idls = list(x = "Wmine_NO_PRT_N1"), resources = resource("Wmine"))
  expect_identical(unname(upper$tables$x["a", 1L]), "6.000")
})

test_that("-9999 as a residue value is dropped, and as a result cannot be told from undefined (D026)", {
  env <- native_contract_environment()
  resource <- function(cys) {
    list(PropertyIndices.idx = c(paste(c("NAME", pdc_property_order), collapse = " "),
                                 paste(c("z", replace(rep(1, 20), pdc_property_order == "CYS", cys)), collapse = " ")))
  }
  tags <- paste0("z_NO_PRT_", c("N1", "Ar", "MX"))
  fasta <- c(">a", "AC", ">b", "CCC")
  value <- native_batch(env, fasta, idls = list(x = tags), resources = resource(-9999))$tables$x
  expect_identical(unname(value["a", ]), c("1.000", "0.500", "1.000"))
  expect_identical(unname(value["b", ]), c("0.000", "0.000", "-9999"))
  sum <- native_batch(env, fasta, idls = list(x = tags), resources = resource(-3333))$tables$x
  expect_identical(unname(sum["b", ]), c("-9999", "-3,333.000", "-3,333.000"))
})
