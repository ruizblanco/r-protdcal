# Output reconciliation without a real engine. Each case takes
# one complete, valid raw run and introduces a single defect.

run_tags <- c("Mw_NO_PRT_N1", "HP_NO_PRT_N1", "Mw_NO_PRT_V")
run_table <- c("FASTA_NAME\tMw_NO_PRT_N1\tHP_NO_PRT_N1\tMw_NO_PRT_V", "a\t2,418.000\t-2.700\t500.750", "b c\t71.000\t1.800\t-9999",
               "d\t0.000\t-0.000\t1.000")
run_stdout <- c(" Log file has been created.", "Parameters configuration has been loaded correctly.", "",
                "3 proteins will be processed....",
                " *** Calculations for these configurations concluded correctly ***", "..::Thanks for using ProtDCal::..")
crlf <- function(lines) charToRaw(paste0(lines, "\r\n", collapse = ""))
# The residue table ProtDCal 4.5 writes for the sequences and tags of
# raw_run(): one column per run of consecutive tags of one index (Mw, HP, Mw),
# unmodified values labelled INDEX_NO.
run_residues <- c("****************************PARAMETERS************************************",
                  "\tt_cont: 4.0\tn: 3.0\ta: 5.0\tdHSG: 9.4\ts_cont: 8.0\tWindex: None", "AA\tMw_NO\tHP_NO\tMw_NO",
                  "a_A_ALA_1\t71.000\t1.800\t71.000", "a_A_CYS_2\t103.000\t2.500\t103.000", "a_A_ASP_3\t115.000\t-3.500\t115.000",
                  "a_A_GLU_4\t1,129.000\t-3.500\t1,129.000", "b c_A_ALA_1\t71.000\t1.800\t71.000", "d_A_GLY_1\t57.000\t-9999\t57.000",
                  "d_A_GLY_2\t57.000\t-0.400\t57.000")
# As the engine writes it: banner and header end in LF, rows in CRLF.
aa_bytes <- function(lines) c(charToRaw(paste0(lines[1:3], "\n", collapse = "")), if (length(lines) > 3L) crlf(lines[-(1:3)]))
raw_run <- function(table = run_table, bytes = crlf(table), stdout = run_stdout, stderr = "", log = raw(), status = 0L, tags = run_tags,
                    files = NULL, residues = aa_bytes(run_residues)) {
  if (is.null(files)) files <- stats::setNames(list(log, bytes, residues), c(pdc_run_log, pdc_run_table, pdc_run_residues))
  structure(list(plan = build_plan(c(a = "ACDE", "b c" = "A", d = "GG"), list(tags = tags)), status = status,
                 stdout = paste(stdout, collapse = "\r\n"), stderr = stderr, files = files, verified = FALSE),
            class = "protdcal_raw_run")
}
# Reconcile a stored raw run through the same path as a real one.
reconcile <- function(run, ...) {
  testthat::with_mocked_bindings(pdc_run_plan(run$plan, ...), pdc_execute_plan = function(plan) run)
}
# Every refusal has the general class and carries the raw run, never a table.
expect_refused <- function(run, class, pattern = NULL) {
  error <- tryCatch(reconcile(run), error = identity)
  expect_s3_class(error, class)
  expect_s3_class(error, "protdcal_run_error")
  expect_identical(error$run, run)
  expect_false(any(c("data", "table") %in% names(error)))
  if (!is.null(pattern)) expect_match(conditionMessage(error), pattern, fixed = TRUE)
  invisible(error)
}

test_that("a complete run returns the exact table with sentinels and provenance", {
  run <- raw_run()
  result <- reconcile(run)
  expect_named(result, c("data", "raw_tokens", "sentinel_mask", "sentinel", "residues", "provenance"))
  expect_identical(result$data, data.frame(FASTA_NAME = c("a", "b c", "d"), Mw_NO_PRT_N1 = c(2418, 71, 0),
                                           HP_NO_PRT_N1 = c(-2.7, 1.8, 0), Mw_NO_PRT_V = c(500.75, -9999, 1)))
  expect_identical(result$raw_tokens[1L, ], c(Mw_NO_PRT_N1 = "2,418.000", HP_NO_PRT_N1 = "-2.700", Mw_NO_PRT_V = "500.750"))
  expect_identical(which(result$sentinel_mask), 8L)
  missing <- reconcile(run, sentinel = "na")
  expect_identical(missing$data$Mw_NO_PRT_V, c(500.75, NA, 1))
  expect_identical(missing$sentinel_mask, result$sentinel_mask)

  provenance <- result$provenance
  for (field in c("engine", "request", "descriptors", "settings", "resources", "limits")) {
    expect_identical(provenance[[field]], run$plan[[field]], info = field)
  }
  expect_identical(provenance$output_sha256, digest::digest(crlf(run_table), "sha256", serialize = FALSE))
  expect_setequal(names(provenance$input_sha256),
                  c("input/sequences.fasta", "parameter.cfg", "PropertyIndices.idx", "groups.gdm", "request/request.idl"))
})

test_that("engine messages, status and missing success lines are failures even with a complete table", {
  expect_refused(raw_run(stderr = "ERROR: Vm is not defined"), "protdcal_engine_failure", "Vm is not defined")
  expect_refused(raw_run(stderr = "java.lang.NullPointerException\n\tat x"), "protdcal_engine_failure", "NullPointer")
  expect_refused(raw_run(log = charToRaw("ERROR: something\r\n")), "protdcal_engine_failure", "something")
  expect_refused(raw_run(log = as.raw(c(0L, 0xf3, 0x41))), "protdcal_engine_failure", "<f3>A")
  for (status in list(1L, 137L, -9L, NA_integer_)) {
    expect_refused(raw_run(status = status), "protdcal_engine_failure", "stopped from outside")
  }
  for (line in c(2L, 4L, 5L)) {
    expect_refused(raw_run(stdout = run_stdout[-line]), "protdcal_engine_failure", trimws(run_stdout[[line]]))
  }
  expect_refused(raw_run(stdout = sub("^3 ", "2 ", run_stdout)), "protdcal_engine_failure", "3 proteins")
  expect_refused(raw_run(stdout = ""), "protdcal_engine_failure")
  error <- expect_refused(raw_run(stderr = "Exception in thread \"main\" java.lang.OutOfMemoryError: Java heap space",
                                  status = 1L), "protdcal_out_of_memory", "limit 512 MB")
  expect_s3_class(error, "protdcal_engine_failure")
  # Blank output is not a message.
  expect_type(reconcile(raw_run(stderr = " \r\n", log = charToRaw("\r\n")))$data, "list")
})

test_that("missing and additional output files are refused", {
  files <- raw_run()$files
  expect_refused(raw_run(files = list()), "protdcal_output_files", "found: none")
  expect_refused(raw_run(files = files[pdc_run_log]), "protdcal_output_files")
  expect_refused(raw_run(files = files[pdc_run_table]), "protdcal_output_files")
  expect_refused(raw_run(files = files[c(pdc_run_log, pdc_run_table)]), "protdcal_output_files", "request_Prot.txt")
  expect_refused(raw_run(files = c(files, list("request/extra.txt" = raw()))), "protdcal_output_files", "extra.txt")
  expect_refused(raw_run(files = stats::setNames(files, c(pdc_run_log, "other/other_Prot.txt", pdc_run_residues))),
                 "protdcal_output_files")
})

test_that("an incomplete residue table is refused (ProtDCal 4.5)", {
  incomplete <- "protdcal_incomplete_output"
  expect_refused(raw_run(residues = aa_bytes(run_residues[-10L])), incomplete, "6 rows for 7 residues")
  expect_refused(raw_run(residues = aa_bytes(run_residues[1:3])), incomplete, "cut or damaged")
  expect_refused(raw_run(residues = crlf(run_residues[1:3])), incomplete, "0 rows for 7 residues")
  expect_refused(raw_run(residues = raw()), incomplete, "cut or damaged")
  expect_refused(raw_run(residues = utils::head(aa_bytes(run_residues), -2L)), incomplete, "cut or damaged")
  expect_refused(raw_run(residues = aa_bytes(run_residues[c(1:3, 5L, 4L, 6:10)])), incomplete, "out of order")
  expect_refused(raw_run(residues = crlf(replace(run_residues, 8L, "b c_A_ALA_1\t71.000\t1.800"))), incomplete)
  expect_refused(raw_run(residues = crlf(replace(run_residues, 8L, "b c_A_GLY_1\t71.000\t1.800\t71.000"))), incomplete)
  expect_refused(raw_run(residues = c(charToRaw(paste0(run_residues[2:3], "\n", collapse = "")), crlf(run_residues[-(1:3)]))), incomplete)
  # CRLF throughout is accepted as well.
  expect_type(reconcile(raw_run(residues = crlf(run_residues)))$residues, "list")
  # The residue table is fingerprinted with the protein table.
  expect_match(reconcile(raw_run())$provenance$residue_sha256, "^[0-9a-f]{64}$")
})

test_that("the residue table is returned with one column per index (ProtDCal 4.5, D054)", {
  residues <- reconcile(raw_run())$residues
  expect_identical(names(residues), c("id", "position", "residue", "Mw_NO", "HP_NO"))
  expect_identical(residues$id, c("a", "a", "a", "a", "b c", "d", "d"))
  expect_identical(residues$position, c(1:4, 1L, 1:2))
  expect_identical(residues$residue, c("A", "C", "D", "E", "A", "G", "G"))
  expect_identical(residues$Mw_NO, c(71, 103, 115, 1129, 71, 57, 57))
  expect_identical(residues$HP_NO[6:7], c(-9999, -0.4))
  expect_identical(reconcile(raw_run(), sentinel = "na")$residues$HP_NO[6:7], c(NA, -0.4))
  # The columns must be those the request gives the engine.
  header <- function(h) aa_bytes(replace(run_residues, 3L, h))
  expect_refused(raw_run(residues = header("AA\tMw_NO\tHP_NO\tHP_NO")), "protdcal_output_error", "instead of Mw_NO, HP_NO, Mw_NO")
  expect_refused(raw_run(residues = header("AA\tMw_AC2\tHP_NO\tMw_NO")), "protdcal_output_error")
  bad <- replace(run_residues, 4L, "a_A_ALA_1\t71,00\t1.800\t71.000")
  expect_refused(raw_run(residues = aa_bytes(bad)), "protdcal_output_error", "The residue table")
})

test_that("incomplete tables are refused with the missing parts named", {
  edit <- function(row, value) replace(run_table, row, value)
  incomplete <- "protdcal_incomplete_output"
  expect_identical(expect_refused(raw_run(run_table[-3L]), incomplete, "missing ids: b c")$differences, list(missing_ids = "b c"))
  expect_refused(raw_run(run_table[-4L]), incomplete, "missing ids: d")
  expect_refused(raw_run(run_table[1L]), incomplete, "missing ids: a, b c, d")
  expect_identical(expect_refused(raw_run(edit(3L, "b c\t71.000\t1.800")), incomplete)$differences, list(malformed_ids = "b c"))
  expect_refused(raw_run(edit(3L, "b c\t71.000\t1.800\t")), "protdcal_output_error")
  expect_refused(raw_run(edit(3L, "b c")), incomplete)
  expect_refused(raw_run(edit(2L, paste0(run_table[[2L]], "\t1.000"))), incomplete, "malformed ids: a")
  expect_refused(raw_run(sub("\t[^\t]*$", "", run_table)), incomplete, "missing descriptors: Mw_NO_PRT_V")
  expect_refused(raw_run(bytes = raw()), incomplete)
  expect_refused(raw_run(bytes = charToRaw("\r\n")), incomplete)
  # Cut at every byte of the last row, including inside its last number.
  complete <- crlf(run_table)
  for (cut in seq_len(nchar(run_table[[4L]]) + 1L)) {
    expect_refused(raw_run(bytes = utils::head(complete, -cut)), "protdcal_output_error")
  }
})

test_that("tables that are complete but not the planned ones are refused", {
  edit <- function(from, to, row) replace(run_table, row, sub(from, to, run_table[[row]], fixed = TRUE))
  mismatch <- "protdcal_output_error"
  error <- expect_refused(raw_run(edit("Mw_NO_PRT_V", "Mw_ES_PRT_V", 1L)), mismatch, "unexpected descriptors: Mw_ES_PRT_V")
  expect_identical(error$differences$missing_descriptors, "Mw_NO_PRT_V")
  expect_refused(raw_run(edit("Mw_NO_PRT_N1\tHP_NO_PRT_N1", "HP_NO_PRT_N1\tMw_NO_PRT_N1", 1L)), mismatch, "schema")
  expect_refused(raw_run(edit("HP_NO_PRT_N1", "Mw_NO_PRT_N1", 1L)), mismatch)
  expect_refused(raw_run(edit("FASTA_NAME", "PDB_NAME", 1L)), mismatch, "identifier column")
  expect_refused(raw_run(run_table[c(1L, 3L, 2L, 4L)]), mismatch, "order")
  expect_refused(raw_run(c(run_table, run_table[[4L]])), mismatch)
  expect_refused(raw_run(c(run_table, "e\t1.000\t1.000\t1.000")), mismatch, "unexpected ids: e")
  expect_refused(raw_run(append(run_table, "", 2L)), mismatch)
  for (token in c("NaN", "Infinity", "NA", "", "500,75", "1.2.3", "0x1F", "1e999", " 1.0")) {
    expect_refused(raw_run(edit("500.750", token, 2L)), mismatch)
  }
  damaged <- crlf(run_table)
  damaged[[60L]] <- as.raw(0L)
  expect_refused(raw_run(bytes = damaged), mismatch, "damaged")
})

test_that("the JAR engine passes the request, its resources and its settings to the plan", {
  sequences <- c(a = "ACDE")
  seen <- NULL
  local_mocked_bindings(
    pdc_fingerprint_engine = function(engine, java) plan_engine(java = java),
    pdc_run_plan = function(plan, sentinel) {
      seen <<- list(plan = plan, sentinel = sentinel)
      columns <- plan$descriptors
      list(data = data.frame(FASTA_NAME = "a", matrix(1, 1L, length(columns), dimnames = list(NULL, columns)),
                             check.names = FALSE),
           raw_tokens = matrix("1.00000", 1L, length(columns), dimnames = list(NULL, columns)),
           residues = NULL, provenance = list(catalog_version = plan$catalog, resources = plan$resources,
                                              limits = plan$limits, input_sha256 = "i", output_sha256 = "o",
                                              residue_sha256 = "r"))
    })
  jar <- pdc_engine_jar(pdc_engine("/e"), java = "/j", decimals = 5, timeout = 9, memory_mb = 99)
  for (tag in c("wCO_NO_PRT_N1", "wCO(Mw)_NO_PRT_N1", "A_NO_PRT_N1", "Vm_NO_PRT_N1")) {
    expect_error(pdc_calculate(sequences, tag, engine = jar), class = "protdcal_error", info = tag)
  }
  expect_null(seen)

  # A project reaches the JAR as its tags.
  project <- pdc_project(indices = "Mw", groups = "PRT", invariants = c("N1", "MI"))
  got <- pdc_calculate(sequences, project = project, engine = jar)
  expect_identical(seen$plan, build_plan(request = list(tags = pdc_project_descriptors(project)),
                                         engine = plan_engine(java = "/j"), decimals = 5, timeout = 9, memory_mb = 99))
  expect_identical(seen$sentinel, "na")
  expect_null(attr(got, "tokens"))
  z <- list(z = custom_property())
  g <- list(g1 = cbind(1, 2))
  got <- pdc_calculate(sequences, "z_ES_g1_MI7", engine = pdc_engine_jar(pdc_engine("/e"), java = "/j", decimals = 5,
                                                                          timeout = 9, memory_mb = 99, tokens = TRUE),
                       properties = z, groups = g, settings = list(geometric_zero = 1, harmonic_zero = 2))
  expect_identical(seen, list(plan = build_plan(request = list(tags = "z_ES_g1_MI7"), engine = plan_engine(java = "/j"),
                                                decimals = 5, geometric_zero = 1, harmonic_zero = 2, properties = z,
                                                groups = g, timeout = 9, memory_mb = 99), sentinel = "na"))
  expect_identical(attr(got, "tokens"), matrix("1.00000", 1L, 1L, dimnames = list("a", "z_ES_g1_MI7")))
  info <- attr(got, "engine")
  expect_identical(info$limits, seen$plan$limits)
  expect_identical(info$resources, seen$plan$resources)
  expect_identical(info$catalog_version, pdc_catalog_version)
  expect_identical(info$runs[[1L]]$residue_sha256, "r")
  expect_error(pdc_engine_jar(pdc_engine("/e"), tokens = NA), class = "protdcal_invalid_argument")
})

test_that("an invalid sentinel policy is refused before anything runs", {
  local_mocked_bindings(pdc_execute_plan = function(...) stop("must not run"))
  for (sentinel in list("zero", NA_character_, c("na", "preserve"), NULL, 1)) {
    expect_error(pdc_run_plan(build_plan(), sentinel), class = "protdcal_invalid_argument")
  }
})

test_that("K is returned unchanged with one classed warning, and only with a verified table (D017, D027)", {
  tags <- c("Mw_NO_PRT_N1", "Mw_NO_PRT_K", "HP_ES_PRT_K", "Mw_NO_PRT_S")
  table <- c(paste(c("FASTA_NAME", tags), collapse = "\t"), "a\t1.000\t-9999\t2,710.363\t0.500",
             "b c\t2.000\t-9999\t-9999\t-9999", "d\t3.000\t-9999\t-9999\t-9999")
  run <- raw_run(table, tags = tags)
  warning <- NULL
  result <- withCallingHandlers(reconcile(run), warning = function(w) {
    expect_null(warning)  # one warning per call, not one per column
    warning <<- w
    invokeRestart("muffleWarning")
  })
  expect_s3_class(warning, "protdcal_kurtosis_warning")
  expect_s3_class(warning, "protdcal_warning")
  expect_identical(warning$descriptors, c("Mw_NO_PRT_K", "HP_ES_PRT_K"))
  expect_match(conditionMessage(warning), "not a kurtosis (Mw_NO_PRT_K, HP_ES_PRT_K)", fixed = TRUE)
  expect_match(conditionMessage(warning), "1,292 residues", fixed = TRUE)
  expect_identical(result$data$HP_ES_PRT_K, c(2710.363, -9999, -9999))
  expect_identical(unname(result$raw_tokens[, "HP_ES_PRT_K"]), c("2,710.363", "-9999", "-9999"))
  # The same table without K, and S alone, give no warning.
  expect_no_warning(reconcile(raw_run()))
  mw_only <- c(run_residues[1:2], sub("\t[^\t]*\t[^\t]*$", "", run_residues[-(1:2)]))
  expect_no_warning(reconcile(raw_run(sub("\t[^\t]*\t[^\t]*(\t[^\t]*)$", "\\1", table), tags = tags[c(1, 4)],
                                      residues = aa_bytes(mw_only))))
  # Silencing it by class leaves the result identical.
  expect_identical(suppressWarnings(reconcile(run), classes = "protdcal_kurtosis_warning")$data, result$data)
  # A refused run is an error only.
  expect_no_warning(expect_error(reconcile(raw_run(table, stderr = "ERROR: x", tags = tags)), class = "protdcal_run_error"))
  # Projects are expanded first; long lists are shortened in the message.
  project <- build_plan(request = list(indices = c("Mw", "HP", "Z1"), groups = c("PRT", "NPR"), invariants = c("K", "S"),
                                       modifier = "NO", bins = 50))
  expect_warning(pdc_warn_kurtosis(project$descriptors), "Mw_NO_PRT_K, Mw_NO_NPR_K, HP_NO_PRT_K and 3 more",
                 fixed = TRUE, class = "protdcal_kurtosis_warning")
  expect_no_warning(pdc_warn_kurtosis(c("Mw_NO_PRT_S", "K_NO_PRT_N1", "Mw_NO_PRT_MI5")))
})
