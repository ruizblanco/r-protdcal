# The native sequence execution contract of the JAR.
#
# Every expectation below records an observation of ONE characterized JAR
# (native_characterized_jar_sha256) on small FASTA fixtures. They are the
# evidence a future runner must honour -- chiefly that the engine's exit status
# and "concluded correctly" banner say nothing about descriptor or input
# failures -- and are not claims about other ProtDCal builds or platforms.
# All runs use disposable workspaces; the external installation is never used
# as a working directory. No 3D or weighted configuration is executed.

alpha_beta <- c(">protein_alpha", "ACDEFGHIKLMNPQRSTVWY", ">protein_beta", "AAAAAGGGGG")

# Strip the "Mon 21 December 2026 04:27:16:243 PM " timestamp prefix.
native_error_messages <- function(lines) {
  lines <- grep(" ERROR ", lines, value = TRUE, fixed = TRUE)
  trimws(sub("^.* [AP]M ERROR ", "", lines))  # the engine pads some messages with a space
}

test_that("contract observations are tied to the characterized JAR fingerprint", {
  env <- native_contract_environment()
  expect_identical(digest::digest(env$jar, algo = "sha256", file = TRUE), native_characterized_jar_sha256)
  evidence <- pdc_registry()$evidence_jar_sha256
  expect_true(all(evidence[!is.na(evidence)] == native_characterized_jar_sha256))
})

test_that("exit status and completion banner do not reveal rejected descriptors", {
  env <- native_contract_environment()
  ws <- native_workspace(env, fasta = alpha_beta,
                         idl = c("Mw_NO_ALA_N1", "FOO_NO_PRT_N1", "HP_NO_PRT_Ar"))
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  out <- native_outputs(ws)
  expect_false(isTRUE(result$timeout))
  expect_identical(result$status, 0L)
  expect_true(native_banner(result))
  # Failure is visible only on stderr and in the per-run log, never in status.
  stderr <- native_nonblank(result$stderr)
  expect_identical(native_error_messages(stderr),
                   c("The index FOO is not defined for sequences",
                     "The descriptor FOO_NO_PRT_N1 contains errors."))
  expect_identical(native_error_messages(out$log), native_error_messages(stderr))
  # The bad column vanishes silently; survivors keep IDL order.
  expect_identical(native_header(out$prot), c("FASTA_NAME", "Mw_NO_ALA_N1", "HP_NO_PRT_Ar"))
  table <- native_read(out$prot, expected_descriptors = c("Mw_NO_ALA_N1", "HP_NO_PRT_Ar"))
  expect_identical(table$data$FASTA_NAME, c("protein_alpha", "protein_beta"))
  # A caller comparing requested to actual labels is the only way to notice.
  expect_identical(setdiff(c("Mw_NO_ALA_N1", "FOO_NO_PRT_N1", "HP_NO_PRT_Ar"), names(table$data)),
                   "FOO_NO_PRT_N1")
  # The engine also drops an empty timestamped log in the working directory.
  expect_length(list.files(ws$root, pattern = "\\.log$"), 1L)
  expect_identical(file.size(list.files(ws$root, pattern = "\\.log$", full.names = TRUE)), 0)
})

test_that("an IDL with no accepted descriptor yields an empty table and still exits 0", {
  env <- native_contract_environment()
  for (idl in list("FOO_NO_PRT_N1", raw())) {
    ws <- native_workspace(env, fasta = alpha_beta, idl = idl)
    result <- native_run_idl(ws)
    out <- native_outputs(ws)
    expect_identical(result$status, 0L)
    expect_true(native_banner(result))
    expect_match(result$stderr, "There are not indices defined in the a.idl", fixed = TRUE)
    if (!is.na(out$prot)) {
      expect_identical(out$prot_size, 0)
      expect_error(native_read(out$prot), class = "protdcal_output_error")
    }
    unlink(ws$root, recursive = TRUE)
  }
})

test_that("IDL tag forms: only index-first, suffix-complete, case-exact tags are honoured", {
  env <- native_contract_environment()
  honoured <- c("Mw_NO_ALA_N1", "Mw_NO_PRT_MI25", "Mw_NO_PRT_MI100", "Mw_ES_PRT_N1")
  # Dropped with an ERROR naming the tag.
  dropped <- c("PRT_Mw_NO_N1", "PRT_Mw_NO__N1", "Mw_NO__PRT_N1", "mw_NO_PRT_N1", "Mw_no_PRT_N1",
               "Mw_XX_PRT_N1", "Mw_NO_PRT_N1_X", "Mw_PRT_N1", "Mw_NO_PRT_N150", "Vm_NO_PRT_N1")
  # The ES tag goes last: an ES tag directly before an undefined-index tag is rewritten.
  requested <- c(honoured[[1L]], dropped[1:5], "Mw_NO_PRT_MI", dropped[6:10], honoured[2:4])
  ws <- native_workspace(env, fasta = alpha_beta, idl = requested)
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  out <- native_outputs(ws)
  expect_identical(result$status, 0L)
  expect_true(native_banner(result))
  # A bare MI is not dropped: the engine substitutes the configured bin count
  # (parameter.cfg intervals=50) and renames the column, after logging an error.
  expect_identical(native_header(out$prot),
                   c("FASTA_NAME", "Mw_NO_ALA_N1", "Mw_NO_PRT_MI50", "Mw_NO_PRT_MI25",
                     "Mw_NO_PRT_MI100", "Mw_ES_PRT_N1"))
  expect_match(result$stderr, "Parsing the parameter for procedural invariant tag MI", fixed = TRUE)
  for (tag in dropped) {
    expect_match(result$stderr, paste0("The descriptor ", tag, " contains errors."),
                 fixed = TRUE, info = tag)
  }
  expect_false(any(c("Mw_NO_PRT_MI", dropped) %in% native_header(out$prot)))
  # The JAR plan refuses forms the engine drops or silently rewrites, naming
  # the reason, and the package's IDL reader and writer refuse them as well.
  path <- tempfile(fileext = ".idl")
  on.exit(unlink(path), add = TRUE)
  for (tag in c("PRT_Mw_NO_N1", "Mw_NO_PRT_MI", "Mw_NO_PRT_SI", "Mw_NO_PRT_TI")) {
    expect_error(pdc_plan_tags(tag, list()), class = "protdcal_unsupported_tag_form", info = tag)
    expect_error(pdc_idl_write(tag, path), class = "protdcal_error", info = tag)
    writeLines(tag, path)
    expect_error(pdc_idl_read(path), class = "protdcal_error", info = tag)
  }
  for (tag in c("PRT_Mw_NO__N1", "Mw_NO__PRT_N1", "mw_NO_PRT_N1", "Mw_no_PRT_N1", "Mw_XX_PRT_N1",
                "Mw_NO_PRT_N1_X", "Mw_PRT_N1", "Mw_NO_PRT_N150")) {
    expect_error(pdc_idl_write(tag, path), class = "protdcal_error", info = tag)
    expect_error(pdc_plan_tags(tag, list()), class = "protdcal_error", info = tag)
  }
  expect_silent(pdc_idl_write(honoured, path))
  expect_identical(pdc_idl_read(path), honoured)
  # Vm is dropped by this engine yet is semantically cataloged: detecting it is a
  # runner (expected-versus-actual) responsibility, not a parser one.
  expect_identical(pdc_parse_tag("Vm_NO_PRT_N1")$index, "Vm")
})

test_that("an undefined-index NO tag after an ES tag silently turns that ES column into a NO column", {
  env <- native_contract_environment()
  run <- function(tags) {
    ws <- native_workspace(env, fasta = alpha_beta, idl = tags)
    on.exit(unlink(ws$root, recursive = TRUE))
    native_run_idl(ws)
    native_read(native_outputs(ws)$prot)
  }
  # Independent: the NO value of alanine is its mass, 71. The ES value is not
  # independently derived here (observed 46.29).
  alone <- run("Mw_ES_ALA_N1")
  expect_equal(alone$data$Mw_ES_ALA_N1[[1L]], 46.29)
  expect_equal(run("Mw_NO_ALA_N1")$data$Mw_NO_ALA_N1[[1L]], 71)
  for (undefined in c("Vm_NO_PRT_N1", "FOO_NO_PRT_N1", "mw_NO_PRT_N1")) {
    rewritten <- run(c("Mw_ES_ALA_N1", undefined))
    # Neither a column nor a value for the request survives: label AND number change.
    expect_identical(names(rewritten$data), c("FASTA_NAME", "Mw_NO_ALA_N1"), info = undefined)
    expect_equal(rewritten$data$Mw_NO_ALA_N1[[1L]], 71, info = undefined)
  }
  # Only the tag adjacent to the offender is affected. It takes the offender's modifier, so an
  # ES-modified offender leaves an ES tag unchanged (general rule: test-jar-native-parameters.R).
  partial <- run(c("Mw_ES_ALA_N1", "Mw_ES_PRT_N1", "FOO_NO_PRT_N1"))
  expect_identical(names(partial$data), c("FASTA_NAME", "Mw_ES_ALA_N1", "Mw_NO_PRT_N1"))
  expect_identical(names(run(c("Mw_ES_ALA_N1", "FOO_ES_PRT_N1"))$data), c("FASTA_NAME", "Mw_ES_ALA_N1"))
  expect_identical(names(run(c("FOO_NO_PRT_N1", "Mw_ES_ALA_N1"))$data), c("FASTA_NAME", "Mw_ES_ALA_N1"))
  # Hence a runner must require the output header to equal the requested labels exactly.
  expect_false(identical(c("Mw_ES_ALA_N1", "Vm_NO_PRT_N1"), names(rewritten$data)[-1L]))
})

test_that("IDL file formatting: what the engine tolerates and what it drops", {
  env <- native_contract_environment()
  b <- charToRaw
  both <- c("Mw_NO_PRT_N1", "Mw_NO_PRT_N2")
  # logged: the engine wrote an ERROR; read: the tags the package reads from the file.
  cases <- list(
    list(name = "LF", bytes = b("Mw_NO_PRT_N1\nMw_NO_PRT_N2\n"), columns = both, logged = FALSE, read = both),
    list(name = "CRLF", bytes = b("Mw_NO_PRT_N1\r\nMw_NO_PRT_N2\r\n"), columns = both, logged = FALSE, read = both),
    list(name = "no final newline", bytes = b("Mw_NO_PRT_N1\nMw_NO_PRT_N2"), columns = both, logged = FALSE, read = both),
    list(name = "trailing space", bytes = b("Mw_NO_PRT_N1 \nMw_NO_PRT_N2\n"), columns = both, logged = FALSE, read = both),
    list(name = "blank line", bytes = b("Mw_NO_PRT_N1\n\nMw_NO_PRT_N2\n"), columns = both, logged = TRUE, read = both),
    list(name = "trailing blank lines", bytes = b("Mw_NO_PRT_N1\nMw_NO_PRT_N2\n\n\n"), columns = both, logged = TRUE, read = both),
    list(name = "leading space", bytes = b(" Mw_NO_PRT_N1\nMw_NO_PRT_N2\n"), columns = both[[2L]], logged = TRUE, read = both),
    list(name = "UTF-8 BOM", bytes = c(as.raw(c(0xef, 0xbb, 0xbf)), b("Mw_NO_PRT_N1\nMw_NO_PRT_N2\n")),
         columns = both[[2L]], logged = TRUE, read = both),
    list(name = "comment line", bytes = b("# comment\nMw_NO_PRT_N1\n"), columns = both[[1L]], logged = TRUE, read = both[[1L]])
  )
  for (case in cases) {
    ws <- native_workspace(env, fasta = alpha_beta, idl = case$bytes)
    result <- native_run_idl(ws)
    out <- native_outputs(ws)
    expect_identical(result$status, 0L, info = case$name)
    expect_identical(native_header(out$prot), c("FASTA_NAME", case$columns), info = case$name)
    expect_identical(length(native_error_messages(native_nonblank(result$stderr))) > 0L, case$logged, info = case$name)
    # The package reads the tags that were meant (blank and comment lines,
    # spaces and a BOM are ignored). It never hands a user's file to the
    # engine: the JAR plan writes its own, one tag per line without a BOM, so
    # the engine calculates every tag read.
    expect_identical(pdc_idl_read(file.path(ws$root, "idl", "a.idl")), case$read, info = case$name)
    unlink(ws$root, recursive = TRUE)
  }
})

test_that("a duplicated IDL tag yields duplicated columns the package refuses to read", {
  env <- native_contract_environment()
  ws <- native_workspace(env, fasta = alpha_beta, idl = c("Mw_NO_ALA_N1", "Mw_NO_ALA_N1"))
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  out <- native_outputs(ws)
  expect_identical(native_header(out$prot), c("FASTA_NAME", "Mw_NO_ALA_N1", "Mw_NO_ALA_N1"))
  expect_error(native_read(out$prot), class = "protdcal_output_error")
  expect_error(pdc_idl_read(file.path(ws$root, "idl", "a.idl")), class = "protdcal_duplicate_descriptor")
})

test_that("IDL output keeps the IDL's column order and the FASTA's row order", {
  env <- native_contract_environment()
  tags <- c("HP_NO_PRT_Ar", "Mw_NO_ALA_N1", "Z1_NO_PRT_Ar", "Mw_NO_PRT_N1")
  ws <- native_workspace(env, fasta = alpha_beta, idl = tags)
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  table <- native_read(native_outputs(ws)$prot, expected_descriptors = tags,
                       expected_ids = c("protein_alpha", "protein_beta"),
                       expected_id_column = "FASTA_NAME")
  expect_identical(result$stderr, "")
  # Independent values: alanine has mass 71 and hydrophobicity 1.8 in these fixtures.
  expect_equal(table$data$Mw_NO_ALA_N1, c(71, 355))
  # Kyte-Doolittle values of the 20 residues sum to -9.8; beta has 5 x 1.8 and 5 x -0.4.
  expect_equal(table$data$HP_NO_PRT_Ar, c(-9.8 / 20, (5 * 1.8 - 5 * 0.4) / 10))
  expect_error(native_read(native_outputs(ws)$prot, expected_descriptors = rev(tags)),
               class = "protdcal_output_error")
})

test_that("clean FASTA variants: verbatim headers, wrapped lines, blank lines, ambiguity codes", {
  env <- native_contract_environment()
  header <- "sp|P12345|NAME_HUMAN Some protein  OS=Homo"
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1",
                         fasta = c(paste0(">", header), "ACDE", "FGHI", "", ">px", "ACXDE",
                                   ">pu", "AUA", ">pb", "ABA"))
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  expect_identical(result$stderr, "")
  expect_match(result$stdout, "4 proteins will be processed", fixed = TRUE)
  table <- native_read(native_outputs(ws)$prot, expected_id_column = "FASTA_NAME",
                       expected_ids = c(header, "px", "pu", "pb"))
  # ACDEFGHI = 71+103+115+129+147+57+137+113, wrapped over two lines.
  expect_equal(table$data$Mw_NO_PRT_N1[[1L]], 872)
  # Observed (not independently derived): X contributes 0; B is the D/N mean.
  expect_equal(table$data$Mw_NO_PRT_N1[2:4], c(418, 310, 256.5))
  # CRLF input is accepted and not carried into identifiers.
  ws2 <- native_workspace(env, idl = "Mw_NO_PRT_N1",
                          fasta = charToRaw(">c1\r\nACDE\r\n>c2\r\nAAAA\r\n"))
  on.exit(unlink(ws2$root, recursive = TRUE), add = TRUE)
  native_run_idl(ws2)
  crlf <- native_read(native_outputs(ws2)$prot, expected_ids = c("c1", "c2"))
  expect_equal(crlf$data$Mw_NO_PRT_N1, c(418, 284))
})

test_that("invalid sequence records abort the run, dropping them and every later record", {
  env <- native_contract_environment()
  defects <- list(lowercase = "aaaa", digit = "AC1DE", gap = "AC-DE", stop_codon = "AC*DE")
  for (name in names(defects)) {
    ws <- native_workspace(env, idl = "Mw_NO_PRT_N1",
                           fasta = c(">good1", "ACDE", ">bad", defects[[name]], ">good2", "AAAA"))
    result <- native_run_idl(ws)
    out <- native_outputs(ws)
    expect_identical(result$status, 0L, info = name)
    expect_true(native_banner(result), info = name)
    expect_match(result$stdout, "3 proteins will be processed", fixed = TRUE, info = name)
    expect_match(result$stderr, "java.lang.NullPointerException", fixed = TRUE, info = name)
    expect_match(result$stderr, "ProteinSequenceBuilderTool.createProtein", fixed = TRUE, info = name)
    expect_length(native_error_messages(out$log), 0L)  # the per-run log records nothing here
    table <- native_read(out$prot)
    # Declared 3 proteins, delivered 1: row-count reconciliation is mandatory.
    expect_identical(table$data$FASTA_NAME, "good1", info = name)
    unlink(ws$root, recursive = TRUE)
  }
})

test_that("a header with trailing whitespace aborts like a bad sequence; a tab corrupts the row", {
  env <- native_contract_environment()
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1", fasta = c(">good1", "ACDE", ">bad ", "AAAA", ">good2", "AAAA"))
  result <- native_run_idl(ws)
  expect_identical(result$status, 0L)
  expect_true(native_banner(result))
  expect_match(result$stderr, "FASTAReader.configurePolymer", fixed = TRUE)
  expect_identical(native_read(native_outputs(ws)$prot)$data$FASTA_NAME, "good1")
  unlink(ws$root, recursive = TRUE)
  # When the first record is the bad one the table holds only a header (here
  # without a line terminator) and the package reader refuses it.
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1", fasta = c(">bad ", "AAAA", ">good", "AAAA"))
  native_run_idl(ws)
  out <- native_outputs(ws)
  expect_identical(native_header(out$prot), c("FASTA_NAME", "Mw_NO_PRT_N1"))
  expect_identical(out$prot_size, as.numeric(nchar("FASTA_NAME\tMw_NO_PRT_N1")))
  expect_error(native_read(out$prot), class = "protdcal_output_error")
  unlink(ws$root, recursive = TRUE)
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1", fasta = c(">a\tb", "ACDEFG", ">c", "AAAA"))
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  native_run_idl(ws)
  lines <- readLines(native_outputs(ws)$prot, warn = FALSE)
  expect_identical(lines[[2L]], "a\tb\t622.000")  # three fields under a two-column header
  expect_error(native_read(native_outputs(ws)$prot), class = "protdcal_output_error")
})

test_that("duplicate FASTA identifiers repeat the FIRST record's numbers for every later one", {
  env <- native_contract_environment()
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1", fasta = c(">dup", "ACDEFG", ">dup", "AAAA", ">other", "AAAA"))
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  lines <- readLines(native_outputs(ws)$prot, warn = FALSE)
  expect_identical(result$stderr, "")
  expect_match(result$stdout, "3 proteins will be processed", fixed = TRUE)
  # Independent: ACDEFG = 71+103+115+129+147+57 = 622 but AAAA = 4 x 71 = 284.
  # Results are keyed by identifier, so the second "dup" silently carries 622, a wrong value.
  expect_identical(lines[-1L], c("dup\t622.000", "dup\t622.000", "other\t284.000"))
  expect_error(native_read(native_outputs(ws)$prot), class = "protdcal_output_error")
})

test_that("input discovery: .fasta/.FASTA/.txt are read; .fa, .faa and subdirectories are not", {
  env <- native_contract_environment()
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1", files = list(
    `a.fasta` = c(">pa", "GGGG"), `b.fasta` = c(">pb", "AAAA"), `w.FASTA` = c(">pupper", "DDDD"),
    `y.txt` = c(">ptxt", "GGGG"), `x.fa` = c(">pfa", "AAAA"), `z.faa` = c(">pfaa", "CCCC"),
    `sub/s.fasta` = c(">psub", "AAAA")))
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  table <- native_read(native_outputs(ws)$prot)
  expect_match(result$stdout, "4 proteins will be processed", fixed = TRUE)
  # Row order across files is a directory-listing artifact: compare as a set.
  expect_setequal(table$data$FASTA_NAME, c("pa", "pb", "pupper", "ptxt"))
  expect_identical(result$stderr, "")
})

test_that("an empty or header-less FASTA never yields a trustworthy table", {
  env <- native_contract_environment()
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1", fasta = raw())
  result <- native_run_idl(ws)
  expect_identical(result$status, 0L)
  expect_true(native_banner(result))
  expect_match(result$stderr, "FASTAReader.createMultiSequences", fixed = TRUE)
  expect_true(is.na(native_outputs(ws)$prot))
  unlink(ws$root, recursive = TRUE)
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1", fasta = c("ACDEFG", "AAAA"))
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  out <- native_outputs(ws)
  expect_match(result$stdout, "0 proteins will be processed", fixed = TRUE)
  expect_identical(native_header(out$prot), c("FASTA_NAME", "Mw_NO_PRT_N1"))
  expect_error(native_read(out$prot), class = "protdcal_output_error")
})

test_that("identifier bytes pass through the engine unchanged on this platform", {
  skip_if_not(.Platform$OS.type == "windows", "Byte pass-through was characterized on Windows only")
  env <- native_contract_environment()
  utf8 <- c(charToRaw(">prot"), as.raw(c(0xc3, 0xa9)), charToRaw("ina\nACDE\n"))
  ws <- native_workspace(env, idl = "Mw_NO_PRT_N1", fasta = utf8)
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  native_run_idl(ws)
  path <- native_outputs(ws)$prot
  bytes <- readBin(path, "raw", file.size(path))
  expect_true(all(as.raw(c(0xc3, 0xa9)) %in% bytes))
  # Output is CRLF-terminated without a BOM, whatever the platform default.
  expect_false(identical(bytes[1:3], as.raw(c(0xef, 0xbb, 0xbf))))
  expect_identical(bytes[length(bytes) - 1:0], as.raw(c(0x0d, 0x0a)))
})

test_that("resources are read from the working directory, never from beside the JAR", {
  env <- native_contract_environment()
  tags <- "Mw_NO_PRT_Ar"
  ws <- native_workspace(env, fasta = alpha_beta, idl = tags)
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  baseline <- native_run_idl(ws)
  expect_identical(baseline$stderr, "")
  expect_identical(unname(native_read(native_outputs(ws)$prot)$raw_tokens[, 1L]), c("118.750", "64.000"))

  # Working directory without any resource: defaults load, resources are
  # reported missing on stderr, yet the run still exits 0 with a banner.
  bare <- file.path(ws$root, "bare")
  dir.create(bare)
  unlink(file.path(ws$root, "out"), recursive = TRUE)
  dir.create(file.path(ws$root, "out"))
  result <- native_run_idl(ws, wd = bare)
  expect_identical(result$status, 0L)
  expect_true(native_banner(result))
  expect_match(result$stdout, "The parameter file is not found. The default configuration will be load.", fixed = TRUE)
  expect_identical(native_error_messages(native_nonblank(result$stderr)),
                   c("The group definition file is missing", "The PropertyIndices file is missing"))
  fallback <- native_read(native_outputs(ws)$prot, expected_descriptors = tags)
  expect_identical(unname(fallback$raw_tokens[, 1L]), c("118.75", "64.0"))  # unformatted doubles
  expect_equal(fallback$data$Mw_NO_PRT_Ar, c(118.75, 64))

  # parameter.cfg beside the JAR (decimals=5) is ignored; the working directory's (1) wins.
  config <- readLines(file.path(ws$root, "parameter.cfg"))
  writeLines(sub("decimalNumbers=3", "decimalNumbers=5", config, fixed = TRUE), file.path(ws$root, "parameter.cfg"))
  unlink(file.path(ws$root, "out"), recursive = TRUE)
  dir.create(file.path(ws$root, "out"))
  jar_only <- native_run_idl(ws, wd = bare)
  expect_match(jar_only$stdout, "default configuration will be load", fixed = TRUE)
  expect_identical(unname(native_read(native_outputs(ws)$prot)$raw_tokens[, 1L]), c("118.75", "64.0"))
  writeLines(sub("decimalNumbers=3", "decimalNumbers=1", config, fixed = TRUE), file.path(bare, "parameter.cfg"))
  unlink(file.path(ws$root, "out"), recursive = TRUE)
  dir.create(file.path(ws$root, "out"))
  wd_wins <- native_run_idl(ws, wd = bare)
  expect_match(wd_wins$stdout, "Parameters configuration has been loaded correctly.", fixed = TRUE)
  expect_identical(unname(native_read(native_outputs(ws)$prot)$raw_tokens[, 1L]), c("118.8", "64.0"))
})

test_that("relative paths resolve against the working directory", {
  env <- native_contract_environment()
  ws <- native_workspace(env, fasta = alpha_beta, idl = "Mw_NO_PRT_N1")
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_exec(ws, c("-f", "fasta", "-i", "input", "-x", "idl", "-o", "out"))
  expect_identical(result$stderr, "")
  expect_equal(native_read(native_outputs(ws)$prot)$data$Mw_NO_PRT_N1, c(2375, 640))
})

test_that("several IDL files get separate result directories; other extensions are ignored", {
  env <- native_contract_environment()
  ws <- native_workspace(env, fasta = alpha_beta, idl = "Mw_NO_PRT_N1")
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  writeLines("Mw_NO_PRT_N2", file.path(ws$root, "idl", "b.idl"))
  writeLines("Mw_NO_PRT_N3", file.path(ws$root, "idl", "ignored.txt"))
  writeLines("Mw_NO_PRT_Ar", file.path(ws$root, "idl", "d e.idl"))
  result <- native_run_idl(ws)
  expect_match(result$stdout, "There are 3 IDL projects.", fixed = TRUE)
  expect_setequal(list.files(file.path(ws$root, "out")), c("a", "b", "d e"))
  expect_identical(native_header(native_outputs(ws, "d e")$prot), c("FASTA_NAME", "Mw_NO_PRT_Ar"))
  expect_identical(native_header(native_outputs(ws, "b")$prot), c("FASTA_NAME", "Mw_NO_PRT_N2"))
})

test_that("a failing re-run into a used output directory leaves the previous table in place", {
  env <- native_contract_environment()
  ws <- native_workspace(env, fasta = alpha_beta, idl = "Mw_NO_PRT_N1")
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  native_run_idl(ws)
  first <- native_read(native_outputs(ws)$prot)
  # A successful re-run overwrites in place...
  writeLines("Mw_NO_PRT_N2", file.path(ws$root, "idl", "a.idl"))
  native_run_idl(ws)
  expect_identical(native_header(native_outputs(ws)$prot), c("FASTA_NAME", "Mw_NO_PRT_N2"))
  # ...but a failed one leaves stale results that look like a success.
  writeBin(raw(), file.path(ws$root, "input", "in.fasta"))
  failed <- native_run_idl(ws)
  expect_identical(failed$status, 0L)
  expect_true(native_banner(failed))
  expect_match(failed$stderr, "NullPointerException", fixed = TRUE)
  stale <- native_read(native_outputs(ws)$prot)
  expect_identical(names(stale$data), c("FASTA_NAME", "Mw_NO_PRT_N2"))
  expect_identical(first$data$FASTA_NAME, stale$data$FASTA_NAME)
})

test_that("project mode: unknown identifiers are dropped and column labels depend on outputOrder", {
  env <- native_contract_environment()
  ws <- native_workspace(env, fasta = alpha_beta)
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  run <- function(options, ..., name = "p") {
    unlink(file.path(ws$root, "out"), recursive = TRUE)
    dir.create(file.path(ws$root, "out"))
    path <- native_write_project(ws, options = options, name = name, ...)
    result <- native_run_project(ws)
    out <- native_outputs(ws, name)
    # Read now: the next run reuses this output path.
    table <- if (!is.na(out$prot)) native_read(out$prot) else NULL
    list(path = path, result = result, out = out, table = table, header = if (!is.na(out$prot)) native_header(out$prot))
  }
  indices <- c("Mw", "HP"); groups <- c("ALA", "PRT"); invariants <- c("N1", "Ar")
  true_labels <- c("Mw_NO_ALA_N1", "Mw_NO_PRT_N1", "Mw_NO_PRT_Ar", "HP_NO_ALA_N1", "HP_NO_PRT_N1", "HP_NO_PRT_Ar")
  false_labels <- c("ALA_Mw_NO__N1", "ALA_HP_NO__N1", "PRT_Mw_NO__N1", "PRT_Mw_NO__Ar", "PRT_HP_NO__N1", "PRT_HP_NO__Ar")
  ordered <- run("3,0,0,-1,fasta,true", indices = indices, groups = groups, invariants = invariants)
  expect_identical(ordered$result$stderr, "")
  expect_identical(ordered$header, c("FASTA_NAME", true_labels))
  grouped <- run("3,0,0,-1,fasta,false", indices = indices, groups = groups, invariants = invariants)
  expect_identical(grouped$header, c("FASTA_NAME", false_labels))
  # The two label systems describe the same numbers in a different order, and
  # group-major labels are not valid IDL tags (see the IDL tag-form test).
  a <- ordered$table$data
  g <- grouped$table$data
  expect_equal(a[["Mw_NO_ALA_N1"]], g[["ALA_Mw_NO__N1"]])
  expect_equal(a[["HP_NO_PRT_Ar"]], g[["PRT_HP_NO__Ar"]])
  expect_equal(a[["Mw_NO_PRT_N1"]], c(2375, 640))
  expect_error(pdc_idl_write(false_labels[[1L]], tempfile(fileext = ".idl")), class = "protdcal_error")
  # Residue groups yield only N1-N3: Ar for ALA is absent from both orders.
  expect_false(any(c("Mw_NO_ALA_Ar", "ALA_Mw_NO__Ar") %in% c(names(a), names(g))))

  # Precision comes from the project (decimals); 0 yields integers and "-0".
  rounded <- run("0,0,0,-1,fasta,true", indices = indices, groups = groups, invariants = invariants)
  tokens <- rounded$table$raw_tokens
  expect_identical(unname(tokens[1L, ]), c("71", "2,375", "119", "2", "-10", "-0"))
  expect_equal(as.numeric(as.matrix(rounded$table$data[1L, -1L])), c(71, 2375, 119, 2, -10, 0))
  precise <- run("6,0,0,-1,fasta,true", indices = "Mw", groups = "PRT", invariants = "Ar")
  expect_identical(unname(precise$table$raw_tokens[, 1L]), c("118.750000", "64.000000"))

  # Unknown IDs: logged, dropped, status 0; the package reader refuses the project.
  bad <- run("3,0,0,-1,fasta,true", indices = c("FOO", "Mw"), groups = c("XYZ", "PRT"), invariants = c("ZZ", "N1"))
  expect_identical(bad$result$status, 0L)
  expect_identical(bad$header, c("FASTA_NAME", "Mw_NO_PRT_N1"))
  expect_identical(native_error_messages(native_nonblank(bad$result$stderr)),
                   c("the index FOO is not defined in this ProtDCal version",
                     "the group XYZ is not valid",
                     "the procedural invariant ZZ is not valid"))
  expect_error(pdc_project_read(bad$path), class = "protdcal_descriptor_error")
  # datasetType only distinguishes `pdb`: every other token read the FASTA files.
  for (token in c("fasta", "true", "false", "FASTA", "1", "0")) {
    other <- run(paste0("3,0,0,-1,", token, ",true"))
    expect_identical(other$header, c("FASTA_NAME", "Mw_NO_PRT_N1"), info = token)
  }
})

test_that("project mode: infrastructure failures all exit 0 and may leave no table", {
  env <- native_contract_environment()
  fresh <- function() native_workspace(env, fasta = alpha_beta)
  # Missing input directory in the project.
  ws <- fresh()
  native_write_project(ws, input = file.path(ws$root, "missing"))
  result <- native_run_project(ws)
  expect_identical(result$status, 0L)
  expect_true(native_banner(result))
  expect_match(result$stderr, "The project p can't not be executed because the input address is wrong", fixed = TRUE)
  expect_true(is.na(native_outputs(ws, "p")$prot))
  unlink(ws$root, recursive = TRUE)
  # datasetType pdb with only FASTA available is the same failure.
  ws <- fresh()
  native_write_project(ws, options = "3,0,0,-1,pdb,true")
  result <- native_run_project(ws)
  expect_match(result$stderr, "input address is wrong", fixed = TRUE)
  expect_identical(result$status, 0L)
  expect_true(is.na(native_outputs(ws, "p")$prot))
  unlink(ws$root, recursive = TRUE)
  # Missing project directory.
  ws <- fresh()
  result <- native_run_project(ws, project_dir = file.path(ws$root, "no-projects"))
  expect_identical(result$status, 0L)
  expect_true(native_banner(result))
  expect_match(result$stderr, "StringIndexOutOfBoundsException", fixed = TRUE)
  unlink(ws$root, recursive = TRUE)
  # Empty project directory: zero projects, no output, success banner.
  ws <- fresh()
  dir.create(file.path(ws$root, "empty-projects"))
  result <- native_run_project(ws, project_dir = file.path(ws$root, "empty-projects"))
  expect_identical(result$status, 0L)
  expect_match(result$stdout, "There are 0 projects.", fixed = TRUE)
  expect_length(list.files(file.path(ws$root, "out")), 0L)
  unlink(ws$root, recursive = TRUE)
  # A missing -o directory is created recursively and the run succeeds.
  ws <- fresh()
  native_write_project(ws)
  nested <- file.path(ws$root, "does", "not", "exist")
  result <- native_run_project(ws, output_dir = nested)
  expect_identical(result$stderr, "")
  expect_true(file.exists(file.path(nested, "p", "p_Prot.txt")))
  unlink(ws$root, recursive = TRUE)
  # Omitting -p/-o starts the GUI path. With the GUI libraries it fails headless
  # yet still exits 0; without them (the layout of protdcaljar) it stops at the
  # missing help system with status 1. The wrapper always gives -p or -o.
  ws <- fresh()
  result <- native_exec(ws, character())
  expect_match(result$stdout, "Starting GUI mode", fixed = TRUE)
  if (file.exists(file.path(dirname(env$jar), "lib", "jh.jar"))) {
    expect_identical(result$status, 0L)
    expect_match(result$stderr, "HeadlessException", fixed = TRUE)
  } else {
    expect_identical(result$status, 1L)
    expect_match(result$stderr, "NoClassDefFoundError: javax/help/HelpSetException", fixed = TRUE)
  }
  unlink(ws$root, recursive = TRUE)
})

test_that("real undefined statistics are emitted as the bare token -9999, with -0 and grouped digits", {
  env <- native_contract_environment()
  indices <- c("Mw", "HP", "Z1", "Gw(U)", "Gs(U)", "W(U)", "L1-9", "DHf", "Xi", "Pa", "IP")
  invariants <- c("N1", "N2", "N3", "Ar", "P2", "P3", "M", "G", "V", "CV", "Q3", "S", "RA", "MN", "K",
                  "Q1", "MX", "DE", "Q2", "I50", "SI50", "MI50", "TI50")
  tags <- as.vector(outer(indices, invariants, function(i, v) paste(i, "NO", "PRT", v, sep = "_")))
  ws <- native_workspace(env, idl = tags,
                         fasta = c(">one", "A", ">two", "AA", ">three", "AAAAAAAA",
                                   ">mixed", "ACDEFGHIKLMNPQRSTVWY"))
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  result <- native_run_idl(ws)
  expect_identical(result$stderr, "")
  table <- native_read(native_outputs(ws)$prot, expected_descriptors = tags,
                       expected_ids = c("one", "two", "three", "mixed"))
  expect_length(tags, 253L)
  # Independent: n copies of alanine (71) sum to 71 * n.
  expect_equal(table$data$Mw_NO_PRT_N1, c(71, 142, 568, 2375))
  # Variance of one observation is undefined (sentinel); of identical ones it is 0.
  expect_identical(unname(table$raw_tokens[, "Mw_NO_PRT_V"])[1:2], c("-9999", "0.000"))
  expect_equal(table$data$Mw_NO_PRT_V[2:3], c(0, 0))
  expect_true(table$sentinel_mask[1L, "Mw_NO_PRT_V"])
  expect_false(any(table$sentinel_mask[4L, ]))  # the full-alphabet protein has no undefined statistic
  expect_true(all(table$raw_tokens[table$sentinel_mask] == "-9999"))
  expect_identical(sum(table$sentinel_mask), 134L)
  # Negative zero and thousands separators occur in genuine output.
  expect_true(any(table$raw_tokens == "-0.000"))
  expect_true(any(grepl("^[0-9]{1,3}(,[0-9]{3})+\\.[0-9]+$", table$raw_tokens)))
  expect_equal(table$data$DHf_NO_PRT_CV[[2L]], 0)
  na_table <- native_read(native_outputs(ws)$prot, sentinel = "na")
  expect_identical(sum(is.na(na_table$data[, -1L])), 134L)
  expect_false(any(grepl("NaN|Infinity|NA", table$raw_tokens)))
})

test_that("project files: CRLF is accepted; a UTF-8 BOM is rejected by the engine, never handed to it by the package", {
  env <- native_contract_environment()
  ws <- native_workspace(env, fasta = alpha_beta)
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  path <- native_write_project(ws)
  lines <- readLines(path, warn = FALSE)
  # CRLF
  writeBin(charToRaw(paste0(paste(lines, collapse = "\r\n"), "\r\n")), path)
  expect_s3_class(pdc_project_read(path), "pdc_project")
  result <- native_run_project(ws)
  expect_identical(result$stderr, "")
  expect_equal(native_read(native_outputs(ws, "p")$prot)$data$Mw_NO_PRT_N1, c(2375, 640))
  # BOM: the engine reports a format error and produces nothing, with status 0.
  unlink(file.path(ws$root, "out"), recursive = TRUE)
  dir.create(file.path(ws$root, "out"))
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw(paste0(paste(lines, collapse = "\n"), "\n"))), path)
  result <- native_run_project(ws)
  expect_identical(result$status, 0L)
  expect_match(result$stderr, "Format error in the project p.proj", fixed = TRUE)
  expect_true(is.na(native_outputs(ws, "p")$prot))
  # The package reads the file without the BOM; the JAR plan writes its own
  # project and IDL files, without a BOM.
  expect_identical(pdc_project_descriptors(pdc_project_read(path)), "Mw_NO_PRT_N1")
  idl <- file.path(ws$root, "idl", "a.idl")
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw("Mw_NO_PRT_N1\n")), idl)
  expect_identical(pdc_idl_read(idl), "Mw_NO_PRT_N1")
  bom <- as.raw(c(0xef, 0xbb, 0xbf))
  for (request in list(list(tags = "Mw_NO_PRT_N1"), plan_project())) {
    inputs <- pdc_render_inputs(build_plan(request = request))
    expect_false(any(vapply(inputs, function(x) identical(x[1:3], bom), logical(1))))
  }
})

test_that("numeric formatting does not follow the JVM locale; only log file names do", {
  env <- native_contract_environment()
  tags <- c("Mw_NO_PRT_N1", "Mw_NO_PRT_Ar")
  locales <- list(c("-Duser.language=en", "-Duser.country=US"), c("-Duser.language=es", "-Duser.country=ES"),
                  c("-Duser.language=de", "-Duser.country=DE"), c("-Duser.language=fr", "-Duser.country=FR"))
  tables <- character()
  logs <- character()
  for (locale in locales) {
    ws <- native_workspace(env, fasta = alpha_beta, idl = tags)
    result <- native_run_idl(ws, locale = locale)
    expect_identical(result$status, 0L, info = paste(locale, collapse = " "))
    expect_identical(result$stderr, "", info = paste(locale, collapse = " "))
    path <- native_outputs(ws)$prot
    tables <- c(tables, rawToChar(readBin(path, "raw", file.size(path))))
    logs <- c(logs, list.files(ws$root, pattern = "\\.log$"))
    unlink(ws$root, recursive = TRUE)
  }
  # Byte-identical tables: "2,375.000", never "2.375,000", so the `us` reader style is locale-proof here.
  expect_length(unique(tables), 1L)
  expect_match(tables[[1L]], "alpha\t2,375.000\t118.750\r\n", fixed = TRUE)
  # The timestamped log name is localized (month name), another reason to isolate the working directory.
  expect_gt(length(unique(sub("^[0-9]+ ([^ ]+) .*$", "\\1", logs))), 1L)
})

test_that("the -v flag does not change IDL or project descriptor names in this build", {
  env <- native_contract_environment()
  ws <- native_workspace(env, fasta = alpha_beta, idl = "Mw_NO_PRT_N1")
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  headers <- list()
  for (flag in c("0", "1")) {
    unlink(file.path(ws$root, "out"), recursive = TRUE)
    dir.create(file.path(ws$root, "out"))
    expect_identical(native_run_idl(ws, extra = c("-v", flag))$stderr, "")
    headers[[flag]] <- native_header(native_outputs(ws)$prot)
    native_write_project(ws)
    unlink(file.path(ws$root, "out"), recursive = TRUE)
    dir.create(file.path(ws$root, "out"))
    expect_identical(native_run_project(ws, extra = c("-v", flag))$stderr, "")
    headers[[paste0("p", flag)]] <- native_header(native_outputs(ws, "p")$prot)
  }
  expect_true(all(vapply(headers, identical, logical(1), c("FASTA_NAME", "Mw_NO_PRT_N1"))))
})
