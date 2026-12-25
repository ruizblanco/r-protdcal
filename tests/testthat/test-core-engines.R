# Engines as plugins of pdc_calculate(): the shared front end, the R engine
# and the JAR engine through the same interface.

engine_seqs <- c(alpha = "MKTAYIAKQRQISFVKSHFSRQ", beta = "ACDEFGHIKLMNPQRSTVWY", gamma = "GSHMLEDPV",
                 delta = "WWYKAC", epsilon = "PPGLLKVHHEEDA")

# A test engine: each value is the protein's number of residues times the
# column number. Its methods are registered for this file only.
register_test_engine <- function(run = NULL) {
  ns <- asNamespace("protdcal")
  registerS3method("pdc_plugin_prepare", "pdc_engine_test", function(engine, request, proteins) {
    list(columns = length(request$tags) + length(request$functions))
  }, envir = ns)
  registerS3method("pdc_plugin_run", "pdc_engine_test", if (is.null(run)) function(engine, job, proteins) {
    sizes <- vapply(proteins, function(p) length(p$residues), numeric(1))
    structure(outer(sizes, seq_len(job$columns)), provenance = list(n = length(proteins)))
  } else run, envir = ns)
  registerS3method("pdc_plugin_chunks", "pdc_engine_test", function(engine, workers, proteins) 3L, envir = ns)
  structure(list(), class = c("pdc_engine_test", "pdc_engine"))
}

test_that("the front end resolves engines and keeps the order of proteins and columns", {
  expect_s3_class(pdc_as_engine("r"), "pdc_engine_r")
  expect_s3_class(pdc_as_engine("R"), "pdc_engine_r")
  local({
    local_mocked_bindings(pdc_bundled_jar = function(...) "/opt/protdcaljar/java/ProtDCal.jar")
    jar <- pdc_as_engine("jar")
    expect_s3_class(jar, "pdc_engine_jar")
    expect_match(jar$jar, "protdcaljar/java/ProtDCal.jar$")
    expect_match(pdc_engine()$jar, "protdcaljar/java/ProtDCal.jar$")
    expect_match(pdc_engine_jar(timeout = 5L)$jar, "protdcaljar/java/ProtDCal.jar$")
  })
  expect_error(pdc_bundled_jar(""), "remotes::install_github\\(\"ruizblanco/protdcaljar\"\\)", class = "protdcal_missing_engine")
  expect_error(pdc_bundled_jar(""), "https://ruizblanco.r-universe.dev", fixed = TRUE, class = "protdcal_missing_engine")
  expect_error(pdc_as_engine(42), "must be", class = "protdcal_invalid_argument")
  expect_s3_class(pdc_as_engine(pdc_engine("ProtDCal.jar")), "pdc_engine_jar")
  expect_output(print(pdc_engine_r()), "constants from r-engine.yml")

  engine <- register_test_engine()
  tags <- c("Mw_NO_PRT_N1", "HP_NO_PRT_Ar", "Mw_NO_NPR_V")
  # Chunks are made only for parallel runs, and workers cannot see methods
  # registered in a test; the order of chunks is checked here directly.
  chunks <- pdc_chunks(pdc_as_proteins(engine_seqs), 3L)
  expect_identical(unlist(chunks), seq_along(engine_seqs))
  expect_length(chunks, 3L)
  got <- pdc_calculate(engine_seqs, tags, engine = engine)
  expect_identical(names(got), c("id", tags))
  expect_identical(got$id, names(engine_seqs))
  expect_equal(unname(as.matrix(got[, -1L])), outer(nchar(engine_seqs, "chars"), 1:3), ignore_attr = TRUE)
  # Default description and identity, and the chunks' provenance reaches describe().
  expect_identical(attr(got, "engine"), list(engine = "pdc_engine_test", identity = list(engine = "pdc_engine_test")))

  bad <- register_test_engine(function(engine, job, proteins) matrix(1, length(proteins), 1L))
  expect_error(pdc_calculate(engine_seqs, tags, engine = bad), "wrong shape", class = "protdcal_engine_error")
  inf <- register_test_engine(function(engine, job, proteins) matrix(c(Inf, NaN, -Inf), length(proteins), job$columns))
  expect_true(all(is.na(unlist(pdc_calculate(engine_seqs, tags, engine = inf)[, -1L]))))
  expect_error(pdc_calculate(engine_seqs, tags, workers = 0), class = "protdcal_invalid_argument")
  expect_error(pdc_calculate(engine_seqs, tags, workers = 1.5), class = "protdcal_invalid_argument")
})

test_that("the R engine records its version and constants", {
  got <- pdc_calculate(engine_seqs, "Mw_AC12_PRT_N1", engine = pdc_engine_r())
  info <- attr(got, "engine")
  expect_identical(info$engine, "r")
  expect_identical(info$constants, pdc_constants_provenance())
  expect_identical(pdc_calculate(engine_seqs, "Mw_NO_PRT_N1", engine = "r")[, 2L],
                   pdc_calculate(engine_seqs, "Mw_NO_PRT_N1")[, 2L])
})

# Descriptors on the JAR wrapper's allowlist that no correction changes.
engine_shared_tags <- c("Mw_NO_PRT_N1", "Mw_NO_PRT_Ar", "HP_NO_NPR_Ar", "HP_ES_PRT_N1", "Gw(U)_NO_PLR_V",
                        "Mw_NO_AHR_G", "HP_ES_BSR_N2", "Mw_NO_ALA_N1", "HP_NO_PRT_RA", "Mw_ES_NPR_Q2")

test_that("the JAR engine runs through the shared front end without changing the wrapper's values", {
  env <- native_contract_environment()
  jar <- pdc_engine_jar(env$jar, java = env$java)
  expect_output(print(jar), "ProtDCal 4.5")
  got <- pdc_calculate(engine_seqs, engine_shared_tags, engine = jar)
  # The adapter returns exactly what the wrapper returns, -9999 as NA.
  direct <- jar_run(engine_seqs, engine_shared_tags, engine = pdc_engine(env$jar), java = env$java, decimals = -1,
                    sentinel = "na")
  expect_identical(got$id, direct$data$FASTA_NAME)
  expect_identical(unname(as.list(got[, -1L])), unname(as.list(direct$data[, -1L])))
  info <- attr(got, "engine")
  expect_identical(info$engine, "jar")
  expect_identical(unname(info$fingerprint$files[["ProtDCal.jar"]]), native_characterized_jar_sha256)
  expect_length(info$runs, 1L)
  # The same request, with the R engine: where no correction applies, values agree.
  r <- pdc_calculate(engine_seqs, engine_shared_tags)
  for (tag in engine_shared_tags) expect_equal(r[[tag]], got[[tag]], tolerance = 1e-9, info = tag)
  # Parallel workers: one Java run per worker, the values of the serial run.
  parallel <- pdc_calculate(engine_seqs, engine_shared_tags, engine = jar, workers = 2)
  expect_identical(parallel[, -1L], got[, -1L])
  expect_length(attr(parallel, "engine")$runs, 2L)
  # The numbers as the JAR printed them, on request, in input order.
  tokens <- attr(pdc_calculate(engine_seqs, engine_shared_tags, engine = pdc_engine_jar(env$jar, java = env$java, tokens = TRUE),
                               workers = 2), "tokens")
  expect_identical(tokens, `dimnames<-`(direct$raw_tokens, list(names(engine_seqs), engine_shared_tags)))
  expect_null(attr(got, "tokens"))
  # A refusal on a worker keeps its classes and its run.
  big <- c(engine_seqs, big = strrep("ACDEFGHIKL", 1e4))
  error <- tryCatch(pdc_calculate(big, "Mw_NO_PRT_N1", engine = pdc_engine_jar(env$jar, java = env$java, memory_mb = 64),
                                  workers = 2), error = identity)
  expect_s3_class(error, "protdcal_out_of_memory")
  expect_s3_class(error, "protdcal_run_error")
  expect_false(error$run$status == 0L)
})

test_that("residue values come with their modifier from the R engine, in input order, also with workers", {
  tags <- c("HP_NO_PRT_N1", "HP_AC2_PRT_N1", "Mw_ES_NPR_MX", "HP_NO_NPR_N1")
  got <- pdc_calculate(engine_seqs, tags, residues = TRUE)
  res <- pdc_residues(got)
  expect_identical(names(res), c("id", "chain", "position", "number", "icode", "residue", "HP_NO", "HP_AC2", "Mw_ES"))
  expect_identical(res$id, rep(names(engine_seqs), nchar(engine_seqs)))
  expect_identical(res$residue, unlist(strsplit(engine_seqs, ""), use.names = FALSE))
  expect_identical(res$position, unlist(lapply(nchar(engine_seqs), seq_len), use.names = FALSE))
  expect_true(all(is.na(res$number)))
  # The group sums of the protein table are sums of the residue columns.
  expect_equal(as.vector(tapply(res$HP_AC2, factor(res$id, names(engine_seqs)), sum)), got$HP_AC2_PRT_N1, tolerance = 1e-12)
  expect_equal(res$HP_NO, pdc_residue_properties$HP[match(res$residue, pdc_aa1)])
  # The protein table is unchanged; workers give the same residue table.
  expect_identical(got[, -1L], pdc_calculate(engine_seqs, tags)[, -1L], ignore_attr = TRUE)
  expect_identical(pdc_residues(pdc_calculate(engine_seqs, tags, residues = TRUE, workers = 2)), res)
  expect_error(pdc_residues(pdc_calculate(engine_seqs, tags)), "residues = TRUE", class = "protdcal_invalid_argument")
  expect_error(pdc_calculate(engine_seqs, tags, residues = NA), class = "protdcal_invalid_argument")
  # Structures: PDB numbers, and the residue share of DGconf sums to DGconf.
  ubq <- testthat::test_path("fixtures", "1UBQ.pdb")
  s <- pdc_calculate(ubq, project = pdc_project(c("DGc(F)", "A"), functions = "DGconf", input = "pdb"), residues = TRUE)
  sr <- pdc_residues(s)
  expect_identical(sr$number, 1:76)
  expect_identical(sr$chain, rep("A", 76L))
  expect_equal(sum(sr[["DGc(F)_NO"]]), s$DGconf, tolerance = 1e-12)
  expect_false("DGconf" %in% names(sr))
})

test_that("the JAR engine returns its residue table: unmodified values, one column per index", {
  env <- native_contract_environment()
  jar <- pdc_engine_jar(env$jar, java = env$java)
  tags <- c("HP_NO_PRT_N1", "HP_ES_PRT_N1", "Mw_NO_NPR_MX", "Z1_ES_PRT_N2")
  got <- pdc_calculate(engine_seqs, tags, engine = jar, residues = TRUE)
  res <- pdc_residues(got)
  expect_identical(names(res), c("id", "chain", "position", "number", "icode", "residue", "HP_NO", "Mw_NO", "Z1_NO"))
  expect_identical(res$id, rep(names(engine_seqs), nchar(engine_seqs)))
  r <- pdc_residues(pdc_calculate(engine_seqs, c("HP_NO_PRT_N1", "Mw_NO_PRT_N1", "Z1_NO_PRT_N1"), residues = TRUE))
  for (column in c("HP_NO", "Mw_NO")) expect_equal(res[[column]], r[[column]], tolerance = 1e-9, info = column)
  # Z1 of Gln is corrected in the R engine (the JAR gives it the value of Glu).
  qe <- res$residue %in% c("Q", "E")
  expect_equal(res$Z1_NO[!qe], r$Z1_NO[!qe], tolerance = 1e-9)
  expect_identical(unique(res$Z1_NO[res$residue == "Q"]), 3.08)
  expect_identical(pdc_residues(pdc_calculate(engine_seqs, tags, engine = jar, residues = TRUE, workers = 2)), res)
  # The wrapper reads the table as the engine writes it.
  direct <- jar_run(engine_seqs, tags, engine = pdc_engine(env$jar), java = env$java)
  expect_identical(names(direct$residues), c("id", "position", "residue", "HP_NO", "Mw_NO", "Z1_NO"))
})

test_that("the JAR engine takes custom resources and settings from the shared request", {
  env <- native_contract_environment()
  jar <- pdc_engine_jar(env$jar, java = env$java)
  hyd <- stats::setNames(seq(0.5, 10, by = 0.5), pdc_aa1)
  groups <- list(head = rbind(c(1, 3), c(5, 6)))
  tags <- c("Hyd_NO_PRT_N1", "Hyd_NO_head_Ar", "Mw_NO_head_N1", "HP_NO_PRT_G", "HP_NO_PRT_M")
  for (settings in list(list(), list(geometric_zero = 1L, harmonic_zero = 2L))) {
    a <- pdc_calculate(engine_seqs, tags, engine = jar, properties = list(Hyd = hyd), groups = groups, settings = settings)
    b <- pdc_calculate(engine_seqs, tags, properties = list(Hyd = hyd), groups = groups, settings = settings)
    for (tag in setdiff(tags, "HP_NO_PRT_G")) expect_equal(a[[tag]], b[[tag]], tolerance = 1e-9, info = paste(tag, length(settings)))
    # D024: the same magnitude; the R engine's sign is that of the majority of the values.
    expect_equal(abs(a$HP_NO_PRT_G), abs(b$HP_NO_PRT_G), tolerance = 1e-9)
    majority <- vapply(engine_seqs, function(x) {
      v <- pdc_residue_properties$HP[match(strsplit(x, "")[[1L]], pdc_aa1)]
      if (sum(v < 0) > sum(v > 0)) -1 else 1
    }, numeric(1))
    expect_identical(unname(sign(b$HP_NO_PRT_G)), unname(majority))
  }
  # A project gives the same request.
  project <- pdc_project(indices = c("Mw", "HP"), groups = c("PRT", "NPR"), invariants = c("N1", "Ar"))
  p <- pdc_calculate(engine_seqs, project = project, engine = jar)
  expect_identical(names(p)[-1L], pdc_project_descriptors(project))
})

test_that("the JAR engine refuses what it cannot calculate, before starting Java", {
  env <- native_contract_environment()
  jar <- pdc_engine_jar(env$jar, java = env$java)
  structure_path <- testthat::test_path("fixtures", "1UBQ.pdb")
  expect_error(pdc_calculate(structure_path, "Mw_NO_PRT_N1", engine = jar), "sequences only",
               class = "protdcal_engine_unsupported")
  expect_error(pdc_calculate(engine_seqs, "wNc(HP)_NO_PRT_N1", engine = jar), "sequences only",
               class = "protdcal_engine_unsupported")
  expect_error(pdc_calculate(engine_seqs, "Mw_NO_HEX_N1", engine = jar), class = "protdcal_engine_unsupported")
  project <- pdc_project(indices = "Mw", groups = "PRT", invariants = "N1", functions = "DGfold")
  expect_error(pdc_calculate(engine_seqs, project = project, engine = jar), "project functions",
               class = "protdcal_engine_unsupported")
  # The wrapper's allowlist stays in force: descriptors whose JAR output is not
  # characterized are refused.
  expect_error(pdc_calculate(engine_seqs, "Mw_AC2_PRT_N1", engine = jar), class = "protdcal_error")
  expect_error(pdc_calculate(engine_seqs, "Mw_NO_ALA_Ar", engine = jar), class = "protdcal_unsupported_descriptor")
  expect_error(pdc_calculate(engine_seqs, "Mw_NO_PRT_N1", engine = jar, properties = list(w1 = stats::setNames(rep(1, 20), pdc_aa1))),
               class = "protdcal_invalid_resource")
  # Names the JAR defines for itself stay refused by the JAR engine (D023).
  expect_error(pdc_calculate(engine_seqs, "Mw_NO_PRT_N1", engine = jar, properties = list(Fuk = stats::setNames(rep(1, 20), pdc_aa1))),
               class = "protdcal_invalid_resource")
})

test_that("the JAR engine warns once about its kurtosis, also with workers", {
  env <- native_contract_environment()
  jar <- pdc_engine_jar(env$jar, java = env$java)
  warnings <- 0L
  withCallingHandlers(pdc_calculate(engine_seqs, c("Mw_NO_PRT_K", "HP_NO_PRT_K"), engine = jar, workers = 2),
                      protdcal_kurtosis_warning = function(w) {
                        warnings <<- warnings + 1L
                        invokeRestart("muffleWarning")
                      })
  expect_identical(warnings, 1L)
  expect_silent(pdc_calculate(engine_seqs, "Mw_NO_PRT_K"))
})

test_that("trivial columns are found and dropped on request (D022 in the R engine)", {
  x <- data.frame(id = c("a", "b", "c"), none = NA_real_, constant = 71, near = 0.31 * c(1, 1 + 1e-15, 1),
                  partly = c(5, NA, 5), single = c(NA, 2, NA), varies = c(1, 2, NA), zero = 0)
  expect_identical(pdc_trivial_columns(x), c("none", "constant", "near", "partly", "single", "zero"))
  expect_identical(pdc_trivial_columns(x, tolerance = 0), c("none", "constant", "partly", "single", "zero"))
  # One protein: only columns without any defined value.
  expect_warning(one <- pdc_trivial_columns(x[1, ]), class = "protdcal_trivial_warning")
  expect_identical(one, c("none", "single"))
  expect_error(pdc_trivial_columns(list()), class = "protdcal_invalid_argument")
  expect_error(pdc_trivial_columns(data.frame(FASTA_NAME = "a", u = 1)), class = "protdcal_invalid_argument")
  expect_error(pdc_trivial_columns(x, tolerance = -1), class = "protdcal_invalid_argument")

  # Every combination is calculated; drop_trivial removes the constant and empty ones.
  seqs <- c(a = "AAC", b = "AACC", c = "ACCC")
  tags <- c("Mw_NO_PRT_N1", "Mw_NO_ALA_N1", "Mw_NO_ALA_Ar", "Mw_NO_ALA_V", "Mw_NO_TRP_N1", "Mw_NO_ALA_I50")
  all <- pdc_calculate(seqs, tags)
  expect_identical(names(all), c("id", tags))
  got <- pdc_calculate(seqs, tags, drop_trivial = TRUE)
  expect_identical(names(got), c("id", "Mw_NO_PRT_N1", "Mw_NO_ALA_N1", "Mw_NO_ALA_I50"))
  expect_identical(attr(got, "trivial"), c("Mw_NO_ALA_Ar", "Mw_NO_ALA_V", "Mw_NO_TRP_N1"))
  expect_identical(attr(got, "engine"), attr(all, "engine"))
  expect_identical(got[, -1L], all[, names(got)[-1L]])
  expect_error(pdc_calculate(seqs, tags, drop_trivial = NA), class = "protdcal_invalid_argument")
})

test_that("an engine's printed values are assembled in input order and follow dropped columns", {
  engine <- register_test_engine(run = function(engine, job, proteins) {
    sizes <- vapply(proteins, function(p) length(p$residues), numeric(1))
    values <- outer(sizes, c(1, 0))
    structure(values, tokens = matrix(sprintf("%.1f", values), nrow(values)))
  })
  got <- pdc_calculate(engine_seqs, c("Mw_NO_PRT_N1", "Mw_NO_TRP_N1"), engine = engine, workers = 1)
  tokens <- attr(got, "tokens")
  expect_identical(dimnames(tokens), list(names(engine_seqs), c("Mw_NO_PRT_N1", "Mw_NO_TRP_N1")))
  expect_identical(unname(tokens[, 1L]), sprintf("%.1f", nchar(engine_seqs)))
  dropped <- pdc_calculate(engine_seqs, c("Mw_NO_PRT_N1", "Mw_NO_TRP_N1"), engine = engine, drop_trivial = TRUE)
  expect_identical(attr(dropped, "tokens"), tokens[, "Mw_NO_PRT_N1", drop = FALSE])
  wrong <- register_test_engine(run = function(engine, job, proteins) {
    structure(matrix(1, length(proteins), 2L), tokens = matrix("1", length(proteins), 1L))
  })
  expect_error(pdc_calculate(engine_seqs, c("Mw_NO_PRT_N1", "Mw_NO_TRP_N1"), engine = wrong), "token table",
               class = "protdcal_engine_error")
})

test_that("the parser says which tags the JAR engine calculates, as its plan decides", {
  tags <- c("Mw_NO_PRT_N1", "Mw_AC2_PRT_N1", "wNc(HP)_NO_PRT_N1", "Mw_NO_ALA_Ar", "Mw_NO_ALA_N1",
            "Gw(U)_NO_ALA_N1", "q_ES_g_MI5", "Mw_NO_HEX_N1", "Xi_ES_NPR_TI50", "Mw_NO_PRT_MI10001")
  parsed <- pdc_parse_descriptors(tags, properties = "q", groups = "g")
  expect_identical(parsed$jar, c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE))
  resources <- list(properties = list(q = 1), groups = list(g = 1))
  for (i in seq_along(tags)) {
    planned <- tryCatch({ pdc_plan_tags(tags[[i]], resources); TRUE }, protdcal_error = function(e) FALSE)
    expect_identical(planned, parsed$jar[[i]], info = tags[[i]])
  }
})

test_that("both engines check sequences, property values and group ranges with the same rules", {
  ns <- asNamespace("protdcal")
  hyd <- stats::setNames(seq(0.5, 10, by = 0.5), pdc_aa1)
  same_refusal <- function(shared, plan) {
    a <- tryCatch(shared, protdcal_error = identity)
    b <- tryCatch(plan, protdcal_error = identity)
    expect_s3_class(a, "protdcal_error")
    expect_s3_class(b, "protdcal_invalid_plan")
    expect_identical(conditionMessage(b), conditionMessage(a))
    expect_true(all(setdiff(class(a), "protdcal_error") %in% class(b)))
    expect_identical(b$ids, a$ids)
  }
  for (bad in list(c(a = "MKX"), c(a = "mk"), c(a = "MK", a = "GG"), c("MK"), c(a = NA_character_),
                   stats::setNames("MK", " a"))) {
    same_refusal(ns$pdc_check_sequences(bad), ns$pdc_plan_sequences(bad))
  }
  for (bad in list(hyd[-1L], replace(hyd, 3L, NA), replace(hyd, 3L, Inf), unname(hyd),
                   stats::setNames(hyd, c(pdc_aa1[-1L], "C")), as.character(hyd))) {
    same_refusal(ns$pdc_check_property_values(bad, "Hyd"), ns$pdc_plan_property(bad, "Hyd"))
  }
  for (bad in list(cbind(3, 2), cbind(0, 2), cbind(1.5, 3), cbind(NA, 2), cbind(1, 2, 3),
                   matrix(numeric(), ncol = 2L), data.frame(from = 4, to = 1))) {
    same_refusal(ns$pdc_check_group_ranges(bad, "head"), ns$pdc_plan_group(bad, "head"))
  }
  # Good values give the same content; the plan stores properties in the
  # engine's order of three-letter codes.
  expect_identical(ns$pdc_check_sequences(c(a = "MKV")), c(a = "MKV"))
  expect_identical(ns$pdc_plan_sequences(c(a = "MKV")), c(a = "MKV"))
  three <- stats::setNames(rev(hyd), rev(ns$pdc_aa3))
  r <- ns$pdc_check_property_values(three, "Hyd")
  expect_identical(r, hyd)
  p <- ns$pdc_plan_property(three, "Hyd")
  expect_identical(unname(p), unname(hyd[match(names(p), ns$pdc_aa3)]))
  ranges <- rbind(c(5, 6), c(1, 3))
  expect_identical(ns$pdc_plan_group(ranges, "head"), ns$pdc_check_group_ranges(ranges, "head")[2:1, ])
  # The JAR adds its own rules on top of the shared ones.
  expect_error(ns$pdc_plan_property(replace(hyd, 1L, -9999), "Hyd"), "-9999", class = "protdcal_invalid_resource")
  expect_identical(ns$pdc_check_property_values(replace(hyd, 1L, -9999), "Hyd")[[1L]], -9999)
  expect_error(ns$pdc_plan_group(rbind(c(1, 5), c(5, 9)), "head"), "overlap", class = "protdcal_invalid_resource")
  expect_error(ns$pdc_plan_group(cbind(1, 2e6), "head"), "1,000,000", class = "protdcal_invalid_resource")
  expect_error(ns$pdc_plan_group(c(1, 3), "head"), "matrix", class = "protdcal_invalid_resource")
  expect_identical(ns$pdc_check_group_ranges(c(1, 3), "head"), ns$pdc_check_group_ranges(cbind(1, 3), "head"))
})

test_that("settings are checked once, with the same rules for requests and projects, before any engine works", {
  ns <- asNamespace("protdcal")
  engine <- register_test_engine(run = function(engine, job, proteins) stop("the engine ran"))
  bad <- list(t_cont = -1, s_cont = Inf, s_cont = "8", percent_area = 101, percent_area = c(5, 6), dHSG = NA_real_,
              n = -0.5, geometric_zero = 3L, geometric_zero = 1.5, harmonic_zero = -1L, t_cont = list(4))
  for (i in seq_along(bad)) {
    name <- names(bad)[[i]]
    setting <- bad[i]
    e <- tryCatch(pdc_calculate(engine_seqs, "Mw_NO_PRT_N1", engine = engine, settings = setting), protdcal_error = identity)
    expect_s3_class(e, "protdcal_invalid_argument")
    expect_identical(e$argument, name, info = name)
    expect_match(conditionMessage(e), paste0("`", name, "` must be "), fixed = TRUE)
    expect_error(pdc_project("Mw", settings = setting), class = "protdcal_project_error", info = name)
  }
  expect_error(pdc_calculate(engine_seqs, "Mw_NO_PRT_N1", settings = list(k = 5)), "names among", class = "protdcal_invalid_argument")
  expect_error(pdc_calculate(engine_seqs, "Mw_NO_PRT_N1", settings = list(5)), class = "protdcal_invalid_argument")
  expect_match(conditionMessage(tryCatch(ns$pdc_check_settings(list(percent_area = 101)), error = identity)),
               "`percent_area` must be a number from 0 to 100.", fixed = TRUE)
  expect_match(conditionMessage(tryCatch(ns$pdc_check_settings(list(geometric_zero = 3)), error = identity)),
               "`geometric_zero` must be a whole number from 0 to 2.", fixed = TRUE)
  # Bounds are inclusive; the defaults fill what is not given.
  edge <- list(t_cont = 0, s_cont = 0, percent_area = 100, dHSG = 0, n = 0, geometric_zero = 2L, harmonic_zero = 2L)
  expect_identical(ns$pdc_check_settings(edge)[names(edge)], edge)
  expect_identical(ns$pdc_check_settings(list()), ns$pdc_default_settings())
  expect_identical(ns$pdc_request("Mw_NO_PRT_N1", settings = list(s_cont = 10))$settings$s_cont, 10)
  # The JAR plan checks its settings with the same rules and messages.
  for (bad in list(list("geometric_zero", 3L), list("harmonic_zero", 0.5), list("decimals", 16L), list("decimals", -2L))) {
    shared <- tryCatch(ns$pdc_plan_setting(bad[[2]], bad[[1]]), protdcal_error = identity)
    expect_s3_class(shared, "protdcal_invalid_plan")
    expect_identical(shared$argument, bad[[1]])
    expect_match(conditionMessage(shared), paste0("`", bad[[1]], "` must be a whole number from "), fixed = TRUE)
  }
  expect_identical(ns$pdc_plan_setting(2, "geometric_zero"), 2L)
  expect_error(pdc_engine_jar(jar = "x", decimals = 16L), "from -1 to 15", class = "protdcal_invalid_plan")
})
