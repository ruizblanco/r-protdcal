# Frozen feature sets and the memory check of the shared front end
# (R/core-features.R).

features_seqs <- c(a = "MKTAYIAKQRQISFVKSHFSRQ", b = "ACDEFGHIKLMNPQRSTVWY", c = "GSHMLEDPV")
features_new <- c(x = "WWYKACDE", y = "PPGLLKVHHEEDA")
features_tags <- c("Mw_NO_PRT_N1", "Hyd_NO_head_Ar", "HP_ES_PRT_V", "Mw_NO_TRP_N1", "Z1_NO_NPR_MX")
features_hyd <- list(Hyd = stats::setNames(seq(0.5, 10, by = 0.5), pdc_aa1))
features_groups <- list(head = rbind(c(1, 3), c(5, 6)))

test_that("a frozen feature set replays exactly its columns, resources and settings on new proteins", {
  settings <- list(geometric_zero = 2L)
  got <- pdc_calculate(features_seqs, features_tags, properties = features_hyd, groups = features_groups,
                       settings = settings, drop_trivial = TRUE)
  kept <- names(got)[-1L]
  expect_false("Mw_NO_TRP_N1" %in% kept)
  frozen <- pdc_freeze(got)
  expect_s3_class(frozen, "pdc_feature_set")
  expect_identical(frozen$descriptors, kept)
  expect_identical(frozen$engine, list(engine = "r", constants = pdc_constants_provenance()))
  expect_identical(frozen$properties, pdc_check_custom_properties(features_hyd))
  expect_identical(frozen$settings$geometric_zero, 2L)
  expect_output(print(frozen), "4 columns, frozen with the R engine.*Constants: version.*Custom properties: Hyd; custom groups: head")

  replay <- pdc_calculate(features_new, frozen)
  direct <- pdc_calculate(features_new, kept, properties = features_hyd, groups = features_groups, settings = settings)
  expect_identical(names(replay), c("id", kept))
  expect_identical(replay[, -1L], direct[, -1L])
  # The same with workers, and after saving and reading the feature set.
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(frozen, path)
  expect_identical(pdc_calculate(features_new, readRDS(path), workers = 2)[, -1L], direct[, -1L])
  # A feature set can be frozen again from its replay.
  expect_identical(pdc_freeze(replay), frozen)

  # Chosen columns, in the order of the calculation.
  some <- pdc_freeze(got, c("Z1_NO_NPR_MX", "Mw_NO_PRT_N1"))
  expect_identical(some$descriptors, c("Mw_NO_PRT_N1", "Z1_NO_NPR_MX"))
  expect_identical(names(pdc_calculate(features_new, some))[-1L], c("Mw_NO_PRT_N1", "Z1_NO_NPR_MX"))
})

test_that("project functions are frozen and replayed with the descriptors", {
  pdb <- testthat::test_path("fixtures", "1UBQ.pdb")
  project <- pdc_project(indices = "Mw", groups = "PRT", invariants = "N1", functions = c("DGfold", "DGwat"))
  got <- pdc_calculate(pdb, project = project)
  frozen <- pdc_freeze(got, c("DGwat", "Mw_NO_PRT_N1"))
  expect_identical(frozen$descriptors, "Mw_NO_PRT_N1")
  expect_identical(frozen$functions, "DGwat")
  replay <- pdc_calculate(pdb, frozen)
  expect_identical(replay[, -1L], got[, c("Mw_NO_PRT_N1", "DGwat")])
  only <- pdc_freeze(got, "DGfold")
  expect_identical(pdc_calculate(pdb, only)$DGfold, got$DGfold)
})

test_that("a replay that would not be exact is refused before any calculation", {
  frozen <- pdc_freeze(pdc_calculate(features_seqs, features_tags[1:3], properties = features_hyd, groups = features_groups))
  # Another engine, also when named explicitly.
  fake_jar <- structure(list(), class = c("pdc_engine_jar", "pdc_engine"))
  expect_error(pdc_calculate(features_new, frozen, engine = fake_jar), "frozen with the engine `r`",
               class = "protdcal_feature_set_error")
  expect_identical(pdc_calculate(features_new, frozen, engine = "r")[, -1L], pdc_calculate(features_new, frozen)[, -1L])
  # Other constants.
  local({
    local_mocked_bindings(pdc_constants_provenance = function() list(version = "9", sha256 = "f00"))
    expect_error(pdc_calculate(features_new, frozen), "constants file differs.*now: version 9, SHA-256 f00",
                 class = "protdcal_feature_set_error")
  })
  # Another package version: values differ only where a definition changed.
  older <- frozen
  older$package_version <- "0.0.0.1"
  expect_warning(replay <- pdc_calculate(features_new, older), "frozen with protdcal 0.0.0.1",
                 class = "protdcal_feature_set_warning")
  expect_identical(replay[, -1L], pdc_calculate(features_new, frozen)[, -1L])
  # The feature set carries its own request.
  for (extra in list(list(properties = features_hyd), list(groups = features_groups), list(settings = list(harmonic_zero = 1L)),
                     list(drop_trivial = TRUE), list(project = pdc_project(indices = "Mw")))) {
    expect_error(do.call(pdc_calculate, c(list(features_new, frozen), extra)), class = "protdcal_feature_set_error",
                 info = names(extra))
  }
  # Damaged or foreign feature sets.
  for (change in list(list(schema = 2L), list(descriptors = 1), list(engine = "r"),
                      list(descriptors = character(), functions = character()))) {
    damaged <- utils::modifyList(frozen, change)
    expect_error(pdc_calculate(features_new, damaged), class = "protdcal_feature_set_error", info = names(change))
  }
  bad_function <- frozen
  bad_function$functions <- "DGnone"
  expect_error(pdc_calculate(features_new, bad_function), "unknown project functions", class = "protdcal_feature_set_error")
  # Only results of pdc_calculate() can be frozen, and only their columns.
  expect_error(pdc_freeze(data.frame(id = "a", Mw_NO_PRT_N1 = 1)), class = "protdcal_invalid_argument")
  got <- pdc_calculate(features_seqs, features_tags[1:2], properties = features_hyd, groups = features_groups)
  for (columns in list("Mw_NO_NPR_N1", character(), NA_character_, c("Mw_NO_PRT_N1", "Mw_NO_PRT_N1"), 1)) {
    expect_error(pdc_freeze(got, columns), class = "protdcal_invalid_argument")
  }
})

test_that("the JAR engine's identity is its JAR, the libraries it loads and its decimals", {
  files <- c(ProtDCal.jar = "a", "lib/cdk-1-5-10.jar" = "b", "lib/Jama-1.0.2.jar" = "c")
  gui <- stats::setNames(rep("d", length(pdc_jar_gui_libraries)), pdc_jar_gui_libraries)
  jar <- pdc_engine_jar(pdc_engine("/e"), decimals = 3)
  slim <- pdc_plugin_identity(jar, list(fingerprint = list(files = files)))
  full <- pdc_plugin_identity(jar, list(fingerprint = list(files = c(files, gui))))
  expect_identical(full, slim)
  expect_identical(slim, list(engine = "jar", files = files, decimals = 3L))
  frozen <- list(engine = slim, package_version = getNamespaceVersion("protdcal")[[1L]])
  expect_error(pdc_check_replay(frozen, utils::modifyList(slim, list(decimals = -1L))), "prints -1 decimals instead of 3",
               class = "protdcal_feature_set_error")
  expect_error(pdc_check_replay(frozen, utils::modifyList(slim, list(files = c(files[-1L], ProtDCal.jar = "z")))),
               "JAR or one of the libraries", class = "protdcal_feature_set_error")
})

test_that("a JAR feature set replays with the JAR only, at its decimals", {
  env <- native_contract_environment()
  jar <- pdc_engine_jar(env$jar, java = env$java)
  tags <- c("Mw_NO_PRT_N1", "HP_ES_NPR_Ar", "Z1_NO_PRT_V")
  frozen <- pdc_freeze(pdc_calculate(features_seqs, tags, engine = jar))
  expect_identical(frozen$engine$engine, "jar")
  expect_identical(frozen$engine$files[["ProtDCal.jar"]], native_characterized_jar_sha256)
  expect_output(print(frozen), "3 columns, frozen with the JAR engine")
  replay <- pdc_calculate(features_new, frozen, engine = jar)
  expect_identical(replay[, -1L], pdc_calculate(features_new, tags, engine = jar)[, -1L])
  expect_error(pdc_calculate(features_new, frozen, engine = pdc_engine_jar(env$jar, java = env$java, decimals = 3)),
               "decimals", class = "protdcal_feature_set_error")
  expect_error(pdc_calculate(features_new, frozen, engine = pdc_engine_r()), "frozen with the engine `jar`",
               class = "protdcal_feature_set_error")
})

test_that("runs at once are checked against the memory of the machine", {
  jar <- pdc_engine_jar(pdc_engine("/e"), java = "/j", memory_mb = 1024)
  memory <- c(total = 8000, avail = 3000)
  expect_silent(pdc_check_memory(jar, list(), 2L, memory))
  expect_warning(pdc_check_memory(jar, list(), 4L, memory), "4 runs at once with 1024 MB each may use 4,096 MB",
                 class = "protdcal_memory_warning")
  error <- tryCatch(pdc_check_memory(jar, list(), 8L, memory), error = identity)
  expect_s3_class(error, "protdcal_insufficient_memory")
  expect_match(conditionMessage(error), "need 8,192 MB, more than the 8,000 MB of this machine. Use fewer workers")
  expect_identical(error$needed_mb, 8192)
  # Engines without a memory limit, and machines whose memory is unknown, are not checked.
  expect_silent(pdc_check_memory(pdc_engine_r(), list(), 64L, memory))
  expect_silent(pdc_check_memory(jar, list(), 64L, NULL))
  expect_named(pdc_system_memory(), c("total", "avail"))

  # In pdc_calculate(): refused before any run; the runs at once are the
  # workers, at most one per chunk (here two chunks of three proteins).
  ran <- FALSE
  local_mocked_bindings(
    pdc_system_memory = function() c(total = 2000, avail = 2000),
    pdc_fingerprint_engine = function(engine, java) plan_engine(java = java),
    pdc_run_plan = function(plan, sentinel) {
      ran <<- TRUE
      list(data = data.frame(FASTA_NAME = names(plan$sequences), Mw_NO_PRT_N1 = 1), raw_tokens = NULL, residues = NULL,
           provenance = list())
    })
  expect_error(pdc_calculate(features_seqs, "Mw_NO_PRT_N1", engine = jar, workers = 3),
               class = "protdcal_insufficient_memory")
  expect_false(ran)
  # One protein: one chunk, one run, in this process.
  expect_no_error(pdc_calculate(c(a = "ACDE"), "Mw_NO_PRT_N1", engine = jar, workers = 3))
  expect_true(ran)
})
