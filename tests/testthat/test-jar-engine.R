make_engine_fixture <- function(classpath = "lib/example.jar", main = "test.Main") {
  root <- tempfile("pdc engine with spaces ")
  dir.create(root)
  dir.create(file.path(root, "META-INF"))
  dir.create(file.path(root, "lib"))
  lines <- c("Manifest-Version: 1.0", paste0("Main-Class: ", main),
             paste0("Class-Path: ", classpath), "")
  writeLines(lines, file.path(root, "META-INF", "MANIFEST.MF"), useBytes = TRUE)
  zip::zipr(file.path(root, "ProtDCal.jar"), "META-INF/MANIFEST.MF", root = root, mode = "mirror")
  for (file in c("parameter.cfg", "groups.gdm", "PropertyIndices.idx", "lib/example.jar")) {
    writeLines(paste("fixture", file), file.path(root, file), useBytes = TRUE)
  }
  root
}

mock_java_success <- function(java, timeout) {
  list(status = 0L, stdout = "", stderr = 'openjdk version "1.8.0_514"', timeout = FALSE)
}

test_that("engine constructor is side-effect-free and detects files not directories", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  jar <- file.path(root, "ProtDCal.jar")
  before <- tools::md5sum(jar)
  engine <- pdc_engine(jar)
  expect_s3_class(engine, "protdcal_engine")
  expect_true(engine$exists)
  expect_false(pdc_engine(root)$exists)
  expect_identical(before, tools::md5sum(jar))
  expect_error(pdc_engine(NA_character_), class = "protdcal_invalid_argument")
  expect_error(pdc_engine(c("a", "b")), class = "protdcal_invalid_argument")
})

test_that("doctor fingerprints files and never runs the engine JAR", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  engine <- pdc_engine(file.path(root, "ProtDCal.jar"))
  before <- tools::md5sum(file.path(root, c("ProtDCal.jar", "parameter.cfg", "groups.gdm", "PropertyIndices.idx", "lib/example.jar")))
  seen <- list()
  local_mocked_bindings(pdc_java_probe = function(java, timeout) {
    seen[[length(seen) + 1L]] <<- list(java = java, timeout = timeout)
    mock_java_success(java, timeout)
  }, .package = "protdcal")
  report <- pdc_doctor(engine, java = "fake-java", timeout = 1234)
  expect_s3_class(report, "protdcal_diagnostics")
  expect_true(report$available)
  expect_false(report$execution_verified)
  expect_identical(report$engine_compatibility, "unverified")
  expect_identical(report$manifest$main_class, "test.Main")
  expect_identical(report$manifest$classpath, "lib/example.jar")
  expect_length(seen, 1L)
  expect_identical(seen[[1L]], list(java = "fake-java", timeout = 1234))
  expect_equal(nrow(report$files), 5L)
  expect_true(all(grepl("^[0-9a-f]{64}$", report$files$sha256)))
  expect_identical(report$files$sha256[report$files$role == "jar"],
                   digest::digest(engine$jar, file = TRUE, algo = "sha256", serialize = FALSE))
  expect_true(all(report$checks$status == "ok"))
  expect_identical(before, tools::md5sum(file.path(root, c("ProtDCal.jar", "parameter.cfg", "groups.gdm", "PropertyIndices.idx", "lib/example.jar"))))
})

test_that("doctor checks current files rather than trusting cached existence", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  local_mocked_bindings(pdc_java_probe = mock_java_success, .package = "protdcal")
  engine <- pdc_engine(file.path(root, "ProtDCal.jar"))
  unlink(engine$jar)
  report <- pdc_doctor(engine, java = "fake-java")
  expect_false(report$available)
  expect_true(any(report$checks$check == "jar" & report$checks$status == "error"))
  expect_null(report$manifest)
})

test_that("doctor reports missing resources and classpath dependencies", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  local_mocked_bindings(pdc_java_probe = mock_java_success, .package = "protdcal")
  unlink(file.path(root, c("groups.gdm", "lib/example.jar")))
  report <- pdc_doctor(pdc_engine(file.path(root, "ProtDCal.jar")), java = "fake-java")
  expect_false(report$available)
  expect_true(any(report$checks$check == "resource:groups.gdm" & report$checks$status == "error"))
  expect_true(any(report$checks$check == "classpath:lib/example.jar" & report$checks$status == "error"))
  expect_false(any(report$files$role == "resource:groups.gdm"))
})

test_that("doctor handles corrupt archives and missing manifests", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  local_mocked_bindings(pdc_java_probe = mock_java_success, .package = "protdcal")
  jar <- file.path(root, "ProtDCal.jar")
  writeLines("not a JAR", jar)
  report <- suppressWarnings(pdc_doctor(pdc_engine(jar), java = "fake-java"))
  expect_false(report$available)
  expect_true(any(report$checks$check == "manifest" & report$checks$status == "error"))
  expect_null(report$manifest)
})

test_that("manifest continuation and unsafe classpaths are handled", {
  root <- make_engine_fixture(classpath = "lib/exam")
  on.exit(unlink(root, recursive = TRUE))
  manifest <- file.path(root, "META-INF", "MANIFEST.MF")
  jar <- file.path(root, "ProtDCal.jar")
  writeLines(c("Manifest-Version: 1.0", "Main-Class: test.Main", "Class-Path: lib/exam", " ple.jar", ""), manifest)
  zip::zipr(jar, "META-INF/MANIFEST.MF", root = root, mode = "mirror")
  expect_identical(protdcal:::pdc_read_manifest(jar)$classpath, "lib/example.jar")
  for (entry in c("../outside.jar", "/absolute.jar", "C:/outside.jar", "//host/share.jar", "lib\\outside.jar", "lib/../outside.jar", "https://site/x.jar", "lib/%2e%2e/x.jar", "lib/example.jar lib/example.jar")) {
    writeLines(c("Manifest-Version: 1.0", "Main-Class: test.Main", paste0("Class-Path: ", entry), ""), manifest)
    zip::zipr(jar, "META-INF/MANIFEST.MF", root = root, mode = "mirror")
    expect_error(protdcal:::pdc_read_manifest(jar), "unsafe", info = entry)
  }
  writeLines(c("Manifest-Version: 1.0", "Main-Class: test.Main", "main-class: other.Main", ""), manifest)
  zip::zipr(jar, "META-INF/MANIFEST.MF", root = root, mode = "mirror")
  expect_error(protdcal:::pdc_read_manifest(jar), "Duplicate")
})

test_that("manifest size is bounded before reading compressed content", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  manifest <- file.path(root, "META-INF", "MANIFEST.MF")
  jar <- file.path(root, "ProtDCal.jar")
  prefix <- "Manifest-Version: 1.0\nMain-Class: test.Main\nX-Padding: "
  for (size in c(1024L * 1024L, 1024L * 1024L + 1L)) {
    text <- paste0(prefix, strrep("a", size - nchar(prefix, type = "bytes")))
    con <- file(manifest, "wb")
    writeBin(charToRaw(text), con)
    close(con)
    zip::zipr(jar, "META-INF/MANIFEST.MF", root = root, mode = "mirror")
    if (size == 1024L * 1024L) {
      expect_identical(protdcal:::pdc_read_manifest(jar)$main_class, "test.Main")
    } else {
      expect_error(protdcal:::pdc_read_manifest(jar), "too large")
    }
  }
})

test_that("all declared dependencies and changed resource content are fingerprinted", {
  root <- make_engine_fixture(classpath = "lib/example.jar lib/second.jar")
  on.exit(unlink(root, recursive = TRUE))
  writeLines("second", file.path(root, "lib", "second.jar"))
  local_mocked_bindings(pdc_java_probe = mock_java_success, .package = "protdcal")
  engine <- pdc_engine(file.path(root, "ProtDCal.jar"))
  first <- pdc_doctor(engine, java = "fake-java")
  expect_true(first$available)
  expect_equal(length(first$manifest$classpath), 2L)
  expect_equal(nrow(first$files), 6L)
  writeLines("changed", file.path(root, "parameter.cfg"))
  second <- pdc_doctor(engine, java = "fake-java")
  expect_false(identical(first$files$sha256[first$files$role == "resource:parameter.cfg"],
                         second$files$sha256[second$files$role == "resource:parameter.cfg"]))
})

test_that("Java version detection supports established and modern formats", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  for (output in c('java version "1.8.0_514"', 'openjdk version "11.0.2"',
                   'openjdk 21.0.1 2023-10-17', 'java 17-ea')) {
    local_mocked_bindings(pdc_java_probe = function(java, timeout) {
      list(status = 0L, stdout = output, stderr = "", timeout = FALSE)
    }, .package = "protdcal")
    expect_true(pdc_doctor(pdc_engine(file.path(root, "ProtDCal.jar")), java = "fake-java")$available,
                info = output)
  }
})

test_that("Java probe errors, failures and bogus output are reported", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  engine <- pdc_engine(file.path(root, "ProtDCal.jar"))
  for (result in list(
    list(status = 1L, stdout = "", stderr = "failed", timeout = FALSE),
    list(status = NA_integer_, stdout = "", stderr = "", timeout = TRUE),
    list(status = 0L, stdout = "not java", stderr = "", timeout = FALSE)
  )) {
    local_mocked_bindings(pdc_java_probe = function(java, timeout) result, .package = "protdcal")
    report <- pdc_doctor(engine, java = "fake-java")
    expect_false(report$available)
    expect_true(any(report$checks$check == "java" & report$checks$status == "error"))
  }
  local_mocked_bindings(pdc_java_probe = function(java, timeout) stop("spawn failed"), .package = "protdcal")
  report <- pdc_doctor(engine, java = "fake-java")
  expect_false(report$available)
  expect_match(report$checks$detail[report$checks$check == "java"], "spawn failed")
})

test_that("doctor validates malformed inputs before probing", {
  root <- make_engine_fixture()
  on.exit(unlink(root, recursive = TRUE))
  engine <- pdc_engine(file.path(root, "ProtDCal.jar"))
  expect_error(pdc_doctor(list()), class = "protdcal_invalid_argument")
  expect_error(pdc_doctor(engine, java = ""), class = "protdcal_invalid_argument")
  expect_error(pdc_doctor(engine, timeout = 0), class = "protdcal_invalid_argument")
  expect_error(pdc_doctor(engine, timeout = Inf), class = "protdcal_invalid_argument")
  engine$jar <- NULL
  expect_error(pdc_doctor(engine), class = "protdcal_invalid_argument")
})

test_that("installed external engine and real Java can be diagnosed", {
  jar <- native_jar_path()
  java <- Sys.getenv("PROTDCAL_TEST_JAVA", unset = "")
  skip_if(!nzchar(jar) || !nzchar(java), "External ProtDCal and Java test paths are not configured")
  expect_true(file.exists(jar))
  expect_true(file.exists(java))
  report <- pdc_doctor(pdc_engine(jar), java = java)
  expect_true(report$available, info = paste(report$checks$detail[report$checks$status != "ok"], collapse = "; "))
  expect_false(report$execution_verified)
  expect_identical(report$engine_compatibility, "unverified")
  expect_true(length(report$manifest$classpath) > 0L)
  expect_true(all(grepl("^[0-9a-f]{64}$", report$files$sha256)))
})

test_that("the JAR runs with only the libraries command-line runs load", {
  env <- native_environment()
  full <- dirname(env$jar)
  if (!all(file.exists(file.path(full, pdc_jar_gui_libraries)))) skip("The full ProtDCal distribution is not configured")
  # The layout of the companion package protdcaljar: the JAR, CDK, JAMA and
  # the three resource files.
  slim <- file.path(withr::local_tempdir(), "protdcal")
  dir.create(file.path(slim, "lib"), recursive = TRUE)
  needed <- c("ProtDCal.jar", "lib/cdk-1-5-10.jar", "lib/Jama-1.0.2.jar", "parameter.cfg", "groups.gdm",
              "PropertyIndices.idx")
  expect_true(all(file.copy(file.path(full, needed), file.path(slim, needed))))
  report <- pdc_doctor(pdc_engine(file.path(slim, "ProtDCal.jar")), java = env$java)
  expect_true(report$available, info = paste(report$checks$detail[report$checks$status != "ok"], collapse = "; "))
  gui <- report$checks[report$checks$check %in% paste0("classpath:", pdc_jar_gui_libraries), ]
  expect_identical(nrow(gui), 8L)
  expect_true(all(gui$detail == "Absent; used only by the graphical interface"))
  expect_setequal(report$files$role, c("jar", "classpath:lib/cdk-1-5-10.jar", "classpath:lib/Jama-1.0.2.jar",
                                       paste0("resource:", c("parameter.cfg", "groups.gdm", "PropertyIndices.idx"))))

  seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", p2 = "GSKDEWRTAL")
  tags <- c("Mw_NO_PRT_N1", "HP_ES_NPR_Ar", "Gw(U)_NO_PRT_V", "Z1_ES_ARM_MX", "ISA_NO_PLR_G")
  a <- jar_run(seqs, tags, engine = pdc_engine(env$jar), java = env$java, decimals = -1)
  b <- jar_run(seqs, tags, engine = pdc_engine(file.path(slim, "ProtDCal.jar")), java = env$java, decimals = -1)
  expect_identical(b$raw_tokens, a$raw_tokens)
  expect_identical(b$residues, a$residues)

  # A library that command-line runs need may not be missing.
  file.remove(file.path(slim, "lib", "cdk-1-5-10.jar"))
  report <- pdc_doctor(pdc_engine(file.path(slim, "ProtDCal.jar")), java = env$java)
  expect_false(report$available)
  expect_true(any(report$checks$check == "classpath:lib/cdk-1-5-10.jar" & report$checks$status == "error"))
})

test_that("the Java probe converts its millisecond timeout to processx seconds", {
  seen <- NULL
  local_mocked_bindings(run = function(..., timeout) {
    seen <<- timeout
    list(status = 0L, stdout = "", stderr = "", timeout = FALSE)
  }, .package = "processx")
  pdc_java_probe("fake-java", 10000)
  expect_identical(seen, 10)
})
