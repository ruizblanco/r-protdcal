# Execution plan, staging and launch control without a real engine: the
# "engine" here is a dummy file and Java is never started.

plan_sha <- function(char) strrep(char, 64L)
plan_engine <- function(...) {
  utils::modifyList(list(root = "/engine", files = c(ProtDCal.jar = pdc_characterized_jars), java = "/bin/java",
                         java_sha256 = plan_sha("b"), java_version = "openjdk version \"1.8\"",
                         platform = R.version$platform), list(...))
}
build_plan <- function(sequences = c(a = "ACDE"), request = list(tags = "Mw_NO_PRT_N1"), engine = plan_engine(),
                       decimals = 3, geometric_zero = 0, harmonic_zero = 0, properties = list(), groups = list(),
                       timeout = 60, memory_mb = 512) {
  pdc_build_plan(sequences, request, engine, decimals, geometric_zero, harmonic_zero, properties, groups,
                 timeout, memory_mb)
}
plan_project <- function(indices = "Mw", groups = "PRT", invariants = "N1", modifier = "NO", bins = 50) {
  list(indices = indices, groups = groups, invariants = invariants, modifier = modifier, bins = bins)
}
custom_property <- function(values = 1:20) stats::setNames(values, pdc_property_order)
rendered <- function(plan) lapply(pdc_render_inputs(plan), function(x) strsplit(rawToChar(x), "\n", fixed = TRUE)[[1L]])

# A dummy installation whose files match the plan, so that staging is real.
local_dummy_plan <- function(..., env = parent.frame()) {
  root <- local_directory(env)
  dir.create(file.path(root, "lib"))
  writeLines("not a jar", file.path(root, "ProtDCal.jar"))
  writeLines("dependency", file.path(root, "lib", "x.jar"))
  writeLines("not java", file.path(root, "java"))
  files <- c("ProtDCal.jar", "lib/x.jar")
  sha <- vapply(file.path(root, files), pdc_sha256, character(1), USE.NAMES = FALSE)
  testthat::local_mocked_bindings(
    pdc_characterized_jars = sha[[1L]],
    pdc_java_probe = function(java, timeout) list(stdout = "", stderr = "openjdk version \"1.8\"\n"), .env = env)
  build_plan(engine = plan_engine(root = root, files = stats::setNames(sha, files), java = file.path(root, "java"),
                                  java_sha256 = pdc_sha256(file.path(root, "java"))), ...)
}
local_directory <- function(env) {
  path <- tempfile("pdc dummy ")
  dir.create(path)
  do.call(on.exit, list(substitute(unlink(p, recursive = TRUE), list(p = path)), add = TRUE), envir = env)
  path
}
new_parent <- function() {
  path <- tempfile("pdc parent ")
  dir.create(path)
  path
}

forbidden_tags <- c(
  "wCO_NO_PRT_N1", "wCO_Mw_PRT_N1", "PRT_wNc_HP_N1", "wCLQ_ES_PRT_Ar", "wRG_NO_PRT_N1", "WCO_NO_PRT_N1",
  "wCO(Mw)_NO_PRT_N1", "wCO:Mw_NO_PRT_N1", "A_NO_PRT_N1", "Phi_NO_PRT_N1", "Gw(F)_NO_PRT_N1", "lnfd_NO_PRT_N1",
  "lnFD_NO_PRT_N1", "wTCD_NO_PRT_N1", "Mw_NO_HEX_N1", "Mw_NO_INT_N1", "Vm_NO_PRT_N1", "Anp_NO_PRT_N1", "At_ES_PRT_N1",
  "Mw_NO_ALA_Ar", "Mw_NO_ALA_MI5", "Gw(U)_NO_ALA_N1", "Gw(U)_NO_ALR_Ar", "Mw_NO_PRT_MI", "Mw_NO_PRT_MI0",
  "Mw_NO_PRT_MI050", "Mw_NO_PRT_MI-5", "Mw_NO_PRT_MIx", "Mw_NO_PRT_MI10001", "Mw_NO_PRT_MI3000000000",
  "Mw_KH3_PRT_N1", "Mw_IB_PRT_N1", "Mw_AC0_PRT_N1", "Mw_AC2_PRT_N1", "Mw_GR2_PRT_N1", "Mw_NO3_PRT_N1",
  "PRT_Mw_NO_N1", "PRT_Mw_NO__N1", "Mw_NO_PRT_N1_", "Mw_NO_PRT", "mw_NO_PRT_N1", " Mw_NO_PRT_N1", "Mw_NO_PRT_N1 ",
  "Mw_NO_PRT_N1\n", "Mw_NO_PRT_MI5\n", "Mw_NO_PRT_N1\nwCO_NO_PRT_N1", "Mw_NO_PRT_N1\rwCO_NO_PRT_N1", "Mw\t_NO_PRT_N1", "\ufeffMw_NO_PRT_N1", "#Mw_NO_PRT_N1",
  "Energy_NO_PRT_N1", "custom_NO_PRT_N1", "Mw_NO_1_N1", "")

test_that("forbidden, undefined and silently dropped tags cannot enter a plan", {
  for (tag in forbidden_tags) {
    expect_error(build_plan(request = list(tags = tag)), class = "protdcal_error", info = tag)
    expect_error(build_plan(request = list(tags = c("Mw_NO_PRT_N1", tag))), class = "protdcal_error", info = tag)
  }
  expect_error(build_plan(request = list(tags = "wCO_Mw_PRT_N1")), class = "protdcal_forbidden_weighting")
  expect_error(build_plan(request = list(tags = "wCO_NO_PRT_N1")), class = "protdcal_unverified_descriptor")
  expect_error(build_plan(request = list(tags = "Mw_NO_ALA_Ar")), class = "protdcal_unsupported_descriptor")
  expect_error(build_plan(request = list(tags = c("Mw_NO_PRT_N1", "Mw_NO_PRT_N1"))), class = "protdcal_duplicate_descriptor")
  for (bad in list(character(), NA_character_, 1, NULL, list("Mw_NO_PRT_N1"))) {
    expect_error(build_plan(request = list(tags = bad)), class = "protdcal_error")
  }
})

test_that("projects expand to exact columns and obey the same allowlist", {
  plan <- build_plan(request = plan_project(c("HP", "Mw"), c("PRT", "ARM"), c("MI", "N1"), "ES", 7))
  expect_identical(plan$descriptors, c(
    "HP_ES_PRT_MI7", "HP_ES_PRT_N1", "HP_ES_ARM_MI7", "HP_ES_ARM_N1",
    "Mw_ES_PRT_MI7", "Mw_ES_PRT_N1", "Mw_ES_ARM_MI7", "Mw_ES_ARM_N1"))
  bad <- list(plan_project("wCO"), plan_project("Phi"), plan_project("Vm"), plan_project(groups = "HEX"),
              plan_project(groups = "ALA", invariants = "Ar"), plan_project("Gw(U)", "ALA"), plan_project(invariants = "MI5"),
              plan_project(modifier = "KH"), plan_project(modifier = "AC2"), plan_project(modifier = c("NO", "ES")),
              plan_project(bins = 0), plan_project(bins = -5), plan_project(bins = 2.5), plan_project(bins = 1e5),
              plan_project(indices = c("Mw", "Mw")), plan_project(indices = character()),
              c(plan_project(), list("wCO:" = "Mw")), c(plan_project(), list(tags = "Mw_NO_PRT_N1")),
              plan_project()[-1L], list(), NULL, "Mw_NO_PRT_N1", list("Mw_NO_PRT_N1"))
  for (request in bad) expect_error(build_plan(request = request), class = "protdcal_error", info = deparse(request)[[1L]])
})

test_that("sequences and identifiers the engine mishandles are refused", {
  good <- c("sp|P1|X y" = "ACDEFGHIKLMNPQRSTVWY", b = "A")
  expect_identical(build_plan(sequences = good)$sequences, good)
  bad <- list(c(a = "acde"), c(a = "AC-E"), c(a = "AXC"), c(a = "AUC"), c(a = "AC*"), c(a = "A C"), c(a = "AC\n>b\nAC"),
              c(a = "AC\n"), c(a = ""), c(a = NA), character(), "ACDE", c(a = "AC", a = "GG"), c(a = "AC", "GG"), list(a = "AC"),
              stats::setNames("AC", " a"), stats::setNames("AC", "a "), stats::setNames("AC", "a\tb"),
              stats::setNames("AC", "a\n"), stats::setNames("AC", "a\nb"), stats::setNames("AC", "prot\u00e9ine"), stats::setNames("AC", NA))
  for (sequences in bad) {
    expect_error(build_plan(sequences = sequences), class = "protdcal_invalid_plan", info = deparse(sequences))
  }
})

test_that("settings, limits and resources are bounded and typed", {
  for (name in c("decimals", "geometric_zero", "harmonic_zero", "timeout", "memory_mb")) {
    for (value in list(-2, 1.5, NA, Inf, "3", c(1, 2), NULL, 1e9)) {
      expect_error(do.call(build_plan, stats::setNames(list(value), name)), class = "protdcal_invalid_plan", info = name)
    }
  }
  expect_error(build_plan(timeout = 0), class = "protdcal_invalid_plan")
  one <- function(name, value = custom_property()) stats::setNames(list(value), name)
  for (name in c("Mw", "mw", "wCO", "WCO", "wTCD", "Energy", "EP1", "SIKA10", "PIPAvg", "DGfold", "PRT", "N1", "NO",
                 "my_P", "my P", "my-P", "1p", "", NA, "p\n", "\u00e9", strrep("a", 33))) {
    expect_error(build_plan(properties = one(name)), class = "protdcal_invalid_plan", info = name)
  }
  expect_error(build_plan(properties = list(custom_property())), class = "protdcal_invalid_plan")
  expect_error(build_plan(properties = c(one("z"), one("Z"))), class = "protdcal_invalid_resource")
  expect_error(build_plan(properties = one("z"), groups = list(z = cbind(1, 2))), class = "protdcal_invalid_resource")
  for (value in list(1:20, custom_property()[-1L], replace(custom_property(), 1L, NA), replace(custom_property(), 1L, Inf),
                     stats::setNames(1:20, rep("ALA", 20)), as.list(custom_property()), "x")) {
    expect_error(build_plan(properties = one("z", value)), class = "protdcal_invalid_resource")
  }
  for (value in list(cbind(3, 2), cbind(0, 2), cbind(1.5, 2), cbind(1, NA), 1:2, cbind(1, 2, 3), matrix(1, 0, 2),
                     rbind(c(1, 5), c(5, 9)), cbind("1", "2"))) {
    expect_error(build_plan(groups = one("g", value)), class = "protdcal_invalid_resource")
  }
})

test_that("only a characterized, well-formed engine fingerprint is accepted", {
  expect_error(build_plan(engine = plan_engine(files = c(ProtDCal.jar = plan_sha("a")))),
               class = "protdcal_uncharacterized_engine")
  jar <- c(ProtDCal.jar = pdc_characterized_jars)
  bad <- list(plan_engine(files = c(jar, "../evil.jar" = plan_sha("a"))), plan_engine(files = c(jar, "/evil.jar" = plan_sha("a"))),
              plan_engine(files = c(jar, "lib\\evil.jar" = plan_sha("a"))), plan_engine(files = c(jar, jar)),
              plan_engine(files = unname(jar)), plan_engine(java_sha256 = "x"), plan_engine(java = c("java", "-Dx")),
              plan_engine(extra = "x"), plan_engine()[-1L], list(), NULL)
  for (engine in bad) expect_error(build_plan(engine = engine), class = "protdcal_invalid_plan")
})

test_that("all engine files are generated from typed fields", {
  plan <- build_plan(sequences = c(a = "ACDE", b = "GG"),
                     request = plan_project(c("z", "Mw"), c("PRT", "g1"), c("N1", "MI"), "ES", 9),
                     decimals = 5, geometric_zero = 1, harmonic_zero = 2,
                     properties = list(z = rev(custom_property(c(0.1, 1e-20, 1 / 3, 4:20)))),
                     groups = list(g1 = rbind(c(7, 7), c(2, 4))))
  files <- rendered(plan)
  expect_named(files, c("input/sequences.fasta", "parameter.cfg", "PropertyIndices.idx", "groups.gdm", "request/request.proj"))
  expect_identical(files[["input/sequences.fasta"]], c(">a", "ACDE", ">b", "GG"))
  expect_length(files$parameter.cfg, 14L)
  expect_identical(files$parameter.cfg[11:14], c("decimalNumbers=5", "geometricMeanOption=1", "armonicMeanOption=2", "outputOrder=1"))
  # Values are written in the engine's positional order and read back exactly.
  values <- strsplit(files$PropertyIndices.idx, " ", fixed = TRUE)[[2L]]
  expect_identical(values[[1L]], "z")
  expect_identical(as.numeric(values[-1L]), c(0.1, 1e-20, 1 / 3, 4:20))
  expect_identical(files$groups.gdm, c("RangeGroup g1", "", "2 0 4 0", "7 0 7 0", "END Group", "FINISH"))
  project <- files[["request/request.proj"]]
  expect_identical(project[1:6], c("directory:", "input", "indices:", "Mw,", "user-defined:", "z,"))
  expect_identical(project[c(12L, 14L)], c("4.0,8.0,5.0,9.4,3.0,9,5,3", "5,1,2,4,fasta,true"))
  expect_identical(plan$descriptors[c(1L, 5L)], c("Mw_ES_PRT_N1", "z_ES_PRT_N1"))

  idl <- build_plan(request = list(tags = c("Mw_NO_PRT_N1", "HP_ES_ALA_MI5")))
  files <- rendered(idl)
  expect_identical(files[["request/request.idl"]], idl$descriptors)
  expect_identical(files$groups.gdm, "FINISH")
  expect_length(files$PropertyIndices.idx, 1L)
  bytes <- unlist(pdc_render_inputs(plan))
  expect_false(any(bytes == as.raw(13)) || any(bytes > as.raw(127)))
  expect_identical(pdc_java_arguments(idl), c(
    "-Djava.awt.headless=true", "-Duser.language=en", "-Duser.country=US", "-Xmx512m", "-jar", "ProtDCal.jar",
    "-f", "fasta", "-i", "input", "-x", "request", "-o", "output"))
  expect_identical(pdc_java_arguments(plan)[7:10], c("-p", "request", "-o", "output"))
})

test_that("a plan is reproducible, survives serialization, and drops foreign attributes", {
  tags <- structure(c(x = "Mw_NO_PRT_N1"), note = "n")
  plan <- build_plan(request = list(tags = tags), decimals = 3, properties = list(z = custom_property()))
  expect_identical(plan$request$tags, "Mw_NO_PRT_N1")
  expect_identical(pdc_validate_plan(plan), plan)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(plan, path)
  expect_identical(pdc_validate_plan(readRDS(path)), plan)
  expect_identical(build_plan(decimals = 3L), build_plan(decimals = 3))
})

test_that("tampered plans are refused before anything is staged or launched", {
  plan <- local_dummy_plan()
  parent <- new_parent()
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  launched <- 0L
  spy <- function(...) {
    launched <<- launched + 1L
    list(status = 0L, stdout = "", stderr = "", timeout = FALSE)
  }
  attempt <- function(plan) pdc_execute_plan(plan, launch = spy, parent = parent)
  for (tag in forbidden_tags) {
    # Both the request and the derived column list are edited consistently.
    bad <- plan
    bad$request$tags <- tag
    bad$descriptors <- tag
    expect_error(attempt(bad), class = "protdcal_error", info = tag)
  }
  changes <- list(
    function(p) { p$descriptors <- "wCO_Mw_PRT_N1"; p },
    function(p) { p$request <- c(plan_project("wCO"), list("wCO:" = "Mw")); p },
    function(p) { p$request$raw_lines <- c("wCO:", "Mw,"); p },
    function(p) { p$extra <- "-Dx=y"; p },
    function(p) { p$schema <- 2L; p },
    function(p) { p$catalog <- "0"; p },
    function(p) { p$settings$decimals <- "3,0,0,-1,pdb"; p },
    function(p) { p$settings$decimals <- 3; p },
    function(p) { p$settings$windexID <- 2L; p },
    function(p) { p$limits$timeout <- Inf; p },
    function(p) { p$limits$memory_mb <- "512m -javaagent:x"; p },
    function(p) { p$sequences <- c(a = "AC\n>b"); p },
    function(p) { p$resources$properties <- list(Mw = custom_property()); p },
    function(p) { p$resources$groups <- list(g = "1 0 4 0"); p },
    function(p) { p$engine$files[["lib/x.jar"]] <- "x"; p },
    function(p) { p$engine$files[["ProtDCal.jar"]] <- plan_sha("a"); p },
    function(p) unclass(p),
    function(p) structure(list(), class = "protdcal_plan"),
    function(p) NULL)
  for (i in seq_along(changes)) expect_error(attempt(changes[[i]](plan)), class = "protdcal_error", info = i)
  expect_identical(launched, 0L)
  expect_length(list.files(parent, all.files = TRUE, no.. = TRUE), 0L)
  # The untouched plan does launch, so the refusals above are meaningful.
  expect_s3_class(attempt(plan), "protdcal_raw_run")
  expect_identical(launched, 1L)
})

test_that("changed engine files, Java, or workspace contents stop the run before launch", {
  plan <- local_dummy_plan()
  parent <- new_parent()
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  never <- function(...) stop("launched")
  attempt <- function(class) {
    expect_error(pdc_execute_plan(plan, launch = never, parent = parent), class = class)
    expect_length(list.files(parent), 0L)
  }
  replace_file <- function(name, text) writeLines(text, file.path(plan$engine$root, name))
  replace_file("lib/x.jar", "changed")
  attempt("protdcal_workspace_error")
  unlink(file.path(plan$engine$root, "lib/x.jar"))
  suppressWarnings(attempt("protdcal_workspace_error"))
  replace_file("lib/x.jar", "dependency")
  replace_file("ProtDCal.jar", "changed")
  attempt("protdcal_workspace_error")
  unlink(file.path(plan$engine$root, "ProtDCal.jar"))
  suppressWarnings(attempt("protdcal_workspace_error"))
  replace_file("ProtDCal.jar", "not a jar")
  replace_file("java", "changed")
  attempt("protdcal_invalid_engine")
  replace_file("java", "not java")
  testthat::with_mocked_bindings(attempt("protdcal_invalid_engine"),
    pdc_java_probe = function(java, timeout) list(stdout = "", stderr = "openjdk version \"17\"\n"))
  expect_error(pdc_execute_plan(plan, launch = never, parent = file.path(parent, "missing")), class = "protdcal_workspace_error")

  root <- file.path(parent, "manual")
  pdc_stage_workspace(plan, root)
  expect_silent(pdc_verify_workspace(plan, root))
  expect_error(pdc_stage_workspace(plan, root), class = "protdcal_workspace_error")
  spoil <- function(name, text) {
    path <- file.path(root, name)
    before <- if (file.exists(path)) readBin(path, "raw", file.size(path))
    writeLines(text, path)
    expect_error(pdc_verify_workspace(plan, root), class = "protdcal_workspace_error", info = name)
    if (is.null(before)) unlink(path) else writeBin(before, path)
    expect_silent(pdc_verify_workspace(plan, root))
  }
  spoil("request/request.idl", "wCO_Mw_PRT_N1")
  spoil("request/second.idl", "wCO_Mw_PRT_N1")
  spoil("request/request.proj", "wCO:")
  spoil("input/extra.fasta", ">x")
  spoil("output/request_Prot.txt", "stale")
  spoil("parameter.cfg", "[Parameter]")
  spoil(".hidden", "x")
})

test_that("the workspace is removed after success, launch errors, timeouts and interrupts", {
  plan <- local_dummy_plan()
  parent <- new_parent()
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  seen <- NULL
  run <- function(result) {
    pdc_execute_plan(plan, parent = parent, launch = function(command, args, wd, env, timeout) {
      seen <<- list(command = command, args = args, wd = wd, env = env, timeout = timeout)
      dir.create(file.path(wd, "output", "request"))
      writeLines("x", file.path(wd, "output", "request", "request_Prot.txt"))
      result()
    })
  }
  gone <- function() {
    expect_identical(normalizePath(dirname(seen$wd)), normalizePath(parent))
    expect_false(dir.exists(seen$wd))
    expect_length(list.files(parent), 0L)
  }
  out <- run(function() list(status = 3L, stdout = "o", stderr = "e", timeout = FALSE))
  gone()
  expect_identical(out[c("status", "stdout", "stderr", "verified")], list(status = 3L, stdout = "o", stderr = "e", verified = FALSE))
  expect_named(out$files, "request/request_Prot.txt")
  expect_identical(seen$args, pdc_java_arguments(plan))
  expect_identical(seen$timeout, 60L)
  expect_error(run(function() stop("no such file")), "no such file", class = "protdcal_launch_error")
  gone()
  timeout <- tryCatch(run(function() list(status = NA, stdout = "partial", stderr = "", timeout = TRUE)), protdcal_timeout = identity)
  expect_identical(timeout$stdout, "partial")
  gone()
  interrupted <- tryCatch(run(function() signalCondition(structure(class = c("interrupt", "condition"), list()))),
                          interrupt = function(e) "interrupted")
  expect_identical(interrupted, "interrupted")
  gone()
})

test_that("a workspace that cannot be removed is reported, not ignored", {
  root <- new_parent()
  on.exit(base::unlink(root, recursive = TRUE), add = TRUE)
  testthat::with_mocked_bindings(
    expect_warning(expect_false(pdc_remove_workspace(root)), class = "protdcal_cleanup_warning"),
    unlink = function(...) 1L, Sys.sleep = function(time) NULL, .package = "base")
})

test_that("inherited Java option variables never reach the engine", {
  env <- c(PATH = "p", JAVA_TOOL_OPTIONS = "-javaagent:x", "_JAVA_OPTIONS" = "x", JDK_JAVA_OPTIONS = "x", ClassPath = "x",
           "=C:" = "C:\\", HOME = "h")
  expect_identical(pdc_java_environment(env), c(PATH = "p", HOME = "h"))
  expect_true("PATH" %in% toupper(names(pdc_java_environment())))
})

test_that("numbers are written so that they read back exactly", {
  x <- c(0, -1.5, 0.1, 1 / 3, 2 / 3, 1e-300, 123456789.123456789, 5e22, .Machine$double.eps, 100)
  expect_identical(as.numeric(pdc_number_text(x)), x)
  expect_identical(pdc_number_text(c(0.1, 100)), c("0.1", "100"))
})
