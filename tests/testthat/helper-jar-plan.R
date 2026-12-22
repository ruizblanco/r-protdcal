# Plans on a dummy engine, for tests that never start Java.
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
