# Real-engine runs of internal execution plans (checkpoint C03).

plan_fasta <- c(alpha = "ACDEFGHIKLMNPQRSTVWY", "b|2 x" = "AAAAAGGGGGWWYKRRMMMMLLLVVILNNQSTAA", one = "A", two = "AC",
                three = "GPG")

native_plan <- function(request, sequences = plan_fasta, ...) {
  env <- native_contract_environment()
  pdc_plan(sequences, request, pdc_engine(env$jar), java = env$java, ...)
}
plan_table <- function(run) {
  path <- tempfile()
  on.exit(unlink(path))
  writeBin(run$files[["request/request_Prot.txt"]], path)
  native_raw_table(path)
}

test_that("IDL and project plans run in isolation and return exactly the planned columns", {
  project <- list(indices = c("HP", "Gw(U)", "z", "Mw"), groups = c("PRT", "ARM", "g1"),
                  invariants = pdc_catalog("invariant")$id, modifier = "NO", bins = 7)
  custom <- list(properties = list(z = stats::setNames(c(1e-5, -2.5e10, 1 / 3, 4:20), pdc_property_order)),
                 groups = list(g1 = rbind(c(2, 4), c(7, 7))))
  parent <- file.path(tempdir(), "pdc p\u00e1rent \u00f1")
  dir.create(parent)
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  for (modifier in c("NO", "ES")) {
    project$modifier <- modifier
    plan <- native_plan(project, decimals = 6, geometric_zero = 2, harmonic_zero = 0,
                        properties = custom$properties, groups = custom$groups)
    run <- pdc_execute_plan(plan, parent = parent)
    expect_identical(run$status, 0L)
    expect_identical(run$stderr, "")
    table <- plan_table(run)
    expect_identical(dimnames(table), list(names(plan_fasta), plan$descriptors))
    # The same columns as exact tags with the same context give the same bytes.
    replay <- pdc_execute_plan(native_plan(list(tags = plan$descriptors), decimals = 6, geometric_zero = 2,
                                           harmonic_zero = 0, properties = custom$properties, groups = custom$groups),
                               parent = parent)
    expect_identical(plan_table(replay), table)
    expect_length(list.files(parent), 0L)
  }
  # Nothing was calculated in, or written to, the installation.
  root <- dirname(native_contract_environment()$jar)
  expect_length(list.files(root, pattern = "request", recursive = TRUE), 0L)
})

test_that("every descriptor the plan accepts is emitted, in order, and nothing else", {
  catalog <- pdc_catalog()
  ids <- function(type, category) {
    catalog$id[catalog$type == type & catalog$category %in% category & catalog$validation_status != "engine_unavailable"]
  }
  grid <- expand.grid(invariant = sub("^(MI|SI|TI)$", "\\15", ids("invariant", "aggregation")),
                      group = ids("group", c("residue", "property", "whole_protein")), modifier = c("NO", "ES"),
                      index = ids("index", "sequence"), stringsAsFactors = FALSE)
  tags <- paste(grid$index, grid$modifier, grid$group, grid$invariant, sep = "_")
  residue <- grid$group %in% ids("group", "residue")
  gap <- paste(grid$index, grid$group) %in% paste("Gw(U)", pdc_fasta_unavailable_index_group$group)
  refused <- grid$modifier == "NO" & (gap | (residue & grid$index != "W(U)" & !grid$invariant %in% c("N1", "N2", "N3")))
  expect_identical(c(length(tags), sum(refused)), c(26496L, 6873L))
  # 20 invariants x 20 residue groups x 17 indices, plus the Gw(U) gaps.
  # Refused for the stated reason, one by one for a sample and together.
  for (tag in tags[refused][seq(1L, sum(refused), length.out = 25L)]) {
    expect_error(pdc_plan_tags(tag, list()), class = "protdcal_unsupported_descriptor", info = tag)
  }
  run <- pdc_execute_plan(native_plan(list(tags = tags[!refused]), decimals = -1))
  expect_identical(run$stderr, "")
  table <- plan_table(run)
  expect_identical(dimnames(table), list(names(plan_fasta), tags[!refused]))
  expect_true(all(grepl("^-?[0-9][0-9,]*(\\.[0-9]+)?([eE]-?[0-9]+)?$", table)))
})

test_that("a hung engine is stopped at the limit and its workspace is removed", {
  parent <- tempfile("pdc hang ")
  dir.create(parent)
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  plan <- native_plan(list(tags = "Mw_NO_PRT_MI5"), timeout = 5)
  workspace <- NULL
  # The hanging tag cannot be planned; inject it after the last check.
  hang <- function(command, args, wd, env, timeout) {
    workspace <<- wd
    writeLines("Mw_NO_PRT_MI-5", file.path(wd, "request", "request.idl"))
    pdc_launch(command, args, wd, env, timeout)
  }
  elapsed <- system.time(expect_error(pdc_execute_plan(plan, launch = hang, parent = parent), class = "protdcal_timeout"))
  expect_lt(elapsed[["elapsed"]], 60)
  # On Windows this also shows that Java released the JAR, i.e. was killed.
  expect_false(dir.exists(workspace))
  expect_length(list.files(parent), 0L)
})

test_that("hostile Java environment variables do not affect a run", {
  old <- Sys.getenv(c("JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS"), unset = NA)
  on.exit({
    Sys.unsetenv(names(old)[is.na(old)])
    if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
  }, add = TRUE)
  plan <- native_plan(list(tags = "Mw_NO_PRT_N1"))
  Sys.setenv(JAVA_TOOL_OPTIONS = "-Duser.language=de", "_JAVA_OPTIONS" = "-Xmx1k")
  # The version probe reports the variables, so it must ignore them as well.
  run <- pdc_execute_plan(plan)
  expect_identical(run$stderr, "")
  expect_identical(unname(plan_table(run)["alpha", ]), "2,375.000")
})
