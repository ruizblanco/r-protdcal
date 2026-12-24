# Cost of the shared front end (R/core-engine.R, R/core-calculate.R):
#  1. dispatch overhead: pdc_calculate() against the R engine's internal calls,
#     on a tiny request where overhead dominates;
#  2. the JAR through the front end, serial and with workers, against the JAR
#     wrapper's runner called directly (pdc_run_plan()), and the R engine on the same request;
#  3. the Java garbage collector: CPU time of one JAR run and wall time of four
#     concurrent runs, with the wrapper's fixed arguments (-XX:+UseSerialGC)
#     and with Java's default parallel collector (the wrapper accepts no other
#     arguments, so this section stages and launches the runs itself).
#
# Needs PROTDCAL_TEST_JAR and PROTDCAL_TEST_JAVA for part 2.
# Usage: Rscript benchmarks/engines.R [n_sequences] [repeats]
# Writes tables to stdout. Timings are wall-clock seconds.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(trailingOnly = TRUE)
n_seq <- if (length(args) >= 1L) as.integer(args[[1L]]) else 2000L
repeats <- if (length(args) >= 2L) as.integer(args[[2L]]) else 3L
time_it <- function(expr) unname(system.time(expr)[["elapsed"]])

# 1. Dispatch overhead -------------------------------------------------------
tiny <- c(a = "MKTAYIAKQR", b = "ACDEFGHIK")
tiny_tags <- c("Mw_NO_PRT_N1", "HP_NO_NPR_Ar")
direct <- function() {
  ctx <- pdc_context()
  req <- pdc_compile_request(tiny_tags, ctx)
  req$functions <- character()
  pdc_evaluate_chunk(pdc_as_proteins(tiny), req, ctx)
}
calls <- 500L
front <- time_it(for (i in seq_len(calls)) pdc_calculate(tiny, tiny_tags))
inner <- time_it(for (i in seq_len(calls)) direct())
cat(sprintf("Dispatch: pdc_calculate %.3f ms per call, internal calls %.3f ms, overhead %.3f ms per call\n\n",
            1000 * front / calls, 1000 * inner / calls, 1000 * (front - inner) / calls))

# 2. Engines on the same request --------------------------------------------
set.seed(1)
lengths <- pmax(30L, round(stats::rlnorm(n_seq, log(250), 0.5)))
sequences <- vapply(lengths, function(n) paste(sample(pdc_aa1, n, replace = TRUE), collapse = ""), "")
names(sequences) <- sprintf("s%05d", seq_len(n_seq))

# Tags both engines calculate: on the JAR wrapper's allowlist and in the R
# engine's grammar.
registry <- pdc_registry()
indices <- registry$id[registry$type == "index" & registry$category == "sequence" &
                         registry$validation_status != "engine_unavailable"]
grid <- expand.grid(invariant = c("N1", "Ar", "V", "MX", "Q2"), group = c("PRT", "NPR", "PLR", "AHR", "BSR"),
                    modifier = c("NO", "ES"), index = indices, stringsAsFactors = FALSE)
tags <- paste(grid$index, grid$modifier, grid$group, grid$invariant, sep = "_")
both <- vapply(tags, function(tag) {
  !inherits(try(pdc_plan_tags(tag, list(properties = list(), groups = list())), silent = TRUE), "try-error") &&
    !inherits(try(pdc_parse_descriptors(tag), silent = TRUE), "try-error")
}, logical(1))
tags <- tags[both]
cat(sprintf("%d sequences (median length %d), %d descriptors\n", n_seq, as.integer(stats::median(lengths)), length(tags)))

rows <- list()
add <- function(label, workers, seconds) {
  rows[[length(rows) + 1L]] <<- data.frame(engine = label, workers = workers, seconds = round(stats::median(seconds), 2),
                                           min = round(min(seconds), 2), max = round(max(seconds), 2))
}
best <- function(run) vapply(seq_len(repeats), function(i) time_it(run()), numeric(1))

for (w in c(1L, 4L)) add("R engine", w, best(function() pdc_calculate(sequences, tags, workers = w)))
jar_path <- Sys.getenv("PROTDCAL_TEST_JAR")
java <- Sys.getenv("PROTDCAL_TEST_JAVA")
if (nzchar(jar_path) && file.exists(jar_path)) {
  java <- if (nzchar(java)) java else NULL
  ns <- asNamespace("protdcal")
  add("JAR, wrapper runner directly", 1L,
      best(function() ns$pdc_run_plan(ns$pdc_plan(sequences, list(tags = tags), pdc_engine(jar_path), java = java,
                                                  decimals = -1), sentinel = "na")))
  jar <- pdc_engine_jar(jar_path, java = java)
  for (w in c(1L, 2L, 4L)) {
    add("JAR via pdc_calculate()", w, suppressWarnings(best(function() pdc_calculate(sequences, tags, engine = jar, workers = w))))
  }
  a <- pdc_calculate(sequences, tags, engine = jar)
  b <- pdc_calculate(sequences, tags)
  rel <- abs(as.matrix(a[, -1L]) - as.matrix(b[, -1L])) / pmax(1, abs(as.matrix(a[, -1L])))
  # D018 (the GLN/GLU values of IP, Pa, Pb, Z1-Z3, ECI; Pt from Levitt) and
  # D066 (the unfolded areas of Gs(U)) are the only corrections these tags meet.
  index <- pdc_parse_descriptors(tags)$index
  d018 <- index %in% c("IP", "Pa", "Pb", "Z1", "Z2", "Z3", "ECI", "Pt", "DGel")
  d066 <- index == "Gs(U)"
  cat(sprintf(paste("JAR against R engine: %d values; without the D018 and D066 indices largest relative difference %.2g,",
                    "NA in the same places: %s; D018 indices: %.1f %%, Gs(U) (D066): %.1f %% of their values differ\n"),
              length(rel), max(rel[, !d018 & !d066], na.rm = TRUE), identical(is.na(a[, -1L]), is.na(b[, -1L])),
              100 * mean(rel[, d018] > 1e-9, na.rm = TRUE), 100 * mean(rel[, d066] > 1e-9, na.rm = TRUE)))
}
print(do.call(rbind, rows), row.names = FALSE)

# 3. Garbage collector ---------------------------------------------------------
if (nzchar(jar_path) && file.exists(jar_path)) {
  fingerprint <- pdc_fingerprint_engine(pdc_engine(jar_path), java)
  start <- function(seqs, extra) {
    plan <- pdc_build_plan(seqs, list(tags = tags), fingerprint, -1L, 0L, 0L, list(), list(), 604800L, 1024L)
    root <- tempfile("pdc-gc-")
    pdc_stage_workspace(plan, root)
    # The wrapper runs Java with the serial collector; "parallel" removes it.
    args <- pdc_java_arguments(plan)
    if (identical(extra, "parallel")) args <- setdiff(args, "-XX:+UseSerialGC")
    list(root = root, plan = plan,
         process = processx::process$new(plan$engine$java, args, wd = root, env = pdc_java_environment(),
                                         stdout = tempfile(), stderr = tempfile(), cleanup_tree = TRUE))
  }
  finish <- function(run) {
    run$process$wait()
    files <- list.files(file.path(run$root, "output"), recursive = TRUE, all.files = TRUE)
    raw <- structure(list(plan = run$plan, status = run$process$get_exit_status(), stdout = "", stderr = "",
                          files = stats::setNames(lapply(files, function(f) {
                            path <- file.path(run$root, "output", f)
                            readBin(path, "raw", n = file.size(path))
                          }), files), verified = FALSE), class = "protdcal_raw_run")
    table <- pdc_check_table(raw, "na")$data
    pdc_remove_workspace(run$root)
    table
  }
  gc_rows <- list()
  for (extra in c("parallel", "serial")) {
    label <- if (extra == "serial") "-XX:+UseSerialGC (wrapper)" else "Java default (parallel collector)"
    # One run: CPU time against wall time.
    t0 <- Sys.time()
    run <- start(sequences, extra)
    handle <- run$process$as_ps_handle()
    cpu <- c(user = 0, system = 0)
    while (run$process$is_alive()) {
      Sys.sleep(0.5)
      now <- try(ps::ps_cpu_times(handle), silent = TRUE)
      if (!inherits(now, "try-error")) cpu <- now[c("user", "system")]
    }
    one <- finish(run)
    wall1 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    # Four concurrent runs on quarters of the proteins.
    t0 <- Sys.time()
    quarters <- split(seq_along(sequences), cut(seq_along(sequences), 4L, labels = FALSE))
    runs <- lapply(quarters, function(i) start(sequences[i], extra))
    parts <- lapply(runs, finish)
    wall4 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    stopifnot(identical(unname(as.matrix(do.call(rbind, parts)[, -1L])), unname(as.matrix(one[, -1L]))))
    gc_rows[[label]] <- data.frame(java = label, one_run_wall = round(wall1, 1), one_run_cpu = round(sum(cpu), 1),
                                   four_concurrent_wall = round(wall4, 1))
  }
  cat("\nJava garbage collector (values identical with both):\n")
  print(do.call(rbind, gc_rows), row.names = FALSE)
}
