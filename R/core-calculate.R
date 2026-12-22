# The shared front end of every engine (R/core-engine.R): request, input,
# chunks, serial or parallel execution, and the result table.

# Contiguous chunks of similar total length, in input order.
pdc_chunks <- function(proteins, count) {
  sizes <- vapply(proteins, function(p) length(p$residues), numeric(1))
  count <- max(1L, min(count, length(proteins)))
  breaks <- cumsum(sizes) / sum(sizes)
  index <- pmin(count, floor(breaks * count - 1e-9) + 1L)
  unname(split(seq_along(proteins), index))
}

pdc_check_workers <- function(workers) {
  if (!is.numeric(workers) || length(workers) != 1L || is.na(workers) || workers < 1 || workers %% 1 != 0) {
    pdc_abort("`workers` must be a positive whole number.", class = "protdcal_invalid_argument", argument = "workers")
  }
  as.integer(workers)
}

# Run the chunks with the engine, serially or on a cluster. Each worker loads
# the package once and receives only the engine, the job and its chunk.
pdc_parallel_map <- function(chunks, proteins, engine, job, workers, cluster) {
  if (is.null(cluster) && workers <= 1L) {
    return(lapply(chunks, function(chunk) pdc_plugin_run(engine, job, proteins[chunk])))
  }
  if (is.null(cluster)) {
    cluster <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
  }
  path <- getNamespaceInfo("protdcal", "path")
  dev <- isNamespaceLoaded("pkgload") && pkgload::is_dev_package("protdcal")
  # Worker functions get the global environment: a closure over this frame
  # would send every protein with every task.
  setup <- function(path, dev) {
    if (dev) pkgload::load_all(path, quiet = TRUE, export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    else loadNamespace("protdcal")
    NULL
  }
  task <- function(part, engine, job) utils::getFromNamespace("pdc_plugin_run", "protdcal")(engine, job, part)
  environment(setup) <- environment(task) <- globalenv()
  parallel::clusterCall(cluster, setup, path, dev)
  parallel::clusterApply(cluster, lapply(chunks, function(chunk) proteins[chunk]), task, engine = engine, job = job)
}

#' Calculate ProtDCal descriptors
#'
#' The help page is maintained by hand in man/pdc_calculate.Rd.
#' @export
pdc_calculate <- function(x, descriptors = NULL, project = NULL, engine = pdc_engine_r(),
                          properties = list(), groups = list(), settings = list(), workers = 1L, cluster = NULL) {
  engine <- pdc_as_engine(engine)
  workers <- pdc_check_workers(workers)
  request <- pdc_request(descriptors, project, properties, groups, settings)
  proteins <- pdc_as_proteins(x)
  job <- pdc_plugin_prepare(engine, request, proteins)
  count <- if (is.null(cluster)) workers else length(cluster)
  chunks <- pdc_chunks(proteins, if (count > 1L) pdc_plugin_chunks(engine, count, proteins) else 1L)
  parts <- pdc_parallel_map(chunks, proteins, engine, job, workers, cluster)
  columns <- c(request$tags, request$functions)
  for (part in parts) {
    if (!is.numeric(part) || !is.matrix(part) || ncol(part) != length(columns)) {
      pdc_abort("The engine returned a table of the wrong shape.", class = "protdcal_engine_error",
                engine = class(engine)[[1L]])
    }
  }
  values <- do.call(rbind, parts)
  values <- values[order(unlist(chunks)), , drop = FALSE]
  values[!is.finite(values)] <- NA_real_
  result <- data.frame(id = names(proteins), stringsAsFactors = FALSE)
  result <- cbind(result, as.data.frame(unname(values), stringsAsFactors = FALSE))
  names(result) <- c("id", columns)
  rownames(result) <- NULL
  attr(result, "engine") <- pdc_plugin_describe(engine, job, lapply(parts, attr, "provenance"))
  result
}
