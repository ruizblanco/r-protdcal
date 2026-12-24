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
# At most one process per chunk is started.
pdc_parallel_map <- function(chunks, proteins, engine, job, workers, cluster) {
  if (is.null(cluster) && min(workers, length(chunks)) <= 1L) {
    return(lapply(chunks, function(chunk) pdc_plugin_run(engine, job, proteins[chunk])))
  }
  if (is.null(cluster)) {
    cluster <- parallel::makePSOCKcluster(min(workers, length(chunks)))
    on.exit(parallel::stopCluster(cluster), add = TRUE)
  }
  path <- getNamespaceInfo("protdcal", "path")
  dev <- isNamespaceLoaded("pkgload") && pkgload::is_dev_package("protdcal")
  # Worker functions get the global environment: a closure over this frame
  # would send every protein with every task. Workers search the libraries of
  # this session first (a library added with .libPaths() is not inherited by
  # a new R process); paths that do not exist on a worker are dropped.
  setup <- function(path, dev, libraries) {
    .libPaths(unique(c(libraries, .libPaths())))
    if (dev) pkgload::load_all(path, quiet = TRUE, export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    else loadNamespace("protdcal")
    NULL
  }
  # A refusal on a worker is raised here with its classes and fields (a run
  # refused by the JAR wrapper keeps its files in `run`).
  task <- function(part, engine, job) {
    tryCatch(utils::getFromNamespace("pdc_plugin_run", "protdcal")(engine, job, part),
             protdcal_error = function(e) structure(list(condition = e), class = "pdc_worker_error"))
  }
  environment(setup) <- environment(task) <- globalenv()
  parallel::clusterCall(cluster, setup, path, dev, .libPaths())
  parts <- parallel::clusterApply(cluster, lapply(chunks, function(chunk) proteins[chunk]), task, engine = engine, job = job)
  for (part in parts) if (inherits(part, "pdc_worker_error")) stop(part$condition)
  parts
}

#' Calculate ProtDCal descriptors
#'
#' The help page is maintained by hand in man/pdc_calculate.Rd.
#' @export
pdc_calculate <- function(x, descriptors = NULL, project = NULL, engine = pdc_engine_r(),
                          properties = list(), groups = list(), settings = list(), workers = 1L, cluster = NULL,
                          drop_trivial = FALSE, residues = FALSE) {
  features <- if (inherits(descriptors, "pdc_feature_set")) pdc_check_feature_set(descriptors)
  engine <- if (is.null(features)) pdc_as_engine(engine) else pdc_feature_set_engine(features, if (!missing(engine)) engine)
  workers <- pdc_check_workers(workers)
  for (flag in c("drop_trivial", "residues")) {
    value <- get(flag)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      pdc_abort(sprintf("`%s` must be TRUE or FALSE.", flag), class = "protdcal_invalid_argument", argument = flag)
    }
  }
  request <- if (is.null(features)) pdc_request(descriptors, project, properties, groups, settings)
             else pdc_feature_set_request(features, project, properties, groups, settings, drop_trivial)
  request$residues <- residues
  proteins <- pdc_as_proteins(x)
  job <- pdc_plugin_prepare(engine, request, proteins)
  identity <- pdc_plugin_identity(engine, job)
  if (!is.null(features)) pdc_check_replay(features, identity)
  count <- if (is.null(cluster)) workers else length(cluster)
  chunks <- pdc_chunks(proteins, if (count > 1L) pdc_plugin_chunks(engine, count, proteins) else 1L)
  if (is.null(cluster)) pdc_check_memory(engine, job, min(workers, length(chunks)))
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
  engine_info <- c(pdc_plugin_describe(engine, job, lapply(parts, attr, "provenance")), list(identity = identity))
  tokens <- pdc_token_table(engine, parts, chunks, names(proteins), columns)
  if (drop_trivial) {
    attr(result, "engine") <- engine_info
    trivial <- pdc_trivial_columns(result)
    result <- result[, setdiff(names(result), trivial), drop = FALSE]
    attr(result, "trivial") <- trivial
    if (!is.null(tokens)) tokens <- tokens[, names(result)[-1L], drop = FALSE]
  }
  attr(result, "engine") <- engine_info
  # What pdc_freeze() needs to replay the columns.
  attr(result, "request") <- request[c("tags", "functions", "properties", "groups", "settings")]
  if (!is.null(tokens)) attr(result, "tokens") <- tokens
  if (residues) attr(result, "residues") <- pdc_residue_table(engine, proteins, chunks, parts)
  result
}

# The values as the engine printed them, when it gives them: a character
# matrix with the proteins as rows and the descriptors as columns.
pdc_token_table <- function(engine, parts, chunks, ids, columns) {
  tables <- lapply(parts, attr, "tokens")
  given <- !vapply(tables, is.null, logical(1))
  if (!any(given)) return(NULL)
  for (k in seq_along(parts)) {
    if (!given[[k]] || !is.character(tables[[k]]) || !identical(dim(tables[[k]]), dim(parts[[k]]))) {
      pdc_abort("The engine returned a token table of the wrong shape.", class = "protdcal_engine_error",
                engine = class(engine)[[1L]])
    }
  }
  tokens <- do.call(rbind, tables)[order(unlist(chunks)), , drop = FALSE]
  dimnames(tokens) <- list(ids, columns)
  tokens
}

# The residue table of a calculation: the residues of every protein, in input
# order, identified by protein, chain, position, PDB number and insertion code
# and residue type, followed by the engine's residue columns.
pdc_residue_table <- function(engine, proteins, chunks, parts) {
  wrong <- function() {
    pdc_abort("The engine returned a residue table of the wrong shape.", class = "protdcal_engine_error",
              engine = class(engine)[[1L]])
  }
  tables <- lapply(parts, attr, "residues")
  if (!all(vapply(tables, function(t) is.numeric(t) && is.matrix(t) && !is.null(colnames(t)), logical(1)))) wrong()
  columns <- colnames(tables[[1L]])
  for (k in seq_along(chunks)) {
    expected <- sum(vapply(proteins[chunks[[k]]], function(p) length(p$residues), numeric(1)))
    if (nrow(tables[[k]]) != expected || !identical(colnames(tables[[k]]), columns)) wrong()
  }
  values <- do.call(rbind, tables[order(vapply(chunks, `[[`, integer(1), 1L))])
  values[!is.finite(values)] <- NA_real_
  ids <- lapply(proteins, function(p) {
    n <- length(p$residues)
    s <- p$structure
    data.frame(id = rep(p$id, n), chain = p$chain[seq_len(n)], position = seq_len(n),
               number = if (is.null(s)) rep(NA_integer_, n) else s$residue_number[seq_len(n)],
               icode = if (is.null(s)) rep("", n) else trimws(s$icode[seq_len(n)]),
               residue = p$residues, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, unname(ids))
  out <- cbind(out, as.data.frame(unname(values), stringsAsFactors = FALSE))
  names(out) <- c("id", "chain", "position", "number", "icode", "residue", columns)
  rownames(out) <- NULL
  out
}

#' Residue values of a calculation
#'
#' The help page is maintained by hand in man/pdc_calculate.Rd.
#' @export
pdc_residues <- function(x) {
  table <- attr(x, "residues")
  if (is.null(table)) {
    pdc_abort("`x` has no residue values: calculate with pdc_calculate(..., residues = TRUE).",
              class = "protdcal_invalid_argument", argument = "x")
  }
  table
}

#' Trivial descriptor columns
#'
#' The help page is maintained by hand in man/pdc_trivial_columns.Rd.
#' @export
pdc_trivial_columns <- function(x, tolerance = 1e-10) {
  if (!is.numeric(tolerance) || length(tolerance) != 1L || is.na(tolerance) || tolerance < 0) {
    pdc_abort("`tolerance` must be a non-negative number.", class = "protdcal_invalid_argument", argument = "tolerance")
  }
  if (!is.data.frame(x) || !identical(names(x)[1L], "id")) {
    pdc_abort("`x` must be a result of pdc_calculate() (columns id, descriptors).",
              class = "protdcal_invalid_argument", argument = "x")
  }
  data <- x[, -1L, drop = FALSE]
  undefined <- is.na(as.matrix(data))
  if (!all(vapply(data, is.numeric, logical(1)))) {
    pdc_abort("Every column of `x` but the first must be numeric.", class = "protdcal_invalid_argument", argument = "x")
  }
  several <- nrow(data) >= 2L
  if (!several && nrow(data) > 0L) {
    pdc_warn("Fewer than two proteins: only columns without any defined value are trivial.",
             class = "protdcal_trivial_warning")
  }
  trivial <- vapply(seq_along(data), function(j) {
    v <- data[[j]][!undefined[, j]]
    if (!length(v)) return(TRUE)
    if (!several) return(FALSE)
    r <- range(v)
    r[2L] - r[1L] <= tolerance * max(abs(r))
  }, logical(1))
  names(data)[trivial]
}
