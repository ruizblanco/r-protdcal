# Frozen feature sets and the memory of parallel runs: both built once, in the
# shared layer, for every engine.
#
# A feature set records the columns of a result, the custom resources and
# settings they were calculated with, and the identity of the engine that
# calculated them (pdc_plugin_identity()). pdc_calculate(x, <feature set>)
# calculates exactly those columns for new proteins, and refuses an engine
# whose identity differs: the same tag can mean different values in the two
# engines (docs/ARCHITECTURE.md, risk 1), and for the R engine in two
# versions of its constants.

pdc_feature_set_schema <- 1L

# What makes two runs of an engine give the same values.
pdc_plugin_identity <- function(engine, job) UseMethod("pdc_plugin_identity")
pdc_plugin_identity.pdc_engine <- function(engine, job) list(engine = class(engine)[[1L]])

#' Freeze the descriptors of a result for exact replay
#'
#' The help page is maintained by hand in man/pdc_freeze.Rd.
#' @export
pdc_freeze <- function(x, columns = NULL) {
  request <- attr(x, "request")
  info <- attr(x, "engine")
  if (!is.data.frame(x) || !identical(names(x)[1L], "id") || is.null(request) || is.null(info$identity)) {
    pdc_abort("`x` must be a result of pdc_calculate().", class = "protdcal_invalid_argument", argument = "x")
  }
  available <- c(request$tags, request$functions)
  if (is.null(columns)) columns <- names(x)[-1L]
  if (!is.character(columns) || !length(columns) || anyNA(columns) || anyDuplicated(columns) ||
      length(setdiff(columns, available))) {
    pdc_abort("`columns` must name distinct descriptor columns of the calculation that gave `x`.",
              class = "protdcal_invalid_argument", argument = "columns", value = setdiff(columns, available))
  }
  columns <- available[available %in% columns]
  structure(list(schema = pdc_feature_set_schema, package_version = getNamespaceVersion("protdcal")[[1L]],
                 engine = info$identity, descriptors = intersect(request$tags, columns),
                 functions = intersect(request$functions, columns), properties = request$properties,
                 groups = request$groups, settings = request$settings),
            class = "pdc_feature_set")
}

#' @export
print.pdc_feature_set <- function(x, ...) {
  engine <- switch(x$engine$engine, r = "the R engine", jar = "the JAR engine (ProtDCal 4.5)", x$engine$engine)
  cat(sprintf("<ProtDCal feature set: %d columns, frozen with %s, protdcal %s>\n",
              length(x$descriptors) + length(x$functions), engine, x$package_version))
  if (!is.null(x$engine$constants)) {
    cat(sprintf("Constants: version %s, SHA-256 %s\n", x$engine$constants$version, x$engine$constants$sha256))
  }
  if (length(x$properties) || length(x$groups)) {
    cat(sprintf("Custom properties: %s; custom groups: %s\n", pdc_names_or_none(names(x$properties)),
                pdc_names_or_none(names(x$groups))))
  }
  invisible(x)
}

pdc_names_or_none <- function(x) if (length(x)) paste(x, collapse = ", ") else "none"

pdc_feature_set_error <- function(message, ...) {
  pdc_abort(message, class = c("protdcal_feature_set_error", "protdcal_invalid_argument"), ...)
}

# A feature set read back (saveRDS(), readRDS()) is checked before use.
pdc_check_feature_set <- function(features) {
  ok <- is.list(features) && identical(features$schema, pdc_feature_set_schema) &&
    is.list(features$engine) && is.character(features$engine$engine) && length(features$engine$engine) == 1L &&
    is.character(features$descriptors) && is.character(features$functions) &&
    length(features$descriptors) + length(features$functions) > 0L &&
    is.list(features$properties) && is.list(features$groups) && is.list(features$settings)
  if (!ok) pdc_feature_set_error("The feature set is damaged or from another version of the package.")
  invisible(features)
}

# The engine of a replay: the recorded one unless the call names one, which
# must be an engine of the same kind.
pdc_feature_set_engine <- function(features, engine) {
  kind <- features$engine$engine
  if (is.null(engine)) {
    engine <- switch(kind, r = pdc_engine_r(), jar = pdc_engine_jar(decimals = features$engine$decimals),
                     pdc_feature_set_error(sprintf("Give the engine `%s` the feature set was frozen with.", kind)))
  }
  engine <- pdc_as_engine(engine)
  given <- sub("^pdc_engine_", "", class(engine)[[1L]])
  if (!identical(given, sub("^pdc_engine_", "", kind))) {
    pdc_feature_set_error(sprintf("The feature set was frozen with the engine `%s`; it cannot be replayed with `%s`.",
                                  kind, given), engine = given)
  }
  engine
}

# The request of a replay: everything comes from the feature set.
pdc_feature_set_request <- function(features, project, properties, groups, settings, drop_trivial) {
  if (!is.null(project) || length(properties) || length(groups) || length(settings) || drop_trivial) {
    pdc_feature_set_error(paste("A feature set carries its own descriptors, custom resources and settings:",
                                "give none of `project`, `properties`, `groups`, `settings` or `drop_trivial`."))
  }
  request <- pdc_request(features$descriptors, properties = features$properties, groups = features$groups,
                         settings = features$settings)
  unknown <- setdiff(features$functions, pdc_project_functions)
  if (length(unknown)) pdc_feature_set_error("The feature set names unknown project functions.", value = unknown)
  request$functions <- features$functions
  request
}

# Refuse an engine whose identity differs from the recorded one, before any
# calculation. A different package version only warns: it changes values
# only where a definition changed.
pdc_check_replay <- function(features, identity) {
  recorded <- features$engine
  if (!identical(recorded, identity)) {
    differs <- names(recorded)[!vapply(names(recorded), function(n) identical(recorded[[n]], identity[[n]]), logical(1))]
    detail <- if ("constants" %in% differs) {
      sprintf("the constants file differs (frozen: version %s, SHA-256 %s; now: version %s, SHA-256 %s)",
              recorded$constants$version, recorded$constants$sha256, identity$constants$version, identity$constants$sha256)
    } else if ("files" %in% differs) {
      "the JAR or one of the libraries it loads differs"
    } else if ("decimals" %in% differs) {
      sprintf("the JAR prints %s decimals instead of %s", identity$decimals, recorded$decimals)
    } else {
      paste("the engine differs in", paste(differs, collapse = ", "))
    }
    pdc_feature_set_error(sprintf("The feature set cannot be replayed exactly: %s.", detail), differs = differs)
  }
  current <- getNamespaceVersion("protdcal")[[1L]]
  if (!identical(features$package_version, current)) {
    pdc_warn(sprintf(paste("The feature set was frozen with protdcal %s; this is protdcal %s. Values differ only",
                           "where a definition changed between the two versions."), features$package_version, current),
             class = "protdcal_feature_set_warning")
  }
  invisible(NULL)
}

# Memory of one run of the engine, in megabytes; 0 when the engine sets none.
pdc_plugin_memory <- function(engine, job) UseMethod("pdc_plugin_memory")
pdc_plugin_memory.pdc_engine <- function(engine, job) 0

pdc_system_memory <- function() {
  memory <- tryCatch(ps::ps_system_memory(), error = function(e) NULL)
  if (is.null(memory) || !is.numeric(memory$total) || !is.numeric(memory$avail)) return(NULL)
  c(total = memory$total, avail = memory$avail) / 2^20
}

# Runs at once times the memory of each, against the memory of this machine:
# refused above the total memory, a warning above the memory available now.
# Not checked on a cluster given by the caller, whose nodes may be other
# machines.
pdc_check_memory <- function(engine, job, runs, memory = pdc_system_memory()) {
  each <- pdc_plugin_memory(engine, job)
  if (is.null(memory) || !is.numeric(each) || length(each) != 1L || is.na(each) || each <= 0) return(invisible(NULL))
  need <- as.numeric(runs) * each
  advice <- "Use fewer workers or a smaller `memory_mb`."
  if (need > memory[["total"]]) {
    pdc_abort(sprintf("%d runs at once with %d MB each need %s MB, more than the %s MB of this machine. %s",
                      runs, as.integer(each), format(need, big.mark = ","), format(round(memory[["total"]]), big.mark = ","),
                      advice), class = "protdcal_insufficient_memory", needed_mb = need, total_mb = memory[["total"]])
  }
  if (need > memory[["avail"]]) {
    pdc_warn(sprintf("%d runs at once with %d MB each may use %s MB; %s MB are available now. %s", runs, as.integer(each),
                     format(need, big.mark = ","), format(round(memory[["avail"]]), big.mark = ","), advice),
             class = "protdcal_memory_warning")
  }
  invisible(NULL)
}
