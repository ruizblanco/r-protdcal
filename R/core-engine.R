# Calculation engines as plugins of the shared front end.
#
# The front end (pdc_calculate(), R/core-calculate.R) resolves the request
# (R/core-request.R), reads the proteins, splits them into chunks, runs the
# chunks serially or on parallel workers, and assembles the result. An engine
# is an object of class c("pdc_engine_<name>", ..., "pdc_engine") with four
# S3 methods, registered in NAMESPACE:
#
#   pdc_plugin_prepare(engine, request, proteins) -> job
#     Runs once, in the calling process, before any calculation. Refuses
#     what the engine cannot calculate (with an error that names the reason)
#     and returns everything the chunks need. The job is sent to the workers,
#     so it must serialize: no environments, connections or external
#     pointers.
#   pdc_plugin_run(engine, job, proteins) -> numeric matrix
#     One row per protein of the chunk, in order; one column per tag, then
#     one per project function. Undefined values are NA. May carry an
#     attribute "provenance". When request$residues is TRUE, it carries the
#     attribute "residues": a numeric matrix with one row per residue of the
#     chunk's proteins, in order, and named columns, the same in every chunk.
#     It may carry the attribute "tokens": a character matrix of the same
#     shape, the values as the engine printed them.
#   pdc_plugin_chunks(engine, workers, proteins) -> number of chunks
#     How finely to split the proteins (startup cost against balance).
#   pdc_plugin_describe(engine, job, runs) -> list
#     Provenance of the whole calculation; `runs` holds the "provenance"
#     attributes of the chunks.
#
# and two optional ones (R/core-features.R), with defaults:
#
#   pdc_plugin_identity(engine, job) -> list
#     What makes two runs give the same values; element `engine` names the
#     engine. A frozen feature set records it, and its replay is refused
#     when it differs. Default: the engine's class.
#   pdc_plugin_memory(engine, job) -> megabytes of one run
#     Checked, times the runs at once, against the memory of the machine.
#     Default: 0, not checked.
#
# Engines in this package: pdc_engine_r() (R/r-calculate.R) and
# pdc_engine_jar() (R/jar-backend.R). A new engine needs only its
# constructor and the four required methods.

pdc_plugin_prepare <- function(engine, request, proteins) UseMethod("pdc_plugin_prepare")
pdc_plugin_run <- function(engine, job, proteins) UseMethod("pdc_plugin_run")
pdc_plugin_chunks <- function(engine, workers, proteins) UseMethod("pdc_plugin_chunks")
pdc_plugin_describe <- function(engine, job, runs) UseMethod("pdc_plugin_describe")

pdc_plugin_chunks.pdc_engine <- function(engine, workers, proteins) workers
pdc_plugin_describe.pdc_engine <- function(engine, job, runs) list(engine = class(engine)[[1L]])

# An engine object from what the user gave: an engine, "r", "jar" (the JAR of
# the companion package protdcaljar), or the JAR description of pdc_engine().
pdc_as_engine <- function(engine) {
  if (inherits(engine, "pdc_engine")) return(engine)
  if (inherits(engine, "protdcal_engine")) return(pdc_engine_jar(engine$jar))
  if (is.character(engine) && length(engine) == 1L && tolower(engine) == "r") return(pdc_engine_r())
  if (is.character(engine) && length(engine) == 1L && tolower(engine) == "jar") return(pdc_engine_jar())
  pdc_abort("`engine` must be pdc_engine_r(), pdc_engine_jar(), \"r\" or \"jar\".", class = "protdcal_invalid_argument",
            argument = "engine")
}

pdc_engine_error <- function(engine, message, class = character(), ...) {
  pdc_abort(message, class = c(class, "protdcal_engine_unsupported"), engine = class(engine)[[1L]], ...)
}
