\name{pdc_engine_r}
\alias{pdc_engine_r}
\alias{pdc_engine_jar}
\alias{pdc_corrections}
\alias{pdc_constants}
\title{Calculation engines}
\description{
\code{\link{pdc_calculate}} sends the same request to either of two
engines. \code{pdc_engine_r()} is the package's own engine, written in R: it
needs no Java, corrects the confirmed errors of ProtDCal 4.0 and 4.5, calculates
structures and allows weighted contact indices. \code{pdc_engine_jar()} runs
the ProtDCal 4.5 JAR through the package's JAR wrapper and gives the values of
ProtDCal 4.5, errors included (bit-identical to 4.0); it is kept as the
reference engine.
}
\usage{
pdc_engine_r(corrections = NULL)

pdc_engine_jar(jar, java = NULL, decimals = -1L, timeout = 600L,
               memory_mb = 1024L)

pdc_corrections(corrections = NULL)

pdc_constants(section = NULL)
}
\arguments{
\item{corrections}{Named logical vector switching open corrections on,
  named by the identifiers of \code{pdc_corrections()}. No correction is
  open at present. Confirmed corrections are always applied and cannot be
  switched off: ProtDCal 4.5 values come from the JAR engine.}
\item{jar}{Path of \file{ProtDCal.jar}, or an engine from
  \code{\link{pdc_engine}}.}
\item{java}{Java executable; by default the one found by
  \code{\link{pdc_doctor}}.}
\item{decimals}{Decimals written by the JAR; -1 for unrounded values.}
\item{timeout}{Limit in seconds for each Java run.}
\item{memory_mb}{Java heap of each run, in megabytes. With parallel workers,
  each worker runs its own Java.}
\item{section}{Name of one section of the constants file (for example
  \code{"water"} or \code{"functions"}); \code{NULL} for all.}
}
\details{
The JAR engine reuses the JAR wrapper (\code{\link{pdc_run}}) unchanged: the
JAR and Java are fingerprinted once before any work, every tag must be on the
wrapper's allowlist of descriptors whose JAR output has been characterized,
custom resources are checked by the wrapper's rules, and every output table is
verified before it is used. It calculates sequences only and refuses project
functions. The kurtosis warning of \code{\link{pdc_run}} is given once per
calculation.

The fixed constants of the R engine's indices and functions (energy
constants, radii, hydrogen-bond geometry, the unfolded areas of the residue
types, the weights of the project functions, ...) are set in one file of the
package, \file{constants/r-engine.yml} (\file{inst/constants/r-engine.yml}
in the sources), read when the package is loaded. Each constant carries its
unit and source; the constants that ProtDCal fitted to experimental data
are marked \code{fitted} and set to 1 (factors) or 0 (intercepts) until
refitted (D067). Refitted constants are used by editing that file: the
package checks it when it loads. Composite descriptors (\code{DGw},
\code{DGs}, \code{DA}, \code{DAnp}, the surface groups, \code{DGwat},
\code{DGpack}, \code{DGscr}, \code{DGfold}, \code{ln(kf)}) are built from
other descriptors: their values change when a constant of a base descriptor
changes, and their own fitted constants must then be refitted (base
constants first). \code{pdc_constants()} lists the constants
in use, and every result of the R engine records the file's version and
SHA-256 (\code{attr(result, "engine")$constants}). The residue property
scales are data, not constants of the indices, and are not in the file.

Engines are plugins of \code{pdc_calculate()}: an engine is an object with
methods for four internal generics (prepare, run a chunk, number of chunks,
provenance), described in \file{R/core-engine.R} and
\file{docs/ARCHITECTURE.md} of the package sources.
}
\value{
\code{pdc_engine_r()} and \code{pdc_engine_jar()}: engine objects for the
\code{engine} argument of \code{pdc_calculate()}. \code{pdc_corrections()}: a
data frame of corrections (identifier, subject, status \code{applied} or
\code{open}) and whether each is applied. \code{pdc_constants()}: a data
frame with one row per constant (\code{constant} as \code{section/name},
\code{value} a list column, \code{unit}, \code{fitted}: \code{"factor"} or \code{"intercept"} for fitted constants, empty otherwise, \code{source}), with the file's path,
version and SHA-256 as attributes \code{file}, \code{version} and
\code{sha256}.
}
\examples{
pdc_corrections()
pdc_constants("functions")
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ")
pdc_engine_r()
\dontrun{
jar <- pdc_engine_jar("ProtDCal.jar")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_NO_NPR_Ar"), engine = jar)
}
}
