\name{pdc_engine_r}
\alias{pdc_engine_r}
\alias{pdc_engine_jar}
\alias{pdc_constants}
\title{Calculation engines}
\description{
\code{\link{pdc_calculate}} sends the same request to either of two
engines. \code{pdc_engine_r()}, the default, is the package's own engine,
written in R: it needs no Java, calculates sequences and structures (with
weighted contact indices and the project functions), runs proteins in
parallel, and gives reproducible values whose definitions are documented
formula by formula. \code{pdc_engine_jar()} runs the original ProtDCal 4.5
program (the JAR) through the package's JAR wrapper; it is kept as the
legacy engine, to reproduce feature sets computed with ProtDCal 4.
}
\usage{
pdc_engine_r()

pdc_engine_jar(jar = NULL, java = NULL, decimals = -1L, timeout = 600L,
               memory_mb = 1024L)

pdc_constants(section = NULL)
}
\arguments{
\item{jar}{Path of \file{ProtDCal.jar}, or an engine from
  \code{\link{pdc_engine}}. By default the JAR of the companion package
  \pkg{protdcaljar}, which distributes ProtDCal 4.5; install it with
  \code{remotes::install_github("ruizblanco/protdcaljar")} (or
  \code{pak::pak("ruizblanco/protdcaljar")}). \code{engine = "jar"} in
  \code{\link{pdc_calculate}} is the same as \code{pdc_engine_jar()}.}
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
\strong{The R engine.} Its definitions follow the published ProtDCal
descriptors. Where the original program computes something else than its
documentation, or something that is not physically meaningful (for example
a kurtosis that depends on the order of the residues, or accessible areas
that depend on where the structure lies in space), the R engine computes the
documented or physically consistent quantity. Values can therefore differ
from those of the legacy engine for some descriptors; the descriptor
reference of the package sources (\file{docs/tables}) explains each
definition and lists these differences. Undefined values are \code{NA}.

\strong{Constants.} Every fixed constant of the R engine (atomic radii,
hydrogen-bond geometry and energies, the unfolded areas of the residue
types, energy constants, the weights of the project functions, ...) is set
in one file of the package, \file{constants/r-engine.yml}
(\file{inst/constants/r-engine.yml} in the sources), with its unit and
source. \code{pdc_constants()} lists them, and every result records the
file's version and SHA-256 (\code{attr(result, "engine")$constants}), so a
feature set can always be traced to the constants it was computed with.
Constants that ProtDCal obtained by fitting to experimental data are marked
\code{fitted}; the R engine sets those that multiply a term to 1 and those
that are added to 0, because ProtDCal's fitted values belong to its own
versions of the terms. A refit only needs a new version of the file.
Composite descriptors (for example \code{DGw}, \code{DGs}, \code{DA},
\code{DGwat}, \code{DGpack}, \code{DGscr}, \code{DGfold}, \code{ln(kf)}) are
built from other descriptors: their values change when a constant of one of
their base descriptors changes, and their own fitted constants must then be
refitted as well (base constants first). The residue property scales (HP,
ECI, ...) are data, not constants, and are not in the file.

\strong{The JAR engine.} It reuses the JAR wrapper (\code{\link{pdc_run}})
unchanged: the JAR and Java are fingerprinted once before any work, every tag
must be on the wrapper's list of descriptors whose JAR output has been
characterized, custom resources are checked, and every output table is
verified before it is used. It calculates sequences only and refuses project
functions. The kurtosis warning of \code{\link{pdc_run}} is given once per
calculation.

Engines are plugins of \code{pdc_calculate()}: an engine is an object with
methods for four internal generics (prepare, run a chunk, number of chunks,
provenance), described in \file{R/core-engine.R} and
\file{docs/ARCHITECTURE.md} of the package sources.
}
\value{
\code{pdc_engine_r()} and \code{pdc_engine_jar()}: engine objects for the
\code{engine} argument of \code{pdc_calculate()}. \code{pdc_constants()}: a
data frame with one row per constant (\code{constant} as
\code{section/name}, \code{value} a list column, \code{unit}, \code{fitted}:
\code{"factor"} or \code{"intercept"} for fitted constants, empty otherwise,
\code{source}), with the file's path, version and SHA-256 as attributes
\code{file}, \code{version} and \code{sha256}.
}
\examples{
pdc_engine_r()
pdc_constants("functions")
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ")
\dontrun{
jar <- pdc_engine_jar()   # ProtDCal 4.5 from the package protdcaljar
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_NO_NPR_Ar"), engine = jar)
}
}
