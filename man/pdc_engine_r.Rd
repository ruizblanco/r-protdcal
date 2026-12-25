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
               memory_mb = 1024L, tokens = FALSE)

pdc_constants(section = NULL)
}
\arguments{
\item{jar}{Path of \file{ProtDCal.jar}, or an engine from
  \code{\link{pdc_engine}}. By default the JAR of the companion package
  \pkg{protdcaljar}, which distributes ProtDCal 4.5; install it with
  \code{install.packages("protdcaljar", repos = c("https://ruizblanco.r-universe.dev",
  "https://cloud.r-project.org"))} or
  \code{remotes::install_github("ruizblanco/protdcaljar")}. \code{engine = "jar"} in
  \code{\link{pdc_calculate}} is the same as \code{pdc_engine_jar()}.}
\item{java}{Java executable; by default the one found by
  \code{\link{pdc_doctor}}.}
\item{decimals}{Decimals written by the JAR; -1 for unrounded values.}
\item{timeout}{Limit in seconds for each Java run.}
\item{memory_mb}{Java heap of each run, in megabytes. With parallel workers,
  each worker runs its own Java.}
\item{tokens}{\code{TRUE} also returns the numbers as the JAR printed them,
  in the attribute \code{tokens} of the result.}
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
\code{fitted}; ProtDCal's fitted values belong to its own versions of the
terms, so the R engine fits them again to its own terms (the energy factors
to all-atom force-field energies, the weights of the functions to the data
of the original models; the fits are in \file{data-raw/fitting} of the
package sources). A refit only needs a new version of the file.
Composite descriptors (for example \code{DGw}, \code{DGs}, \code{DA},
\code{DGwat}, \code{DGpack}, \code{DGscr}, \code{DGfold}, \code{ln(kf)}) are
built from other descriptors: their values change when a constant of one of
their base descriptors changes, and their own fitted constants must then be
refitted as well (base constants first). The residue property scales (HP,
ECI, ...) are data, not constants, and are not in the file.

\strong{The JAR engine.} It runs ProtDCal 4.5 through the package's JAR
wrapper, which returns the JAR's values unchanged and only after verifying
them. The JAR and Java are fingerprinted once before any work (other JAR
files, 4.0 included, are refused). Every tag must be on the wrapper's list
of descriptors whose JAR output has been characterized: sequence indices,
the modifiers \code{NO} and \code{ES}, and the combinations ProtDCal 4
writes; anything else, including structures, project functions and weighted
contact indices, is refused before Java starts. Custom resources pass the
checks of both engines and those of the JAR: property values cannot be
-9999, property names cannot start with a lowercase w, group ranges cannot
overlap, and names must differ from every name the JAR knows, in any case.
Each chunk runs one Java process in its own temporary folder. Tested on
Windows with OpenJDK 8.

ProtDCal can report success after it dropped, renamed or truncated results.
A chunk's values are therefore used only if the JAR ended normally without
any message on its error stream or in its log (harmless Java warnings
included), wrote exactly the expected files (the protein table, the log and
the residue table, with one row per residue), and the table has exactly the
requested columns, proteins and order, with a valid number in every cell.

The values are the JAR's own: known defects are reproduced, not corrected.
The kurtosis \code{K} is not a kurtosis: it grows with about the square of
the group size, changes with the order of residue types, and is further
corrupted by integer overflow in groups of more than 1292 residues. The
skewness \code{S} is (n - 1)/n times the standard sample skewness. Glutamine
and glutamate values are exchanged in seven properties (\code{IP},
\code{Pa}, \code{Pb}, \code{Z1}, \code{Z2}, \code{Z3}, \code{ECI};
\code{DGel} uses \code{ECI}), and \code{Pt} matches none of the turn scales
of its cited source; corrected values can be supplied as custom
\code{properties}. The JAR prints a calculated result of exactly -9999 in
the same way as an undefined value; both become \code{NA}. The page
\file{docs/tables/legacy.Rmd} of the source repository ("Moving from the
legacy engine") lists these and all other known differences.

Engines are plugins of \code{pdc_calculate()}: an engine is an object with
methods for four internal generics (prepare, run a chunk, number of chunks,
provenance), described in \file{R/core-engine.R} and
\file{docs/ARCHITECTURE.md} of the package sources.
}
\section{Warnings and errors of the JAR engine}{
A result with at least one \code{K} column comes with one warning of class
\code{protdcal_kurtosis_warning} (also \code{protdcal_warning}); its field
\code{descriptors} names the columns. The values are not changed. To silence
it, use \code{suppressWarnings(pdc_calculate(...), classes =
"protdcal_kurtosis_warning")}.

All errors inherit from \code{protdcal_error}, also when they arise on a
parallel worker. Requests the JAR cannot calculate are refused before Java
starts (\code{protdcal_engine_unsupported}, \code{protdcal_invalid_plan}
and more specific classes). Exceeding the time limit gives
\code{protdcal_timeout}. Every refusal of a finished run has the class
\code{protdcal_run_error} and the unverified files and messages in its field
\code{run}, together with one of:
\describe{
\item{\code{protdcal_engine_failure}}{the JAR failed or was stopped; also
  \code{protdcal_out_of_memory} if the memory limit was the cause}
\item{\code{protdcal_output_files}}{missing or additional output files}
\item{\code{protdcal_output_error}}{the table is not the requested one; also
  \code{protdcal_incomplete_output} if proteins, columns or cells are missing.
  The field \code{differences} names them.}
}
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

# The numbers as printed, with three decimals
x <- pdc_calculate(seqs, "Mw_NO_PRT_V",
                   engine = pdc_engine_jar(decimals = 3, tokens = TRUE))
attr(x, "tokens")

# Inspect a refused run
failure <- tryCatch(
  pdc_calculate(seqs, "Mw_NO_PRT_N1", engine = pdc_engine_jar(memory_mb = 64)),
  protdcal_run_error = identity)
}
}
