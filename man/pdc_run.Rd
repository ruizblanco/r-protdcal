\name{pdc_run}
\alias{pdc_run}
\alias{print.protdcal_result}
\title{Calculate sequence descriptors with an external ProtDCal engine}
\description{
Runs one isolated ProtDCal calculation on protein sequences and returns the
table only if it is complete and exactly the one requested.
}
\usage{
pdc_run(sequences, tags = NULL, project = NULL, engine = pdc_engine(), java = NULL,
        decimals = 3, geometric_zero = 0, harmonic_zero = 0,
        properties = list(), groups = list(), sentinel = "preserve",
        timeout = 600, memory_mb = 1024)
}
\arguments{
\item{sequences}{Named character vector. Names are the unique protein
  identifiers (printable ASCII); values contain only the 20 standard
  uppercase residue letters.}
\item{tags}{Exact descriptor tags such as \code{"Mw_NO_PRT_N1"}, in the wanted
  order. Supply either \code{tags} or \code{project}.}
\item{project}{A named list with \code{indices}, \code{groups} and
  \code{invariants}, whose combinations are calculated. Optional elements are
  \code{modifier} (\code{"NO"} or \code{"ES"}; default \code{"NO"}) and
  \code{bins}, the bin count of \code{MI}, \code{SI} and \code{TI} (default
  50). Custom properties are listed after built-in indices.}
\item{engine}{A \code{\link{pdc_engine}} object; by default ProtDCal 4.5 from
  the companion package \pkg{protdcaljar}.}
\item{java}{Optional Java executable; by default \code{java} on the
  \code{PATH}.}
\item{decimals}{Decimals of the output, 0 to 15, or -1 for unrounded values.}
\item{geometric_zero, harmonic_zero}{Treatment of zeros in the geometric
  (\code{G}) and harmonic (\code{M}) means: 0, 1 or 2, as in the engine. With
  0, zeros are skipped but counted; with 2, they are removed. With 1,
  \code{G} is 0 and \code{M} is as with 0.}
\item{properties}{Named list of custom residue properties, each 20 finite
  values named by three-letter residue code, or the paths of property files
  (\code{\link{pdc_read_properties}}). Names cannot start with a digit
  or a lowercase w, and values cannot be -9999.}
\item{groups}{Named list of custom groups, each a two-column matrix of
  sequence positions (from, to).}
\item{sentinel}{\code{"preserve"} keeps the engine's code -9999 for undefined
  values; \code{"na"} converts it to \code{NA}.}
\item{timeout}{Time limit in seconds.}
\item{memory_mb}{Java heap limit in megabytes.}
}
\details{
\strong{Scope.} This first runner is deliberately limited: protein sequences
only, one engine process, the characterized ProtDCal 4.5 JAR only (other files,
4.0 included, are refused by fingerprint), and the modifiers \code{NO} and \code{ES}. It was
tested on Windows with OpenJDK 8. Structures, 3D descriptors, other modifiers,
parallel execution and saved feature sets are not available. Weighting 3D
topographic indices with residue properties is forbidden and always refused.

\strong{Checks.} ProtDCal can report success after it dropped, renamed or
truncated results. A table is therefore returned only if the engine ended
normally without any message on its error stream or in its log, wrote exactly
the expected files (the protein table, the log and the residue table that
ProtDCal 4.5 always writes, which must hold one row per residue), and the
table has exactly the requested columns, proteins and order, with a valid
number in every cell. The residue table must also have exactly the columns
the request gives (see \code{residues} below). Harmless Java warnings also
cause a refusal.

\strong{Values are the engine's own.} Known defects are reproduced, not
corrected. The kurtosis \code{K} is not a kurtosis: it grows with about the
square of the group size, and is further corrupted by integer overflow in
groups of more than 1292 residues. The published \code{K} is the standard
sample excess kurtosis G2; the engine's value hardly reflects the shape of the
distribution and changes with the order of residue types. The skewness
\code{S} is (n - 1)/n times the published value, the standard sample skewness
G1; it is still a valid measure of asymmetry. In addition, glutamine and glutamate values are
exchanged in seven properties (\code{IP}, \code{Pa}, \code{Pb},
\code{Z1}, \code{Z2}, \code{Z3}, \code{ECI}; \code{DGel} uses \code{ECI}),
and \code{Pt} matches none of the turn scales of its cited source;
corrected values can be supplied as custom
\code{properties}. The
page \file{docs/tables/legacy.Rmd} of the source repository ("Moving from the
legacy engine") lists these and all other known differences from the
publication and from the R engine.

\strong{Undefined values.} The engine prints a calculated result of exactly
-9999 in the same way as an undefined value; the two cannot be distinguished.
}
\value{
An object of class \code{protdcal_result}, a list with
\item{data}{Data frame with the column \code{FASTA_NAME} and one numeric
  column per descriptor.}
\item{raw_tokens}{Character matrix with the numbers as printed by the engine.}
\item{sentinel_mask}{Logical matrix marking the cells with -9999.}
\item{sentinel}{The policy used.}
\item{residues}{Data frame of the residue values that ProtDCal 4.5 writes
  beside the protein table: columns \code{id}, \code{position} and
  \code{residue} (one-letter code), then one numeric column per index. With
  \code{tags} (an IDL run) the values are unmodified and the columns are
  named \code{<index>_NO}, whatever the modifier of the tags; with a
  \code{project} they carry the project's modifier and are named
  \code{<index>_<modifier>}. Each index appears once. -9999 follows
  \code{sentinel}.}
\item{provenance}{Package version, engine and Java fingerprints, request,
  settings, custom resources, limits, SHA-256 of every generated input file,
  of the output table and of the residue table, start time and duration. Sequences are not included,
  only the hash of their file.}
}
\section{Warnings}{
A result with at least one \code{K} column comes with one warning of class
\code{protdcal_kurtosis_warning} (also \code{protdcal_warning}); its field
\code{descriptors} names the columns. The values are not changed. To silence
it, use \code{suppressWarnings(pdc_run(...), classes =
"protdcal_kurtosis_warning")} (R 4.0 or later). A refused run gives the error
only.
}
\section{Errors}{
All errors inherit from \code{protdcal_error}. Invalid requests are refused
before Java starts (\code{protdcal_invalid_plan} and more specific classes).
Exceeding the time limit gives \code{protdcal_timeout}. Every refusal of a
finished run has the class \code{protdcal_run_error} and the unverified files
and messages in its field \code{run}, together with one of:
\describe{
\item{\code{protdcal_engine_failure}}{the engine failed or was stopped; also
  \code{protdcal_out_of_memory} if the memory limit was the cause}
\item{\code{protdcal_output_files}}{missing or additional output files}
\item{\code{protdcal_output_error}}{the table is not the requested one; also
  \code{protdcal_incomplete_output} if proteins, columns or cells are missing.
  The field \code{differences} names them.}
}
}
\seealso{\code{\link{pdc_engine}}, \code{\link{pdc_doctor}},
\code{\link{pdc_catalog}}}
\examples{
\dontrun{
engine <- pdc_engine()   # or pdc_engine("path/to/ProtDCal.jar")
sequences <- c(protein1 = "ACDEFGHIK", protein2 = "MKWVTF")

# Exact descriptors
result <- pdc_run(sequences, tags = c("Mw_NO_PRT_N1", "HP_ES_PRT_Ar"),
                  engine = engine)
result$data

# All combinations of indices, groups and invariants
result <- pdc_run(sequences, engine = engine, sentinel = "na",
                  project = list(indices = c("Mw", "HP"), groups = "PRT",
                                 invariants = c("Ar", "V", "MI"), bins = 10))

# Inspect a failed run
failure <- tryCatch(
  pdc_run(sequences, tags = "Mw_NO_PRT_N1", engine = engine, memory_mb = 64),
  protdcal_run_error = identity)
}
}
