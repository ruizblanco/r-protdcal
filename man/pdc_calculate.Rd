\name{pdc_calculate}
\alias{pdc_calculate}
\alias{pdc_corrections}
\alias{pdc_catalog_r}
\alias{pdc_parse_descriptors}
\alias{pdc_read_fasta}
\alias{pdc_read_pdb}
\title{Calculate ProtDCal descriptors in R, without Java}
\description{
\code{pdc_calculate()} calculates ProtDCal descriptors with the package's own
engine, in a corrected mode (default) or in a legacy mode that reproduces
ProtDCal 4.0, errors included. Proteins can be calculated in parallel; each
worker calculates all descriptors of its share of the proteins.
}
\usage{
pdc_calculate(x, descriptors = NULL, project = NULL, mode = "corrected",
              corrections = NULL, properties = list(), groups = list(),
              settings = list(), workers = 1L, cluster = NULL)

pdc_corrections(mode = "corrected", corrections = NULL)

pdc_catalog_r(type = c("index", "modifier", "group", "invariant", "weight"))

pdc_parse_descriptors(tags, properties = character(), groups = character())

pdc_read_fasta(paths)

pdc_read_pdb(paths)
}
\arguments{
\item{x}{Proteins: a named character vector of sequences (the 20 standard
  uppercase residue letters), paths of FASTA or PDB files, or directories
  containing them.}
\item{descriptors}{Character vector of descriptor tags
  \code{INDEX_MODIFIER_GROUP_INVARIANT}, for example
  \code{"Mw_AC2_NPR_MI50"} or \code{"wNc(HP)_NO_PRT_Ar"}. Supply either
  \code{descriptors} or \code{project}.}
\item{project}{A project (see \code{\link{pdc_project}}) or the path of a
  \code{.proj} file. Its descriptors, custom properties, groups and settings
  are used; explicit arguments take precedence. Its functions (\code{DGfold},
  \code{DGwat}, \code{DGconf}, \code{DGpack}, \code{ln(kf)}, \code{DGscr},
  \code{DGHBd}) are calculated for structures and appended as columns after
  the descriptors; they are undefined for sequences. ProtDCal 4.0 values of
  \code{DGpack}, \code{ln(kf)}, \code{DGscr} and \code{DGfold} cannot be
  reproduced: legacy mode gives -9999 for them, with a warning of class
  \code{protdcal_function_unavailable}, and corrected mode the formulas of
  the help pages (D049 in \file{ENGINE_DISCREPANCIES.md}).}
\item{mode}{\code{"corrected"} or \code{"legacy"}.}
\item{corrections}{Named logical vector switching single corrections on or
  off, named by the identifiers of \code{pdc_corrections()}, for example
  \code{c(D005 = TRUE)}.}
\item{properties}{Named list of custom residue properties: 20 finite values
  each, named by one- or three-letter residue codes. Names start with a letter
  and contain only letters and digits.}
\item{groups}{Named list of custom groups: two-column matrices (or vectors
  \code{c(from, to)}) of sequence positions.}
\item{settings}{Named list of settings: \code{geometric_zero} and
  \code{harmonic_zero} (0, 1 or 2: treatment of zeros in \code{G} and
  \code{M}), and for structures \code{t_cont}, \code{s_cont},
  \code{percent_area}, \code{dHSG} and \code{n}.}
\item{workers}{Number of parallel worker processes.}
\item{cluster}{Optional cluster from \code{parallel::makeCluster()}, used
  instead of \code{workers}.}
\item{type}{Catalog part to list.}
\item{tags}{Descriptor tags to parse.}
\item{paths}{File or directory paths.}
}
\details{
\strong{Modes.} \code{mode = "corrected"} applies the confirmed corrections
listed by \code{pdc_corrections()}: the exchanged GLN/GLU values of
\code{IP}, \code{Pa}, \code{Pb} and \code{Z1}-\code{Z3}, the skewness
\code{S} and kurtosis \code{K} (the standard sample statistics G1 and G2),
32-bit overflow, and the use of -9999 for undefined results (\code{NA}
instead). \code{mode = "legacy"} applies none of them and writes -9999 for
undefined results, as ProtDCal 4.0 does. Corrections still awaiting a
decision of the ProtDCal author keep the 4.0 behavior in both modes and can
be switched on one at a time. The identifiers refer to the discrepancy
register \code{ENGINE_DISCREPANCIES.md} of the package sources.

\strong{Agreement with ProtDCal 4.0.} For sequences, legacy values agree with
the 4.0 JAR to a relative difference of 1e-9 except in two documented cases:
the modifier \code{IB} next to zero index values, and information content
(\code{MI}, \code{SI}, \code{TI}) when a value lies exactly on a bin edge.
Where 4.0 fails (for example \code{IB} on proteins of two or three residues,
or \code{KH<m>} on proteins shorter than m) the R engine returns the values
its definition gives. Unlike 4.0, it calculates every combination of index,
group and invariant, including those 4.0 leaves out of its output.

\strong{Structures.} Indices that need a structure are part of the grammar
and the catalog, and weighted contact indices such as \code{wNc(HP)} are
allowed; their calculation is being implemented.
}
\value{
\code{pdc_calculate()}: a data frame with column \code{id} and one column per
descriptor in the requested order (then one per project function), with attributes \code{mode} and
\code{corrections}. \code{pdc_corrections()}: a data frame of corrections and
whether each is applied. \code{pdc_catalog_r()}: a data frame of
identifiers. \code{pdc_parse_descriptors()}: a data frame with one row per tag
and its parts. \code{pdc_read_fasta()}: a named character vector.
}
\examples{
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "GSHMLEDPV")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_AC2_NPR_Ar", "Z1_NO_PRT_K"))
pdc_calculate(seqs, "Z1_NO_PRT_K", mode = "legacy")
pdc_corrections("legacy")
}
