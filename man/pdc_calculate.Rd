\name{pdc_calculate}
\alias{pdc_calculate}
\alias{pdc_catalog_r}
\alias{pdc_parse_descriptors}
\alias{pdc_read_fasta}
\alias{pdc_read_pdb}
\title{Calculate ProtDCal descriptors}
\description{
\code{pdc_calculate()} calculates ProtDCal descriptors with a calculation
engine (see \code{\link{pdc_engine_r}}): by default the package's own R
engine, which needs no Java and corrects the confirmed errors of ProtDCal 4.0
and 4.5; or the ProtDCal 4.5 JAR, which gives the values of ProtDCal 4.5 (the
same as 4.0), errors
included. Both engines take the same request and give the same kind of
result. Proteins can be calculated in parallel; each worker calculates all
descriptors of its share of the proteins.
}
\usage{
pdc_calculate(x, descriptors = NULL, project = NULL, engine = pdc_engine_r(),
              properties = list(), groups = list(), settings = list(),
              workers = 1L, cluster = NULL, drop_trivial = FALSE)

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
  the descriptors; they are undefined for sequences. \code{DGpack} is the
  full packing term of ProtDCal (\code{DGLJ}, \code{DGel}, \code{DGtor} and
  \code{DGHBd}), which \code{DGscr} and \code{DGfold} contain (D049);
  otherwise they follow the help pages, with the hydrogen-bond energies of
  ProtDCal in \code{DGHBd} (2.929 and 11.715 kJ/mol, D065). Constants that
  ProtDCal fitted to experimental data are 1 where they multiply a term and 0
  where they are added, until refitted (D067 in
  \file{ENGINE_DISCREPANCIES.md}): the fitted values belong to ProtDCal's
  terms, which the R engine computes differently. So \code{DGfold} =
  \code{DGpack} + \code{DGconf} + \code{DGwat}, and \code{DGLJ},
  \code{DGel}, \code{DGtor} and \code{DGw} carry no fitted factor. The
  constants are in the constants file (\code{\link{pdc_constants}}).}
\item{engine}{The calculation engine: \code{pdc_engine_r()} (the default,
  or \code{"r"}) or \code{pdc_engine_jar(jar)}; an engine description from
  \code{\link{pdc_engine}} is taken as the JAR engine. See
  \code{\link{pdc_engine_r}}.}
\item{properties}{Named list of custom residue properties: 20 finite values
  each, named by one- or three-letter residue codes. Names start with a letter
  and contain only letters and digits.}
\item{groups}{Named list of custom groups: two-column matrices (or vectors
  \code{c(from, to)}) of sequence positions.}
\item{settings}{Named list of settings: \code{geometric_zero} and
  \code{harmonic_zero} (0, 1 or 2: treatment of zeros in \code{G} and
  \code{M}; with the R engine zeros are skipped and, with 0 and 1, counted
  in the group size, with 2 not counted; 1 is an alias of 0 there), and for structures \code{t_cont}, \code{s_cont},
  \code{percent_area} (\code{wSp}; \code{INT} and \code{SUP} carry their own
  threshold in tags), \code{dHSG} (water indices; their surface rule is a fixed
  5\%) and \code{n}.}
\item{workers}{Number of parallel worker processes. The R engine splits the
  proteins into four chunks per worker; the JAR engine into one per worker,
  since each chunk starts Java.}
\item{cluster}{Optional cluster from \code{parallel::makeCluster()}, used
  instead of \code{workers}.}
\item{drop_trivial}{\code{TRUE} removes the columns that carry no
  information about these proteins: without any defined value, or with all
  defined values equal (see \code{\link{pdc_trivial_columns}}, which also
  explains why this depends on the proteins calculated together). Their
  names are kept in the attribute \code{trivial}.}
\item{type}{Catalog part to list.}
\item{tags}{Descriptor tags to parse.}
\item{paths}{File or directory paths.}
}
\details{
\strong{Corrections (R engine).} The confirmed errors listed by
\code{\link{pdc_corrections}()} are always corrected, among them the exchanged GLN/GLU values of \code{IP},
\code{Pa}, \code{Pb}, \code{Z1}-\code{Z3} and \code{ECI} (also used by
\code{DGel}) and the turn propensity \code{Pt} (Levitt's scale LEVM780103
in place of a column of unknown source), the skewness \code{S} and
kurtosis \code{K} (the standard sample statistics G1 and G2), 32-bit
overflow, the doubled residues of chains not named A, and the use of -9999
for undefined results (\code{NA} instead), information content with
exactly k bins (the maximum in the last), and \code{G} and \code{M}, which
are \code{NA} for empty and all-zero groups (\code{G} takes the sign of
the majority of the non-zero values), and custom ranges that end after the
last residue keep their residues up to the end. \code{INT<p>} and \code{SUP<p>}
hold the internal and superficial residues (area below, or at least, p\% of
the unfolded area), each tag with its own threshold, and the water indices
\code{W(F)}, \code{Gw(F)}, \code{DGw} use the distance \code{dHSG}.
\code{wCO} is calculated in projects too (\code{wCO(TopDist)} is the relative
contact order), and contacts between chains count, at the shorter
topological distance of the two chain orders.
Accessible areas use every neighbouring atom (D038). \code{DA} and
\code{DAnp} are the folded minus the unfolded area, never positive: the
unfolded areas are those of the residue between the two peptide units that
flank it in a chain, in its most exposed conformation, with separate values
at chain ends and gaps (D066), and the same areas define \code{INT}, \code{SUP},
\code{wSp}, the superficial residues of the water indices, \code{Gs(U)} and
\code{DGs}. Unpaired backbone hydrogen bonds (\code{wDHBd},
\code{DGHBd}) are found with a full bond search (D048).
Modifiers act on each chain of
a structure separately. A modifier that cannot be applied
to a residue (no neighbour at the distance, a chain shorter than the
operator, a zero denominator) returns the residue's unmodified value. No
correction awaits a decision of the ProtDCal author at present (status
\code{open}); such corrections would keep the 4.0 behavior unless switched
on with \code{pdc_engine_r(corrections = )}. The identifiers refer to the
discrepancy register \code{ENGINE_DISCREPANCIES.md} of the package sources.

\strong{Agreement of the engines.} Where no correction applies, values of the R engine
agree with the 4.0 JAR to a relative difference of 1e-9 for sequences, except
for the modifier \code{IB} next to zero index values;
surface areas of folded proteins differ (D038), and so do the indices built
on them. Where 4.0 fails (for example \code{IB} on proteins of two or three
residues, or \code{KH<m>} on proteins shorter than m) the R engine returns
the values its definition gives. It calculates every combination of index,
group and invariant, including those 4.0 leaves out of its output (D022);
\code{drop_trivial = TRUE} removes the columns that turn out constant or
empty for the proteins calculated.

\strong{Structures.} The R engine calculates every structure index and
group, and allows weighted contact indices such as \code{wNc(HP)}. The JAR
engine calculates sequences only, and only the descriptors of the JAR
wrapper's allowlist (\code{\link{pdc_run}}); it refuses anything else before
starting Java.
}
\value{
\code{pdc_calculate()}: a data frame with column \code{id} and one column per
descriptor in the requested order (then one per project function), and the
attribute \code{engine}: a list naming the engine (\code{"r"} or
\code{"jar"}) with its provenance, for the R engine its corrections, for the
JAR engine the fingerprints of the JAR and of Java and of each run's input
and output. Undefined values are \code{NA} with either engine. With
\code{drop_trivial = TRUE}, the attribute \code{trivial} names the columns
removed.
\code{pdc_catalog_r()}: a data frame of
identifiers. \code{pdc_parse_descriptors()}: a data frame with one row per tag
and its parts. \code{pdc_read_fasta()}: a named character vector.
}
\examples{
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "GSHMLEDPV")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_AC2_NPR_Ar", "Z1_NO_PRT_K"))
# A range past the last residue keeps the residues up to the end (D030).
pdc_calculate(seqs, "Mw_NO_tail_N1", groups = list(tail = c(18, 25)))
\dontrun{
pdc_calculate(seqs, "Mw_NO_PRT_N1", engine = pdc_engine_jar("ProtDCal.jar"),
              workers = 2)
}
}
