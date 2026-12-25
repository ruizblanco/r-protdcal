\name{pdc_calculate}
\alias{pdc_calculate}
\alias{pdc_residues}
\alias{pdc_catalog}
\alias{pdc_parse_descriptors}
\alias{pdc_read_fasta}
\alias{pdc_read_pdb}
\title{Calculate ProtDCal descriptors}
\description{
\code{pdc_calculate()} calculates ProtDCal descriptors of protein sequences
and structures, ready to use as a feature table: one row per protein, one
column per descriptor. By default it uses the package's own R engine (see
\code{\link{pdc_engine_r}}), which needs no Java; the original ProtDCal 4.5
program can be used instead to reproduce feature sets computed with it. Both
engines take the same request and give the same kind of result. Proteins can
be calculated in parallel; each worker calculates all descriptors of its
share of the proteins. On request, the residue values behind the
descriptors are returned as well.
}
\usage{
pdc_calculate(x, descriptors = NULL, project = NULL, engine = pdc_engine_r(),
              properties = list(), groups = list(), settings = list(),
              workers = 1L, cluster = NULL, drop_trivial = FALSE,
              residues = FALSE)

pdc_residues(x)

pdc_catalog(type = NULL)

pdc_parse_descriptors(tags, properties = character(), groups = character())

pdc_read_fasta(paths)

pdc_read_pdb(paths)
}
\arguments{
\item{x}{Proteins: a named character vector of sequences (the 20 standard
  uppercase residue letters), paths of FASTA or PDB files, or directories
  containing them. For \code{pdc_residues()}: a result of
  \code{pdc_calculate()} calculated with \code{residues = TRUE}.}
\item{descriptors}{Character vector of descriptor tags
  \code{INDEX_MODIFIER_GROUP_INVARIANT}, for example
  \code{"Mw_AC2_NPR_MI50"} or \code{"wNc(HP)_NO_PRT_Ar"}, or a feature set
  frozen with \code{\link{pdc_freeze}}, which brings its own custom
  resources, settings and engine. Supply either \code{descriptors} or
  \code{project}.}
\item{project}{A project (see \code{\link{pdc_project}}) or the path of a
  \code{.proj} file. Its descriptors, custom properties, groups and settings
  are used; explicit arguments take precedence. Its functions (\code{DGfold},
  \code{DGwat}, \code{DGconf}, \code{DGpack}, \code{ln(kf)}, \code{DGscr},
  \code{DGHBd}), free-energy and folding-rate models built from the energy
  indices, are calculated for structures and appended as columns after the
  descriptors; they are undefined for sequences. Their weights are fitted to
  the R engine's own terms (\code{\link{pdc_constants}}).}
\item{engine}{The calculation engine: \code{pdc_engine_r()} (the default,
  or \code{"r"}) or \code{pdc_engine_jar()} (or \code{"jar"}: ProtDCal 4.5
  from the companion package \pkg{protdcaljar}); an engine description from
  \code{\link{pdc_engine}} is taken as the JAR engine. See
  \code{\link{pdc_engine_r}}. With a feature set, the engine it was frozen
  with (the JAR of \pkg{protdcaljar}, or give \code{pdc_engine_jar()} with
  another path); an engine given here must be the same.}
\item{properties}{Custom residue properties: a named list of 20 finite
  values each, named by one- or three-letter residue codes, or the paths of
  property files (\code{\link{pdc_read_properties}}). Names start with a
  letter and contain only letters and digits.}
\item{groups}{Named list of custom groups: two-column matrices (or vectors
  \code{c(from, to)}) of sequence positions.}
\item{settings}{Named list of settings: \code{geometric_zero} and
  \code{harmonic_zero} (0, 1 or 2: treatment of zeros in \code{G} and
  \code{M}; with the R engine zeros are skipped and, with 0 and 1, counted
  in the group size, with 2 not counted; 1 is an alias of 0 there), and for structures \code{t_cont}, \code{s_cont},
  \code{percent_area} (\code{wSp}; \code{INT} and \code{SUP} carry their own
  threshold in tags), \code{dHSG} (water indices; their surface rule is a fixed
  5\%) and \code{n} (kept for ProtDCal projects; no descriptor uses it).
  Settings are checked before any calculation, with the same rules as those
  of \code{\link{pdc_project}}: \code{t_cont}, \code{s_cont}, \code{dHSG}
  and \code{n} are numbers of at least 0, \code{percent_area} a number from
  0 to 100.}
\item{workers}{Number of parallel worker processes, at most one per chunk.
  The R engine splits the proteins into four chunks per worker; the JAR
  engine into one per worker, since each chunk starts Java. The JAR's heap
  (\code{memory_mb}) times the runs at once is checked against the memory of
  the machine: refused (\code{protdcal_insufficient_memory}) above its
  total memory, with a warning (\code{protdcal_memory_warning}) above the
  memory available now.}
\item{cluster}{Optional cluster from \code{parallel::makeCluster()}, used
  instead of \code{workers}. Its memory is not checked.}
\item{drop_trivial}{\code{TRUE} removes the columns that carry no
  information about these proteins: without any defined value, or with all
  defined values equal (see \code{\link{pdc_trivial_columns}}, which also
  explains why this depends on the proteins calculated together). Their
  names are kept in the attribute \code{trivial}.}
\item{residues}{\code{TRUE} also returns the residue values, in the
  attribute \code{residues}; read them with \code{pdc_residues()}.}
\item{type}{Catalog part to list: \code{"index"}, \code{"modifier"},
  \code{"group"}, \code{"invariant"}, \code{"weight"} or
  \code{"compatibility"}; \code{NULL} (the default) lists all parts.}
\item{tags}{Descriptor tags to parse.}
\item{paths}{File or directory paths.}
}
\details{
\strong{Descriptors.} A tag \code{INDEX_MODIFIER_GROUP_INVARIANT} names a
residue-level index (a property such as \code{HP}, or a structural index such
as \code{wNc} or \code{DGel}), an optional modifier that mixes each residue's
value with those of its neighbours in the sequence (\code{AC}, \code{GR},
\code{KH}, \code{ES}, \code{IB}; \code{NO} for none), the group of residues
it is aggregated over (the whole protein \code{PRT}, a residue type, a
property class, a secondary-structure class, the surface or core
\code{SUP<p>}, \code{INT<p>}, or a custom group) and the invariant that
aggregates it (norms, means, statistics, information content).
\code{pdc_catalog()} lists every part. Every combination is calculated; a
column without information for the proteins at hand can be removed with
\code{drop_trivial = TRUE}.

\strong{Structures.} The R engine calculates every structure index and
group, and allows weighted contact indices such as \code{wNc(HP)}. From a
PDB file it reads the ATOM records of the first model (HETATM records, such
as waters, ligands and modified residues, are left out); where atoms have
alternate locations, each residue takes the first location listed in it,
so that all its atoms belong to one conformer. Accessible
areas are computed from the atoms of the file (hydrogens of the file left
out, one amide hydrogen per residue placed with ProtDCal's template). The unfolded state used by
\code{DA}, \code{DAnp}, the surface groups and the water indices is the
state of maximum exposure of each residue in an extended chain, so the
folded minus unfolded area is never positive. Modifiers act on each chain of
a structure separately. A modifier that cannot be applied to a residue (no
neighbour at the distance, a chain shorter than the operator, a zero
denominator) returns the residue's unmodified value.

\strong{Residue values.} Every descriptor aggregates residue values over a
group. With \code{residues = TRUE} the values themselves are returned, one
row per residue of every protein, in input order: the columns \code{id},
\code{chain}, \code{position} (1 to the number of residues of the
protein), \code{number} and \code{icode} (residue number and insertion code
of a PDB file; \code{NA} and empty for sequences) and \code{residue}
(one-letter code), then one column per index and modifier of the request,
named \code{INDEX_MODIFIER} as in the tags (for example \code{HP_AC2} or
\code{wNc(HP)_NO}). The R engine gives the values after the modifier, so
that the sum of \code{HP_AC2} over the residues of a protein is its
\code{HP_AC2_PRT_N1}. They serve to inspect a descriptor residue by
residue, to map it on a structure, or as features of residue-level models.
Project functions have no residue values. The JAR engine returns the residue
table of ProtDCal 4.5: unmodified values, one column \code{INDEX_NO} per
index.

\strong{Relation to ProtDCal 4.} The definitions are those documented in the
descriptor reference of the package website
(\url{https://ruizblanco.github.io/r-protdcal/articles/descriptors.html}), which also
lists where the original program computes something else: for example the
exchanged GLN/GLU values of several property scales, the skewness and
kurtosis, the doubled residues of chains not named A, and the accessible
areas. Most descriptors agree with the JAR engine to a relative
difference of 1e-9. The JAR engine calculates sequences only, and only the
descriptors of the JAR wrapper's allowlist (see \code{\link{pdc_engine_jar}}); it
refuses anything else before starting Java.
}
\value{
\code{pdc_calculate()}: a data frame with column \code{id} and one column per
descriptor in the requested order (then one per project function), and the
attribute \code{engine}: a list naming the engine (\code{"r"} or
\code{"jar"}) with its provenance: for the R engine the package version and
the version and SHA-256 of its constants file, for the JAR engine the fingerprints of the JAR and of Java, its settings,
custom resources and limits, and the SHA-256 of each run's input files,
protein table and residue table. Undefined values are \code{NA} with either
engine. With \code{pdc_engine_jar(tokens = TRUE)}, the attribute
\code{tokens} holds the numbers as the JAR printed them (a character matrix
with the protein identifiers as row names and the descriptors as column
names; undefined values are \code{"-9999"}). With
\code{drop_trivial = TRUE}, the attribute \code{trivial} names the columns
removed. With \code{residues = TRUE}, the attribute \code{residues} holds
the residue values (see Details), which \code{pdc_residues()} returns. The
attribute \code{request} (the tags, project functions, custom resources and
settings) and the element \code{identity} of \code{engine} (what makes two
runs of the engine give the same values) are what \code{\link{pdc_freeze}}
records.
\code{pdc_catalog()}: a data frame with one row per identifier: its
\code{type} (catalog part), \code{id}, \code{family}, whether it needs a
structure (\code{structure}), the letter of its parameter if it takes one
(\code{parameter}, as \code{k} in \code{AC<k>}) and a \code{description};
then what each engine does with it: \code{r} (the R engine calculates it)
and \code{jar} (the JAR engine accepts it; some combinations of accepted
identifiers are still refused, as \code{jar_limitations} explains), and the
evidence of the JAR wrapper: \code{jar_status}, \code{jar_source},
\code{jar_limitations} and \code{jar_evidence_sha256} (the ProtDCal JAR the
observation was made on). The part \code{"compatibility"} lists index and
group combinations that ProtDCal 4 leaves out of its output. A few
identifiers of the ProtDCal 4 help are calculated by neither engine
(\code{r} and \code{jar} both \code{FALSE}). The attribute \code{version}
is the version of the catalog. \code{pdc_parse_descriptors()}: a data frame with one row per tag
and its parts (index, weight, modifier and its parameter, group and its
parameter, invariant and its bins), the index family, whether the tag needs
a structure, and \code{jar}: whether the JAR engine calculates the tag (the
R engine calculates every tag the parser accepts). \code{pdc_read_fasta()}: a named character vector.
}
\examples{
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "GSHMLEDPV")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_AC2_NPR_Ar", "Z1_NO_PRT_K"))
# A range past the last residue keeps the residues up to the end.
pdc_calculate(seqs, "Mw_NO_tail_N1", groups = list(tail = c(18, 25)))
# The residue values behind the descriptors, after the modifier.
x <- pdc_calculate(seqs, c("HP_NO_PRT_N1", "HP_AC2_PRT_N1"), residues = TRUE)
head(pdc_residues(x))
\dontrun{
pdc_calculate(seqs, "Mw_NO_PRT_N1", engine = pdc_engine_jar(),
              workers = 2)
}
}
