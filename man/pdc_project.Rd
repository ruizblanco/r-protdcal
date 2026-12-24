\name{pdc_project}
\alias{pdc_project}
\alias{pdc_project_read}
\alias{pdc_project_write}
\alias{pdc_project_template}
\alias{pdc_project_descriptors}
\alias{pdc_project_summary}
\alias{pdc_project_to_idl}
\alias{pdc_idl_read}
\alias{pdc_idl_write}
\alias{print.pdc_project}
\alias{print.pdc_project_summary}
\title{ProtDCal projects and descriptor lists for the R engine}
\description{
A project selects indices, groups and invariants; its descriptors are all
their combinations with one modifier. Projects can be built in code, from a
comprehensive annotated template that is trimmed by deleting lines, or read
from ProtDCal 4.0 \code{.proj} files. They are written back either in the
strict 4.0 format, which the ProtDCal 4.0 JAR runs unchanged, or in an
annotated dialect that keeps comments and the values of custom properties
and groups.
}
\usage{
pdc_project(indices, groups = "PRT", invariants = "N1", modifier = "NO",
            weights = list(), functions = character(), properties = list(),
            custom_groups = list(), settings = list(),
            input = c("fasta", "pdb"), directory = "input")

pdc_project_template(path = NULL, input = c("fasta", "pdb"))

pdc_project_read(path, properties = list(), custom_groups = list())

pdc_project_write(project, path, dialect = c("protdcal4", "annotated"))

pdc_project_descriptors(project)

pdc_project_summary(project)

pdc_project_to_idl(project, path)

pdc_idl_read(path, properties = character(), groups = character())

pdc_idl_write(tags, path, properties = character(), groups = character())
}
\arguments{
\item{indices}{Index identifiers (see \code{pdc_catalog("index")}) and
  names of custom properties. Contact indices (names starting
  with \code{w}) take weights, either as \code{"wNc(HP)"} or through
  \code{weights}; without a weight they are unweighted (\code{None}).}
\item{groups}{Group identifiers: residue types (\code{ALA}, ...), property
  groups (\code{NPR}, ...), \code{PRT}, the structure groups \code{HEX},
  \code{SHT}, \code{TRN}, \code{RCL}, \code{INT}, \code{SUP}, and names of
  custom groups.}
\item{invariants}{Invariant identifiers. \code{MI}, \code{SI} and \code{TI}
  use \code{settings$bins} bins.}
\item{modifier}{One of \code{NO}, \code{IB}, \code{ES}, \code{AC<k>},
  \code{GR<k>}, \code{KH<m>}; a project has one modifier, as in ProtDCal 4.0.}
\item{weights}{Named list: contact index = weights (\code{"None"}, a residue
  property or a custom property).}
\item{functions}{ProtDCal functions for structures (\code{DGfold},
  \code{DGwat}, \code{DGconf}, \code{DGpack}, \code{ln(kf)}, \code{DGscr},
  \code{DGHBd}); one value per protein.}
\item{properties, custom_groups}{Custom properties (20 values named by
  residue, or the paths of property files read by
  \code{\link{pdc_read_properties}}) and groups (ranges of positions), as in
  \code{\link{pdc_calculate}}. A 4.0 file lists only their names; give the
  values to \code{pdc_project_read()}.}
\item{settings}{Named list: \code{t_cont}, \code{s_cont}, \code{percent_area}
  (surface percentage of \code{INT}/\code{SUP} and \code{wSp}), \code{dHSG}
  (distance of the water indices), \code{n} (no descriptor uses it),
  \code{bins}, \code{decimals} (-1 for all digits), \code{geometric_zero},
  \code{harmonic_zero} and \code{output_order} (\code{TRUE}: index-major
  columns; \code{FALSE}: group-major). \code{t_cont}, \code{s_cont},
  \code{dHSG} and \code{n} are at least 0, \code{percent_area} 0 to 100,
  \code{bins} 1 to 10000, \code{decimals} -1 to 15, and the two mean
  options 0, 1 or 2.}
\item{input}{Input type recorded in the project (\code{datasetType}).}
\item{directory}{Input directory written to the strict file.}
\item{path}{File path. For \code{pdc_project_template()}, \code{NULL} returns
  the lines.}
\item{project}{A \code{pdc_project}.}
\item{dialect}{\code{"protdcal4"} (strict) or \code{"annotated"}.}
\item{tags}{Descriptor tags. \code{pdc_idl_write()} checks every tag before
  writing; give the names of custom properties and groups in
  \code{properties} and \code{groups}, as for \code{pdc_idl_read()}.}
}
\details{
\strong{Recommended workflow.} Write the template with
\code{pdc_project_template("my.proj")} (or \code{input = "pdb"} for
structures), delete or comment out (\code{#}) the lines not wanted, check the
number of descriptors with \code{pdc_project_summary(pdc_project_read("my.proj"))}
and calculate with \code{pdc_calculate(x, project = "my.proj")}. In code,
\code{pdc_project()} builds the same object directly. To run the selection
with ProtDCal 4.0, write it with \code{pdc_project_write(dialect = "protdcal4")};
to write an exact list of descriptors, use \code{pdc_project_to_idl()}; to
freeze the columns of a result with their resources and engine, use
\code{\link{pdc_freeze}}.

\strong{Annotated dialect.} Sections are headers ending in a colon. Items
may be one per line or comma-separated (a line may end with a comma; an
empty item elsewhere, as in \code{Mw,,HP}, is refused); \code{#} starts a
comment; blank lines are ignored. \code{parameters:} and \code{options:} take \code{name = value}
lines, \code{modifier:} one modifier, \code{property NAME:} the values
\code{A = 1.0}, ... and \code{group NAME:} ranges such as \code{3-10}.

\strong{ProtDCal 4 format.} Header and value lines alternate. The reader
follows what the ProtDCal program does where its help says otherwise:
options field 2 is the geometric and field 3 the harmonic mean option (files
written by the package name them in this order,
\code{geometricMeanType,harmonicMeanType}, and files with ProtDCal's
reversed header are read the same way), and only \code{pdb} selects
structures.

\strong{Order of descriptors.} As in the 4.0 output: indices in the given
order with the weights of a contact index in place, then custom properties; for each index the groups, for each group the invariants.
\code{INT} and \code{SUP} labels carry the surface percentage
(\code{INT5.0}); functions come last. ProtDCal 4 leaves some combinations
out of a project's output; the expansion here keeps every one.
}
\value{
\code{pdc_project()} and \code{pdc_project_read()}: a \code{pdc_project}.
\code{pdc_project_descriptors()}: the ordered descriptor tags.
\code{pdc_project_summary()}: counts, printed in one paragraph.
\code{pdc_idl_read()}: the tags of an IDL file (one per line; blank lines,
\code{#} comments, spaces around a tag and a leading byte order mark are
ignored). Writers return the path
invisibly; \code{pdc_project_template(NULL)} returns the lines.
}
\examples{
p <- pdc_project(c("Mw", "HP", "Gw(U)"), groups = c("PRT", "NPR"),
                 invariants = c("N1", "Ar", "MI"), modifier = "AC2")
pdc_project_descriptors(p)
path <- tempfile(fileext = ".proj")
pdc_project_template(path)
pdc_project_summary(pdc_project_read(path))
}
