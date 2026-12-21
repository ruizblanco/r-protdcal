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
annotated dialect that keeps comments, the calculation mode and the values of
custom properties and groups.
}
\usage{
pdc_project(indices, groups = "PRT", invariants = "N1", modifier = "NO",
            weights = list(), functions = character(), properties = list(),
            custom_groups = list(), settings = list(),
            input = c("fasta", "pdb"), directory = "input", mode = NULL)

pdc_project_template(path = NULL, input = c("fasta", "pdb"), tae = TRUE)

pdc_project_read(path, properties = list(), custom_groups = list())

pdc_project_write(project, path, dialect = c("protdcal4", "annotated"))

pdc_project_descriptors(project, mode = NULL)

pdc_project_summary(project, mode = NULL)

pdc_project_to_idl(project, path, mode = NULL)

pdc_idl_read(path, properties = character(), groups = character())

pdc_idl_write(tags, path)
}
\arguments{
\item{indices}{Index identifiers (see \code{pdc_catalog_r("index")}), TAE
  properties and names of custom properties. Contact indices (names starting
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
  property, a TAE property or a custom property).}
\item{functions}{ProtDCal functions for structures (\code{DGfold},
  \code{DGwat}, \code{DGconf}, \code{DGpack}, \code{ln(kf)}, \code{DGscr},
  \code{DGHBd}); one value per protein.}
\item{properties, custom_groups}{Custom properties (20 values named by
  residue) and groups (ranges of positions), as in
  \code{\link{pdc_calculate}}. A 4.0 file lists only their names; give the
  values to \code{pdc_project_read()}.}
\item{settings}{Named list: \code{t_cont}, \code{s_cont}, \code{percent_area}
  (surface percentage of \code{INT}/\code{SUP}), \code{dHSG}, \code{n},
  \code{bins}, \code{decimals} (-1 for all digits), \code{geometric_zero},
  \code{harmonic_zero} and \code{output_order} (\code{TRUE}: index-major
  columns; \code{FALSE}: group-major).}
\item{input}{Input type recorded in the project (\code{datasetType}).}
\item{directory}{Input directory written to the strict file.}
\item{mode}{\code{"corrected"}, \code{"legacy"} or \code{NULL}; the mode used
  when the project is calculated.}
\item{path}{File path. For \code{pdc_project_template()}, \code{NULL} returns
  the lines.}
\item{tae}{Include the 146 TAE properties in the template.}
\item{project}{A \code{pdc_project}.}
\item{dialect}{\code{"protdcal4"} (strict) or \code{"annotated"}.}
\item{tags}{Descriptor tags.}
}
\details{
\strong{Recommended workflow.} Write the template with
\code{pdc_project_template("my.proj")} (or \code{input = "pdb"} for
structures), delete or comment out (\code{#}) the lines not wanted, check the
number of descriptors with \code{pdc_project_summary(pdc_project_read("my.proj"))}
and calculate with \code{pdc_calculate(x, project = "my.proj")}. In code,
\code{pdc_project()} builds the same object directly. To run the selection
with ProtDCal 4.0, write it with \code{pdc_project_write(dialect = "protdcal4")};
to freeze an exact list of descriptors, use \code{pdc_project_to_idl()}.

\strong{Annotated dialect.} Sections are headers ending in a colon. Items
may be one per line or comma-separated; \code{#} starts a comment; blank lines
are ignored. \code{parameters:} and \code{options:} take \code{name = value}
lines, \code{modifier:} one modifier, \code{engine:} the line
\code{mode = corrected} or \code{legacy}, \code{property NAME:} the values
\code{A = 1.0}, ... and \code{group NAME:} ranges such as \code{3-10}.

\strong{ProtDCal 4.0 format.} Header and value lines alternate. The
reader follows the JAR where its help differs: options field 2 is the
geometric and field 3 the harmonic mean option (D002), only \code{pdb}
selects structures (D014), and TAE properties are read from \code{cdk:}
(D031; \code{cdk indices:} is also accepted).

\strong{Order of descriptors.} As in the 4.0 output: indices in the given
order with the weights of a contact index in place, then TAE, then custom
properties; for each index the groups, for each group the invariants.
\code{INT} and \code{SUP} labels carry the surface percentage
(\code{INT5.0}). In legacy mode the combinations that ProtDCal 4.0 leaves out
of its output are left out too (D022); functions come last.
}
\value{
\code{pdc_project()} and \code{pdc_project_read()}: a \code{pdc_project}.
\code{pdc_project_descriptors()}: the ordered descriptor tags.
\code{pdc_project_summary()}: counts, printed in one paragraph.
\code{pdc_idl_read()}: the tags of an IDL file. Writers return the path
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
