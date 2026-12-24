\name{protdcal-api}
\alias{pdc_catalog}
\alias{pdc_doctor}
\alias{pdc_engine}
\alias{pdc_parameters}
\alias{pdc_spec}
\alias{validate_pdc_spec}
\alias{pdc_parse_tag}
\alias{read_pdc_idl}
\alias{write_pdc_idl}
\alias{read_pdc_project}
\alias{read_pdc_protein_output}
\title{ProtDCal specification and configuration interfaces}
\description{
Experimental helpers for inspecting a preliminary ProtDCal catalog, describing
configurations, and parsing a limited subset of native project and IDL files.
}
\details{
The catalog records identifiers found in v4 documentation and examples; it is
not an exhaustive, runtime-verified capability registry. Parsed IDL and project
objects are marked as not verified for execution. An IDL file does not record
all parameters or resources needed for inference. Sequence descriptors are
calculated with \code{\link{pdc_run}}.

\code{pdc_engine(jar = NULL)} describes a ProtDCal installation; by default
the one of the companion package \pkg{protdcaljar}, which distributes the
JAR, the two libraries that command-line runs load (CDK and JAMA) and the
resource files. \code{pdc_doctor()} reads and fingerprints the JAR, manifest
class-path files and expected resources, and probes the Java version. The
eight libraries of the manifest that serve only the graphical interface may
be absent. Passing those diagnostics
does not validate the engine or its numerical results. The JAR is never run by
the diagnostic.

Residue-property contact weighting of 3D topographic indices is forbidden.
Until the engine's unit-contact syntax has been verified, topographic contact
indices and 3D IDL tags are rejected rather than inferred from their names.
Unknown identifiers, unsupported project sections and ambiguous tags fail
closed. Sequence modification operators and contact weights are distinct.

\code{read_pdc_protein_output()} reads tab-separated protein-level outputs
using an explicitly selected numeric style and optional exact schema checks.
It preserves original numerical tokens and a sentinel mask; conversion of
-9999 to NA is opt-in. Parsing does not establish descriptor safety.
}
\value{
Catalog and tag helpers return data frames. Constructors and readers return
classed lists; the writer returns the destination path invisibly.
}
\seealso{\code{testthat::test_dir}}
