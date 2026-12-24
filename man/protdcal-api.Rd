\name{protdcal-api}
\alias{pdc_doctor}
\alias{pdc_engine}
\alias{pdc_parameters}
\alias{pdc_spec}
\alias{validate_pdc_spec}
\alias{read_pdc_protein_output}
\title{ProtDCal specification and configuration interfaces}
\description{
Helpers of the JAR engine: describing a ProtDCal installation and
configurations, and reading its output tables.
}
\details{
The identifiers, and what each engine does with them, are listed by
\code{\link{pdc_catalog}}. Projects and IDL files are read and written
for both engines by \code{\link{pdc_project_read}},
\code{\link{pdc_idl_read}} and their writers. An IDL file does not record
all parameters or resources needed for inference. Descriptors are
calculated with \code{\link{pdc_calculate}}, with the JAR as
\code{engine = \link{pdc_engine_jar}()}.

\code{pdc_engine(jar = NULL)} describes a ProtDCal installation; by default
the one of the companion package \pkg{protdcaljar}, which distributes the
JAR, the two libraries that command-line runs load (CDK and JAMA) and the
resource files. \code{pdc_doctor()} reads and fingerprints the JAR, manifest
class-path files and expected resources, and probes the Java version. The
eight libraries of the manifest that serve only the graphical interface may
be absent. Passing those diagnostics
does not validate the engine or its numerical results. The JAR is never run by
the diagnostic.

The JAR engine refuses, before Java starts, every descriptor whose output
has not been characterized: structure indices and groups, weighted and
unweighted contact indices, modifiers other than \code{NO} and \code{ES},
and the combinations ProtDCal 4 leaves out of its output. Unknown
identifiers and ambiguous tags fail closed.

\code{read_pdc_protein_output()} reads tab-separated protein-level outputs
using an explicitly selected numeric style and optional exact schema checks.
It preserves original numerical tokens and a sentinel mask; conversion of
-9999 to NA is opt-in. Parsing does not establish descriptor safety.
}
\value{
Tag helpers return data frames. Constructors and readers return
classed lists; the writer returns the destination path invisibly.
}
\seealso{\code{testthat::test_dir}}
