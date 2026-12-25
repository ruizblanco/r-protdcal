# ProtDCal installation and output helpers

Helpers of the JAR engine: describing a ProtDCal installation and
reading its output tables.

## Details

The identifiers, and what each engine does with them, are listed by
[`pdc_catalog`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
Projects and IDL files are read and written for both engines by
[`pdc_project_read`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md),
[`pdc_idl_read`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
and their writers. An IDL file does not record all parameters or
resources needed for inference. Descriptors are calculated with
[`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md),
with the JAR as
`engine = `[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md).

`pdc_engine(jar = NULL)` describes a ProtDCal installation; by default
the one of the companion package protdcaljar, which distributes the JAR,
the two libraries that command-line runs load (CDK and JAMA) and the
resource files. `pdc_doctor()` reads and fingerprints the JAR, manifest
class-path files and expected resources, and probes the Java version.
The eight libraries of the manifest that serve only the graphical
interface may be absent. Passing those diagnostics does not validate the
engine or its numerical results. The JAR is never run by the diagnostic.

The JAR engine refuses, before Java starts, every descriptor whose
output has not been characterized: structure indices and groups,
weighted and unweighted contact indices, modifiers other than `NO` and
`ES`, and the combinations ProtDCal 4 leaves out of its output. Unknown
identifiers and ambiguous tags fail closed.

`read_pdc_protein_output()` reads tab-separated protein-level outputs
using an explicitly selected numeric style and optional exact schema
checks. It preserves original numerical tokens and a sentinel mask;
conversion of -9999 to NA is opt-in. Parsing does not establish
descriptor safety.

## Value

Classed lists: `pdc_engine()` the installation, `pdc_doctor()` its
checks and file fingerprints, `read_pdc_protein_output()` the table with
its tokens and sentinel mask.

## See also

[`testthat::test_dir`](https://testthat.r-lib.org/reference/test_dir.html)
