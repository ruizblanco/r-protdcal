# r-protdcal

Experimental R interface to ProtDCal. Development is in progress; descriptor
execution, a complete capability catalog, and inference-ready replay are not
yet implemented.

The current catalog and native configuration readers cover a limited set of
documented identifiers. They retain unverified status and reject unknown or
ambiguous inputs. Residue-property weighting of 3D topographic indices is
forbidden; 3D topographic tags are not yet accepted because the engine's unit
weight syntax has not been verified. This is a temporary validation limitation,
not an intended exclusion of unweighted 3D indices.

The isolated development dependencies are listed in `environment.yml`.
ProtDCal and the reference articles are not bundled in the R package. See
`R_PACKAGE_IMPLEMENTATION_PLAN.md` for the staged implementation plan and
the required scientific and engine verification work.

`pdc_engine()` records an external JAR location; `pdc_doctor()` checks the
JAR manifest, its declared class-path files, configuration resources, SHA-256
fingerprints, and the Java version. It does not execute the JAR. A successful
diagnostic does not establish engine compatibility or numerical correctness;
execution remains unverified.

## Native integration tests

The test suite includes small, synthetic FASTA calculations using both native
project and IDL modes. Each test copies the external engine and its declared
dependencies into a disposable workspace; the original installation is not
used as a working directory. Expected values include hand-calculated sequence
properties, and the same descriptor is compared between the two native modes.

Set `PROTDCAL_TEST_JAR` to an external installation's JAR and
`PROTDCAL_TEST_JAVA` to a Java executable to enable these tests. Set
`PROTDCAL_TEST_REQUIRED=true` in engine-enabled CI to fail instead of skipping
when either variable is missing. This validates only the exercised build and
fixtures, not every descriptor or platform. The native output observed for a
large value contains a thousands separator (for example `2,375.000`); a future
reader must explicitly handle locale and ambiguity. `read_pdc_protein_output()`
now supports explicit `us` and `plain` numeric styles, exact ordered schema
checks, and raw-token preservation. It preserves `-9999` by default; optional
conversion to `NA` also retains a sentinel mask. Parsing an output file is not
approval to execute its descriptors.