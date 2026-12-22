# r-protdcal

Experimental R interface to ProtDCal. Development is in progress. A first,
deliberately limited runner calculates sequence descriptors; 3D descriptors, a
complete capability catalog, and inference-ready replay are not yet
implemented.

```r
engine <- pdc_engine("path/to/ProtDCal.jar")
result <- pdc_run(c(protein1 = "ACDEFGHIK"), tags = "Mw_NO_PRT_N1", engine = engine)
result$data
```

`pdc_run()` accepts exact tags or a combination of indices, groups and
invariants. It works with the characterized ProtDCal 4.0 JAR only, was tested
on Windows only, and returns a table only if it is complete and exactly the one
requested. See `?pdc_run` for its scope, checks and errors.

The current catalog and native configuration readers cover a limited set of
documented identifiers. They retain unverified status and reject unknown or
ambiguous inputs. Residue-property weighting of 3D topographic indices is
forbidden; 3D topographic tags are not yet accepted because the engine's unit
weight syntax has not been verified. This is a temporary validation limitation,
not an intended exclusion of unweighted 3D indices.

The isolated development dependencies are listed in `environment.yml`.
ProtDCal and the reference articles are not bundled in the R package. See
`docs/R_PACKAGE_IMPLEMENTATION_PLAN.md` for the staged implementation plan and
the required scientific and engine verification work.

For the current checkpoint, blockers and exact next action, start with
`docs/IMPLEMENTATION_STATUS.md`; consult `docs/TESTING.md` for the test baseline.
`docs/ENGINE_DISCREPANCIES.md` lists where the engine differs from its paper and
help, including defects in some published descriptors.

`pdc_engine()` records an external JAR location; `pdc_doctor()` checks the
JAR manifest, its declared class-path files, configuration resources, SHA-256
fingerprints, and the Java version. It does not execute the JAR. A successful
diagnostic does not establish engine compatibility or numerical correctness.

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

Runtime testing of the locally supplied v4.0 JAR found that `Vm`, `Anp`, and
`At` are listed in help material but are reported by that JAR as undefined;
they remain visible in the catalog with that observation attached; support in
other builds and configurations has not been resolved. The same tests found that
residue-type groups produce only `N1`, `N2`, and `N3` columns for
unmodified built-in properties, while property
and whole-protein groups produced the full cataloged invariant set in the test
fixture. This observed group/invariant boundary is covered by regression tests;
do not assume it applies to other ProtDCal builds without retesting.

The tested FASTA matrix also omitted `Gw(U)` columns for `ALA`, `CYS`, `GLY`,
`ILE`, `LEU`, `MET`, `PHE`, `PRO`, `VAL`, `ALR`, and `UFR`. These 11 pairs are
listed as observed omissions in the compatibility catalog. Their general cause
and behavior for other inputs remain unverified, so they are not globally rejected.
The test suite separately executes all remaining sequence-index/group pairs at
`N1`, the tested group/invariant availability matrix for `Mw`, and exercises 73,416 semantic
tag combinations (both tag orders) from the current catalog. These results are
specific to the tested JAR fingerprint and fixtures.