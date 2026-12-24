# r-protdcal

R interface to ProtDCal: numerical descriptors of protein sequences and 3D
structures, ready to use as features in machine learning and QSAR models.
Development is in progress.

```r
seqs <- c(protein1 = "ACDEFGHIK", protein2 = "MKTAYIAKQR")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_AC2_NPR_Ar"))            # R engine
pdc_calculate("structures/", project = "exploration.proj", workers = 4)
pdc_calculate(seqs, "Mw_NO_PRT_N1", engine = pdc_engine_jar("path/to/ProtDCal.jar"))
x <- pdc_calculate(seqs, "HP_AC2_PRT_N1", residues = TRUE)            # with residue values
pdc_residues(x)
```

## Two engines, one interface

- **R engine** (`pdc_engine_r()`, the default): ProtDCal re-implemented in R.
  No Java; sequences and structures, weighted 3D contact indices and the
  project functions; proteins in parallel. It aims at performance,
  consistency, reproducibility (every constant in one versioned file,
  recorded with each result) and complete documentation. Where ProtDCal 4
  computes something other than its documentation, the R engine computes
  the documented quantity, so some values differ from ProtDCal 4 by design.
  Undefined values are `NA`.
- **JAR engine** (`pdc_engine_jar()`, the legacy engine): the original
  ProtDCal 4.5 program run through the package's JAR wrapper, to reproduce
  feature sets computed with ProtDCal 4. Sequences only, and only
  descriptors whose JAR output has been characterized; values are never
  changed.

Both engines take the same request (descriptor tags or a project, custom
properties and groups, settings) and return the same kind of table. On
request (`residues = TRUE`) they also return the residue values behind the
descriptors: the R engine after the modifier, the JAR engine as ProtDCal 4.5
writes them (unmodified). Projects
(`.proj`) are built with `pdc_project()` or `pdc_project_template()` and
read, written and converted to `.idl` with `pdc_project_read()`,
`pdc_project_write()` and `pdc_project_to_idl()`.

## Documentation

- `?pdc_calculate`, `?pdc_engine_r`, `?pdc_project`: the functions.
- `docs/tables/`: the descriptor reference, one page per table of the
  ProtDCal supporting information, with the formula and meaning of every
  descriptor and advice for building feature sets. Start at
  `docs/tables/index.Rmd`; `docs/tables/legacy.Rmd` lists what changes when
  moving from ProtDCal 4. Render with `Rscript docs/tables/render.R`.
- `docs/R_ENGINE_REPORT.md`: the R engine and its validation against
  ProtDCal; `docs/ARCHITECTURE.md`: the two-engine layout and its costs;
  `docs/TESTING.md`: the test suite and its baseline;
  `docs/NATIVE_CONTRACT.md`: the observed behaviour of the ProtDCal JAR that
  the JAR wrapper relies on; `docs/ENGINE_DISCREPANCIES.md`: questions still
  open with the ProtDCal author.

## JAR engine and wrapper

The JAR wrapper can also be used directly:

```r
engine <- pdc_engine("path/to/ProtDCal.jar")
result <- pdc_run(c(protein1 = "ACDEFGHIK"), tags = "Mw_NO_PRT_N1", engine = engine)
result$data
result$residues
```

`pdc_run()` accepts exact tags or a combination of indices, groups and
invariants. It works with the characterized ProtDCal 4.5 JAR only (4.0 gives
the same values), was tested on Windows only, and returns a table only if it
is complete and exactly the one requested. See `?pdc_run` for its scope,
checks and errors. Its catalog covers the documented identifiers whose JAR
output has been characterized and rejects unknown or ambiguous inputs; 3D
indices are not run through the JAR.

`pdc_engine()` records an external JAR location; `pdc_doctor()` checks the
JAR manifest, its declared class-path files, configuration resources,
SHA-256 fingerprints and the Java version. It does not execute the JAR, and
a successful diagnostic does not establish numerical correctness.

The JAR engine needs only these files of the ProtDCal 4.5 distribution, in
its layout: `ProtDCal.jar`, the ten JARs of `lib/` named in its manifest
(the wrapper refuses to run if one is missing), and `parameter.cfg`,
`groups.gdm` and `PropertyIndices.idx`, which `pdc_doctor()` checks (each run
generates its own copies). The example structures of
`Datasets/Pdb_Protein_Format` are used by tests and benchmarks, and
`Help/pages` by the documentation; the rest of the distribution is not
needed. ProtDCal and the reference articles are not bundled in the R
package.

## Development

The isolated development dependencies are listed in `environment.yml`.

The test suite includes synthetic FASTA calculations with the real JAR in
both project and IDL modes. Each test copies the engine and its declared
dependencies into a disposable workspace; the original installation is never
used as a working directory. Set `PROTDCAL_TEST_JAR` to the JAR and
`PROTDCAL_TEST_JAVA` to a Java executable to enable these tests, and
`PROTDCAL_TEST_REQUIRED=true` in engine-enabled CI to fail instead of
skipping when either is missing. These tests validate the exercised build
and fixtures, not every descriptor or platform; `docs/TESTING.md` gives the
details and the current baseline.

`read_pdc_protein_output()` reads the JAR's output tables with explicit `us`
and `plain` numeric styles, exact ordered schema checks and raw-token
preservation; it keeps `-9999` by default, and optional conversion to `NA`
retains a sentinel mask.

## License

The package is released under the MIT license (`LICENSE.md`), copyright
Bruno Ruiz-Blanco, with the agreement of all authors of ProtDCal. The MIT
license covers the whole package: the R engine, the JAR wrapper, the
residue tables and the documentation. The package's R dependencies are
distributed under licenses compatible with it (MIT, BSD, GPL). The ProtDCal
4.5 distribution used by the JAR engine is not part of the package: it is
obtained separately, and its bundled Java libraries (among them CDK,
JFreeChart and JCommon, under the LGPL) keep their own licenses.
