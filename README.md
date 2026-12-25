# r-protdcal

R interface to ProtDCal: numerical descriptors of protein sequences and 3D
structures, ready to use as features in machine learning and QSAR models.
Development is in progress.

```r
seqs <- c(protein1 = "ACDEFGHIK", protein2 = "MKTAYIAKQR")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_AC2_NPR_Ar"))            # R engine
pdc_calculate("structures/", project = "exploration.proj", workers = 4)
pdc_calculate(seqs, "Mw_NO_PRT_N1", engine = pdc_engine_jar())    # legacy engine
x <- pdc_calculate(seqs, "HP_AC2_PRT_N1", residues = TRUE)            # with residue values
pdc_residues(x)
```

## Installation

protdcal installs from GitHub. Choose one of two installations.

**R engine only.** The package alone computes every descriptor with the R
engine. It needs neither Java nor the ProtDCal program, and does not
install them.

```r
install.packages("remotes")
remotes::install_github("ruizblanco/r-protdcal")
```

**Both engines.** To also reproduce feature sets computed with ProtDCal 4,
add the legacy engine: install the companion package
[protdcaljar](https://github.com/ruizblanco/protdcaljar), which contains
ProtDCal 4.5, and Java 8 or later.

```r
install.packages("remotes")
remotes::install_github("ruizblanco/r-protdcal")
remotes::install_github("ruizblanco/protdcaljar")
```

protdcal finds Java on the system path; otherwise give its location with
`pdc_engine_jar(java = "path/to/java")`. `pdc_doctor(pdc_engine())` checks
the legacy engine: the program, its libraries and the Java version.
protdcaljar can be added to an R-only installation at any time, and
removed again; the R engine does not change.

`pak::pak()` takes the same names (`pak::pak("ruizblanco/r-protdcal")`,
`pak::pak("ruizblanco/protdcaljar")`) on macOS and Linux, and on Windows
with [Rtools](https://cran.r-project.org/bin/windows/Rtools/) installed.
Without Rtools, pak refuses on Windows to install packages from GitHub,
even packages without compiled code such as these two; use remotes.

### Dependencies

| For | Needs | Comes from |
|---|---|---|
| Installing and running, both installations | R 4.1 or later, and the R packages digest, processx, ps and yaml (parallel, stats and utils come with R) | `install_github()` installs the R packages from CRAN; no compiler is needed, since the package has no compiled code |
| The legacy engine | protdcaljar (ProtDCal 4.5 with the two libraries it loads, CDK and JAMA), and Java 8 or later (a runtime is enough) | protdcaljar from GitHub, as above; Java from the operating system or a distribution such as [Eclipse Temurin](https://adoptium.net) |
| Parallel workers (`workers = 4`) | nothing more: the workers are R processes on the same machine, started with the parallel package, each loading the installed protdcal | R |
| The tests | testthat 3 or later, withr, zip; with protdcaljar and Java, also the tests of the legacy engine and the comparisons of the R engine with it | `install.packages()` |
| Refitting the constants (`data-raw/fitting/`) | pkgload; for the force-field targets, Python 3 with OpenMM and PDBFixer | `install.packages()`; Python packages from conda-forge, as in `environment.yml` |
| Rendering `docs/tables` | rmarkdown, knitr, pkgload, and pandoc | `install.packages()`; pandoc comes with RStudio or from [pandoc.org](https://pandoc.org) |

What the R packages do: digest computes the SHA-256 fingerprints that every
result records (the R engine's constants file; the JAR, its libraries and
Java); yaml reads the constants file; processx starts Java with a time limit
and in its own working folder; ps reads the machine's memory, which is
checked before the legacy engine starts several Java runs at once. Each Java
run may use up to `memory_mb` (1024 MB by default) of memory; the R engine
needs no setting.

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
  ProtDCal 4.5 program, distributed in the companion package
  [protdcaljar](https://github.com/ruizblanco/protdcaljar), run through the
  package's JAR wrapper, to reproduce
  feature sets computed with ProtDCal 4. Sequences only, and only
  descriptors whose JAR output has been characterized; values are never
  changed.

Both engines take the same request (descriptor tags or a project, custom
properties and groups, settings) and return the same kind of table. Every
result records the engine that made it; `pdc_freeze(result)` keeps its
columns, resources and engine, and `pdc_calculate(new_proteins, features)`
calculates exactly those columns for new proteins, refusing an engine or
constants file that would give other values. On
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
  the JAR wrapper relies on; `docs/FITTING_FEASIBILITY.md`: the data, method
  and results of the fits of the R engine's constants (`data-raw/fitting/`).

## JAR engine and wrapper

The JAR engine takes the same requests as the R engine:

```r
jar <- pdc_engine_jar()     # ProtDCal 4.5 from protdcaljar; or pdc_engine_jar("path/to/ProtDCal.jar")
result <- pdc_calculate(c(protein1 = "ACDEFGHIK"), "Mw_NO_PRT_N1", engine = jar, residues = TRUE)
pdc_residues(result)
# The numbers as the JAR printed them
attr(pdc_calculate(c(protein1 = "ACDEFGHIK"), "Mw_NO_PRT_N1",
                   engine = pdc_engine_jar(decimals = 3, tokens = TRUE)), "tokens")
```

It works with the characterized ProtDCal 4.5 JAR only (4.0 gives the same
values), was tested on Windows only, and uses a table only if it is complete
and exactly the one requested. See `?pdc_engine_jar` for its scope, checks
and errors. Its catalog covers the documented identifiers whose JAR output
has been characterized and rejects unknown or ambiguous inputs; 3D indices
are not run through the JAR.

`pdc_engine()` records an external JAR location; `pdc_doctor()` checks the
JAR manifest, its declared class-path files, configuration resources,
SHA-256 fingerprints and the Java version. It does not execute the JAR, and
a successful diagnostic does not establish numerical correctness.

The JAR engine needs only these files of the ProtDCal 4.5 distribution, in
its layout: `ProtDCal.jar`, the two libraries that command-line runs load
(`lib/cdk-1-5-10.jar` and `lib/Jama-1.0.2.jar`), and `parameter.cfg`,
`groups.gdm` and `PropertyIndices.idx`, which `pdc_doctor()` checks (each run
generates its own copies). The other eight libraries named in the JAR's
manifest serve only the graphical interface; the results are byte-identical
without them, and they are fingerprinted when present. The companion package
protdcaljar ships exactly these six files. For development, the full
distribution in `ProtDCal_v4.5/` (git-ignored) also provides the example
structures of `Datasets/Pdb_Protein_Format`, used by tests and benchmarks,
and `Help/pages`, used by the documentation.

## Development

The isolated development dependencies are listed in `environment.yml`.

The test suite includes synthetic FASTA calculations with the real JAR in
both project and IDL modes. Each test copies the engine and its declared
dependencies into a disposable workspace; the original installation is never
used as a working directory. Set `PROTDCAL_TEST_JAR` to the JAR and
`PROTDCAL_TEST_JAVA` to a Java executable to enable these tests (without
`PROTDCAL_TEST_JAR` the JAR of protdcaljar is used, if installed), and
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
distributed under licenses compatible with it (MIT, BSD, GPL). ProtDCal 4.5,
used by the JAR engine, is distributed in the companion package protdcaljar,
also under the MIT license; the two Java libraries it ships keep their own
licenses (CDK under the LGPL, with the libraries it bundles; JAMA in the
public domain).
