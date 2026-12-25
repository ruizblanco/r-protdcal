# r-protdcal

R interface to ProtDCal: numerical descriptors of protein sequences and
3D structures, ready to use as features in machine learning and QSAR
models. Development is in progress.

``` r

seqs <- c(protein1 = "ACDEFGHIK", protein2 = "MKTAYIAKQR")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_AC2_NPR_Ar"))            # R engine
pdc_calculate("structures/", project = "exploration.proj", workers = 4)
pdc_calculate(seqs, "Mw_NO_PRT_N1", engine = pdc_engine_jar())    # JAR engine
x <- pdc_calculate(seqs, "HP_AC2_PRT_N1", residues = TRUE)            # with residue values
pdc_residues(x)
```

## Installation

protdcal and its companion package protdcaljar are published on
[R-universe](https://ruizblanco.r-universe.dev), which builds binary
packages for Windows, macOS and Linux:
[`install.packages()`](https://rdrr.io/r/utils/install.packages.html)
installs them as it installs CRAN packages, without Rtools or any other
tool. The second repository in the commands below supplies the
dependencies from CRAN. Choose one of two installations.

**R engine only.** The package alone computes every descriptor with the
R engine. It needs neither Java nor the ProtDCal program, and does not
install them.

``` r

install.packages("protdcal",
                 repos = c("https://ruizblanco.r-universe.dev", "https://cloud.r-project.org"))
```

**Both engines.** To also reproduce feature sets computed with ProtDCal
4, add the JAR engine: the companion package
[protdcaljar](https://github.com/ruizblanco/protdcaljar), which contains
ProtDCal 4.5, and Java 8 or later.

``` r

install.packages(c("protdcal", "protdcaljar"),
                 repos = c("https://ruizblanco.r-universe.dev", "https://cloud.r-project.org"))
```

protdcal finds Java on the system path; otherwise give its location with
`pdc_engine_jar(java = "path/to/java")`. `pdc_doctor(pdc_engine())`
checks the JAR engine: the program, its libraries and the Java version.
protdcaljar can be added to an R-only installation at any time, and
removed again; the R engine does not change.

**From GitHub.** The development version installs from the source
repositories with remotes:

``` r

install.packages("remotes")
remotes::install_github("ruizblanco/r-protdcal")
remotes::install_github("ruizblanco/protdcaljar")   # only for the JAR engine
```

[`pak::pak()`](https://pak.r-lib.org/reference/pak.html) takes the same
names (`pak::pak("ruizblanco/r-protdcal")`,
`pak::pak("ruizblanco/protdcaljar")`) on macOS and Linux, and on Windows
with [Rtools](https://cran.r-project.org/bin/windows/Rtools/) installed.
Without Rtools, pak refuses on Windows to install packages from GitHub,
even packages without compiled code such as these two; use remotes or
R-universe.

### Dependencies

| For | Needs | Comes from |
|----|----|----|
| Installing and running, both installations | R 4.1 or later, and the R packages digest, processx, ps and yaml (parallel, stats and utils come with R) | [`install.packages()`](https://rdrr.io/r/utils/install.packages.html) from R-universe, or `install_github()`, installs the R packages from CRAN; no compiler is needed, since the package has no compiled code |
| The JAR engine | protdcaljar (ProtDCal 4.5 with the two libraries it loads, CDK and JAMA), and Java 8 or later (a runtime is enough) | protdcaljar from R-universe or GitHub, as above; Java from the operating system or a distribution such as [Eclipse Temurin](https://adoptium.net) |
| Parallel workers (`workers = 4`) | nothing more: the workers are R processes on the same machine, started with the parallel package, each loading the installed protdcal | R |
| The tests | testthat 3 or later, withr, zip; with protdcaljar and Java, also the tests of the JAR engine and the comparisons of the R engine with it | [`install.packages()`](https://rdrr.io/r/utils/install.packages.html) |
| Building the vignettes and the website | rmarkdown, knitr, and pandoc; pkgdown and pkgload for the website | [`install.packages()`](https://rdrr.io/r/utils/install.packages.html); pandoc comes with RStudio or from [pandoc.org](https://pandoc.org) |

What the R packages do: digest computes the SHA-256 fingerprints that
every result records (the R engine’s constants file; the JAR, its
libraries and Java); yaml reads the constants file; processx starts Java
with a time limit and in its own working folder; ps reads the machine’s
memory, which is checked before the JAR engine starts several Java runs
at once. Each Java run may use up to `memory_mb` (1024 MB by default) of
memory; the R engine needs no setting.

## Usage

The [use
cases](https://ruizblanco.github.io/r-protdcal/articles/protdcal.html)
develop each of these tasks on the example data of the package
(`system.file("extdata", package = "protdcal")`).

### Descriptors of sequences

A descriptor is named by a tag `INDEX_MODIFIER_GROUP_INVARIANT`: a
residue index (a property such as the hydrophobicity `HP`, or a
structural index such as the contact number `wNc`), a modifier that
mixes each residue’s value with its neighbours along the chain (`NO` for
none, `AC2` autocorrelation at distance 2, …), the group of residues it
is summed over (`PRT` the whole protein, `NPR` the non-polar residues,
`HEX` the helices, …) and the invariant that turns the group’s values
into one number (`N1` the sum, `Ar` the arithmetic mean, `MI50` the
information content with 50 bins, …).

``` r

library(protdcal)
seqs <- c(protein1 = "MKTAYIAKQRQISFVKSHFSRQ", protein2 = "ACDEFGHIKLMNPQRSTVWY")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_AC2_PRT_Ar", "HP_NO_NPR_MI50"))
#>         id Mw_NO_PRT_N1 HP_AC2_PRT_Ar HP_NO_NPR_MI50
#> 1 protein1         2634     -1.383636       2.250000
#> 2 protein2         2375     -1.117000       3.169925
```

`x` also takes FASTA files, PDB files or directories holding them
(`pdc_calculate("proteins.fasta", ...)`). Every row is a protein, every
column a descriptor; undefined values are `NA`.

### Finding descriptors

[`pdc_catalog()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
lists the indices, modifiers, groups, invariants and weights with their
meaning, and which engine calculates each;
[`pdc_parse_descriptors()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
splits a tag into its parts and checks it. The [descriptor
reference](https://ruizblanco.github.io/r-protdcal/articles/descriptors.html)
explains every one of them.

``` r

pdc_catalog("index")
pdc_parse_descriptors("HP_AC2_NPR_Ar")
```

### Structures, projects and folding energies

A project combines indices, groups and invariants into a set of
descriptors, and adds the free-energy functions of ProtDCal for
structures: `DGfold` (folding free energy), `DGwat`, `DGconf`, `DGpack`,
`DGHBd`, `DGscr` (score of structural models) and `ln(kf)` (folding
rate).

``` r

proj <- pdc_project(indices = c("HP", "Mw", "wNc", "DGel"), modifier = "AC2",
                    groups = c("PRT", "HEX", "SHT"), invariants = c("N1", "Ar", "MI50"),
                    functions = c("DGfold", "ln(kf)"), input = "pdb")
pdc_project_summary(proj)       # 38 descriptors: 36 tags plus 2 functions
res <- pdc_calculate("structures/", project = proj, workers = 4)
```

Projects are also files:
`pdc_project_template("my.proj", input = "pdb")` writes every option;
delete or comment out (`#`) the lines not wanted, and calculate with
`pdc_calculate(x, project = "my.proj")`.
[`pdc_project_write()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
and
[`pdc_project_read()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
save and load a project, and read the `.proj` files of ProtDCal 4. With
`workers`, proteins are calculated in parallel R processes.

### Residue values

``` r

x <- pdc_calculate(seqs, "HP_AC2_PRT_N1", residues = TRUE)
pdc_residues(x)                 # one row per residue: id, chain, position, residue, HP_AC2
```

### Custom properties and groups

Any residue scale can be used as an index, and any range of positions as
a group:

``` r

kd <- list(KD = c(A = 1.8, R = -4.5, N = -3.5, D = -3.5, C = 2.5, Q = -3.5, E = -3.5,
                  G = -0.4, H = -3.2, I = 4.5, L = 3.8, K = -3.9, M = 1.9, F = 2.8,
                  P = -1.6, S = -0.8, T = -0.7, W = -0.9, Y = -1.3, V = 4.2))
pdc_calculate(seqs, "KD_AC1_PRT_Ar", properties = kd)
pdc_calculate(seqs, "HP_NO_seg1_N1", groups = list(seg1 = c(1, 10)))
```

Property files (also ProtDCal’s `PropertyIndices.idx`) are read with
[`pdc_read_properties()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_read_properties.md),
or passed by path in `properties`.

### Feature sets for new proteins

For a model, select the informative columns on the training proteins,
freeze them, and calculate exactly the same columns for new proteins:

``` r

train <- pdc_calculate(seqs, project = pdc_project(c("HP", "Mw"), invariants = c("N1", "Ar", "V")),
                       drop_trivial = TRUE)
features <- pdc_freeze(train)
pdc_calculate(c(protein3 = "MSTNPKPQRKTKRNTNRRPQDVKFPGG"), features)
```

A feature set records its engine, custom properties, groups, settings
and the version of the constants file; it refuses to calculate with
anything that would give other values. Every result records the same
information in `attr(result, "engine")`.

## Two engines, one interface

- **R engine**
  ([`pdc_engine_r()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md),
  the default): ProtDCal re-implemented in R. No Java; sequences and
  structures, weighted 3D contact indices and the project functions;
  proteins in parallel. It aims at performance, consistency,
  reproducibility (every constant in one versioned file, recorded with
  each result) and complete documentation. Where ProtDCal 4 computes
  something other than its documentation, the R engine computes the
  documented quantity, so some values differ from ProtDCal 4 by design.
  Undefined values are `NA`.
- **JAR engine**
  ([`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)):
  the original ProtDCal 4.5 program, distributed in the companion
  package [protdcaljar](https://github.com/ruizblanco/protdcaljar), run
  through the package’s JAR wrapper, to reproduce feature sets computed
  with ProtDCal 4. Sequences only, and only descriptors whose JAR output
  has been characterized; values are never changed.

Both engines take the same request (descriptor tags or a project, custom
properties and groups, settings) and return the same kind of table.
Every result records the engine that made it; `pdc_freeze(result)` keeps
its columns, resources and engine, and
`pdc_calculate(new_proteins, features)` calculates exactly those columns
for new proteins, refusing an engine or constants file that would give
other values. On request (`residues = TRUE`) they also return the
residue values behind the descriptors: the R engine after the modifier,
the JAR engine as ProtDCal 4.5 writes them (unmodified). Projects
(`.proj`) are built with
[`pdc_project()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
or
[`pdc_project_template()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
and read, written and converted to `.idl` with
[`pdc_project_read()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md),
[`pdc_project_write()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
and
[`pdc_project_to_idl()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md).

## Documentation

The [package website](https://ruizblanco.github.io/r-protdcal/) holds
the documentation:

- **Use cases**: worked examples, one vignette each, on the example data
  of the package: getting started, project files, protein-level features
  at scale, residue-level features, structures and energy functions,
  feature sets for inference, custom properties and groups. In R, with
  the package installed from R-universe: `browseVignettes("protdcal")`;
  their sources are indexed in
  [use_cases](https://github.com/ruizblanco/r-protdcal/blob/main/use_cases/README.md).
- **Descriptor reference**: one page per table of the ProtDCal
  supporting information, with the formula and meaning of every
  descriptor and advice for building feature sets
  ([overview](https://ruizblanco.github.io/r-protdcal/articles/descriptors.html)).
  The [JAR engine
  page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.html)
  lists where ProtDCal 4 computes something else. Sources:
  `vignettes/articles/`.
- **Reference**: the help pages
  ([`?pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md),
  [`?pdc_project`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md),
  [`?pdc_freeze`](https://ruizblanco.github.io/r-protdcal/reference/pdc_freeze.md),
  [`?pdc_engine_r`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)).
- For maintainers: `docs/ARCHITECTURE.md`, the two-engine layout;
  `docs/TESTING.md`, the test suite; `docs/NATIVE_CONTRACT.md`, the
  observed behaviour of the ProtDCal JAR that the JAR wrapper relies on.
  The website is built with pkgdown (`_pkgdown.yml`) and published from
  `main` by `.github/workflows/pkgdown.yaml`.

## JAR engine and wrapper

The JAR engine takes the same requests as the R engine:

``` r

jar <- pdc_engine_jar()     # ProtDCal 4.5 from protdcaljar; or pdc_engine_jar("path/to/ProtDCal.jar")
result <- pdc_calculate(c(protein1 = "ACDEFGHIK"), "Mw_NO_PRT_N1", engine = jar, residues = TRUE)
pdc_residues(result)
# The numbers as the JAR printed them
attr(pdc_calculate(c(protein1 = "ACDEFGHIK"), "Mw_NO_PRT_N1",
                   engine = pdc_engine_jar(decimals = 3, tokens = TRUE)), "tokens")
```

It works with the characterized ProtDCal 4.5 JAR only (4.0 gives the
same values), was tested on Windows only, and uses a table only if it is
complete and exactly the one requested. See
[`?pdc_engine_jar`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
for its scope, checks and errors. Its catalog covers the documented
identifiers whose JAR output has been characterized and rejects unknown
or ambiguous inputs; 3D indices are not run through the JAR.

[`pdc_engine()`](https://ruizblanco.github.io/r-protdcal/reference/protdcal-api.md)
records an external JAR location;
[`pdc_doctor()`](https://ruizblanco.github.io/r-protdcal/reference/protdcal-api.md)
checks the JAR manifest, its declared class-path files, configuration
resources, SHA-256 fingerprints and the Java version. It does not
execute the JAR, and a successful diagnostic does not establish
numerical correctness.

The JAR engine needs only these files of the ProtDCal 4.5 distribution,
in its layout: `ProtDCal.jar`, the two libraries that command-line runs
load (`lib/cdk-1-5-10.jar` and `lib/Jama-1.0.2.jar`), and
`parameter.cfg`, `groups.gdm` and `PropertyIndices.idx`, which
[`pdc_doctor()`](https://ruizblanco.github.io/r-protdcal/reference/protdcal-api.md)
checks (each run generates its own copies). The other eight libraries
named in the JAR’s manifest serve only the graphical interface; the
results are byte-identical without them, and they are fingerprinted when
present. The companion package protdcaljar ships exactly these six
files.

## Development

The isolated development dependencies are listed in `environment.yml`.

The test suite includes synthetic FASTA calculations with the real JAR
in both project and IDL modes. Each test copies the engine and its
declared dependencies into a disposable workspace; the original
installation is never used as a working directory. Set
`PROTDCAL_TEST_JAR` to the JAR and `PROTDCAL_TEST_JAVA` to a Java
executable to enable these tests (without `PROTDCAL_TEST_JAR` the JAR of
protdcaljar is used, if installed), and `PROTDCAL_TEST_REQUIRED=true` in
engine-enabled CI to fail instead of skipping when either is missing.
These tests validate the exercised build and fixtures, not every
descriptor or platform; `docs/TESTING.md` gives the details and the
current baseline.

[`read_pdc_protein_output()`](https://ruizblanco.github.io/r-protdcal/reference/protdcal-api.md)
reads the JAR’s output tables with explicit `us` and `plain` numeric
styles, exact ordered schema checks and raw-token preservation; it keeps
`-9999` by default, and optional conversion to `NA` retains a sentinel
mask.

## Citation

`citation("protdcal")` gives these references, also in BibTeX. To cite
protdcal in publications, cite the ProtDCal paper:

- Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
  ProtDCal: A program to compute general-purpose-numerical descriptors
  for sequences and 3D-structures of proteins. *BMC Bioinformatics*,
  16, 162.
  [doi:10.1186/s12859-015-0586-0](https://doi.org/10.1186/s12859-015-0586-0)

When using the thermodynamic indices or the project functions, cite also
the models they implement:

- Ruiz-Blanco, Y.B., Marrero-Ponce, Y., Paz, W., García, Y. and Salgado,
  J.
  2013. Global stability of protein folding from an empirical free
        energy function. *Journal of Theoretical Biology*, 321, 44-53.
        [doi:10.1016/j.jtbi.2012.12.023](https://doi.org/10.1016/j.jtbi.2012.12.023)
        (`DGconf`, `DGfold`, `DGwat`, `DGpack`)
- Ruiz-Blanco, Y.B., Marrero-Ponce, Y., García, Y., Puris, A., Bello,
  R., Green, J. and Sotomayor-Torres, C.M. (2014) A physics-based
  scoring function for protein structural decoys: Dynamic testing on
  targets of CASP-ROLL. *Chemical Physics Letters*, 610-611, 135-140.
  [doi:10.1016/j.cplett.2014.07.014](https://doi.org/10.1016/j.cplett.2014.07.014)
  (`DGscr`)
- Ruiz-Blanco, Y.B., Marrero-Ponce, Y., Prieto, P.J., Salgado, J.,
  García, Y. and Sotomayor-Torres, C.M. (2015) A Hooke’s law-based
  approach to protein folding rate. *Journal of Theoretical Biology*,
  364, 407-417.
  [doi:10.1016/j.jtbi.2014.09.002](https://doi.org/10.1016/j.jtbi.2014.09.002)
  (`ln(kf)`)

## License

The package is released under the MIT license (`LICENSE.md`), copyright
Bruno Ruiz-Blanco, with the agreement of all authors of ProtDCal. The
MIT license covers the whole package: the R engine, the JAR wrapper, the
residue tables and the documentation. The package’s R dependencies are
distributed under licenses compatible with it (MIT, BSD, GPL). ProtDCal
4.5, used by the JAR engine, is distributed in the companion package
protdcaljar, also under the MIT license; the two Java libraries it ships
keep their own licenses (CDK under the LGPL, with the libraries it
bundles; JAMA in the public domain).
