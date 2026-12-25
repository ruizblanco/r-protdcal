# ProtDCal in R: the R engine and the two-engine package

This report describes the R engine of the package, how it was validated
against the original ProtDCal program, and how the two engines share the
package. It is meant for the maintainers; it was the basis of the review
before the R engine joined `dev` (2026-12-24). User documentation
is the descriptor reference in `docs/tables` (start at `index.Rmd`; every
difference from ProtDCal 4 is on `legacy.Rmd`, "Moving from the legacy
engine"). The layout and its measured costs are in `ARCHITECTURE.md`.

## 1. Purpose

The R engine is a re-implementation of the ProtDCal descriptor engine in R,
aiming at more than a port of the Java program:

- **Performance:** no Java, proteins on parallel workers, a per-protein cache
  of shared quantities (distances, areas, hydrogen bonds).
- **Consistency:** one definition per descriptor, the same for sequences,
  structures, tags and projects; definitions that follow the published
  descriptors and physical sense; every combination of index, modifier,
  group and invariant calculated, with trivial columns removed on request.
- **Reproducibility:** values independent of the order of the residues and
  of the position of a structure in space; every constant in one versioned
  file whose version and SHA-256 every result records; `NA` for undefined
  values instead of a sentinel that a real result can take.
- **Documentation:** a page per table of the ProtDCal supporting information,
  with the formula behind every value and practical advice for building
  feature sets.

Re-implementing the descriptors from their publications and checking every
value against the original program located the places where ProtDCal 4
computes something other than its documentation, or something not
physically meaningful. There the R engine computes the documented,
consistent quantity. These deviations are intended; they are listed with
their effect on `docs/tables/legacy.Rmd`.

## 2. The package

Two engines behind one front end, `pdc_calculate()`:

- **R engine** (`pdc_engine_r()`, the default): pure R (base R plus `stats`,
  `utils`, `parallel`), sequences and structures, weighted 3D indices,
  project functions.
- **JAR engine** (`pdc_engine_jar()`): `dev`'s wrapper of the ProtDCal 4.5
  JAR, kept as the legacy engine to reproduce ProtDCal 4 feature sets. The
  JAR, the two libraries command-line runs load (CDK, JAMA) and the resource
  files are distributed in the companion package protdcaljar, found by
  default.
  Sequences only, and only descriptors whose JAR output has been
  characterized; it never changes a value.

| Part | Files | Content |
|---|---|---|
| Front end | `R/core-calculate.R`, `R/core-request.R`, `R/core-engine.R` | `pdc_calculate()`; request (tags or project, custom resources, settings) validated once; four-method plugin interface; chunks and parallel workers for any engine |
| Shared input and grammar | `R/core-input.R`, `R/core-pdb.R`, `R/core-grammar.R`, `R/core-data.R` | FASTA, sequences, PDB (first model, first altLoc of each residue, chains, HELIX/SHEET/TURN); descriptor grammar and catalog; residue tables |
| Projects and IDL | `R/core-project.R` | `.proj` reading and writing (ProtDCal 4 format and an annotated dialect), comprehensive template, expansion, IDL files |
| R engine | `R/r-*.R` | 15 property indices, `Gw(U)`, `Gs(U)`, `W(U)`, custom properties (also read from delimited files); modifiers `NO`, `AC`, `GR`, `KH`, `IB`, `ES`; residue, property, custom and structure groups; 23 invariants; torsions, surface (`A`, `DA`, `DAnp`, `INT`, `SUP`, `wSp`, `W(F)`, `Gw(F)`, `Gs(F)`, `DGs`, `DGw`), energies (`HBd`, `wDHBd`, `DGel`, `DGLJ`, `DGtor`, `lnFD`, `DGc(F)`), contact indices with any weight, project functions; residue values after the modifier |
| Constants | `inst/constants/r-engine.yml`, `R/r-constants.R` | every fixed constant of the R engine, with unit, source and, for fitted constants, `fitted: factor` or `intercept`; read and checked when the package loads; `pdc_constants()` |
| JAR engine | `R/jar-*.R` | `dev`'s wrapper (catalog, tags, files, specs, diagnostics, plan, workspace, run, output) and the plugin adapter `R/jar-backend.R` |

### Interface

- `pdc_calculate(x, descriptors = NULL, project = NULL, engine = pdc_engine_r(), properties, groups, settings, workers = 1, cluster = NULL, drop_trivial = FALSE, residues = FALSE)`:
  sequences, FASTA or PDB files, directories, or proteins from
  `pdc_read_pdb()`. Returns a data frame, one row per protein, with the
  attribute `engine` (the package version and constants file of the R
  engine, or the fingerprints of the JAR runs). With `residues = TRUE`,
  `pdc_residues(result)` gives the residue values: one row per residue
  (protein, chain, position, PDB number and insertion code, residue type),
  one column per `INDEX_MODIFIER` of the request; the R engine applies the
  modifier, the JAR engine returns ProtDCal 4.5's residue table (unmodified
  values, `INDEX_NO`).
- `pdc_engine_r()`, `pdc_engine_jar(jar = NULL, java, decimals = -1, timeout, memory_mb)`, `pdc_constants(section)`.
- `pdc_catalog(type)` (every identifier, with what each engine does with it), `pdc_parse_descriptors()` (with a column saying whether the JAR engine calculates each tag), `pdc_read_fasta()`, `pdc_read_pdb()`, `pdc_trivial_columns()`.
- `pdc_read_properties(path)`: custom residue properties from delimited files (one line per residue or per property, as ProtDCal's `PropertyIndices.idx`); every `properties` argument also takes the paths directly.
- Projects: `pdc_project()`, `pdc_project_template()`, `pdc_project_read()`, `pdc_project_write()`, `pdc_project_descriptors()`, `pdc_project_summary()`; IDL: `pdc_project_to_idl()`, `pdc_idl_read()`, `pdc_idl_write()`.
- Both engines run through `pdc_calculate()`; `dev`'s `pdc_run()` became `pdc_calculate(engine = pdc_engine_jar())`, with the JAR's printed numbers on request (`tokens = TRUE`). `pdc_engine()`, `pdc_doctor()` and `read_pdc_protein_output()` are unchanged. Projects and IDL files have one reader and writer for both engines (`pdc_project_read()`, `pdc_idl_read()` and their writers).

### Creating projects

1. **Comprehensive template, then simplify.** `pdc_project_template("my.proj", input = "pdb")`
   writes every available descriptor in the annotated dialect, one item per
   line with its description and a guide at the top; deleting lines removes
   descriptors. `pdc_project_summary()` shows the resulting size.
2. **Programmatic.** `pdc_project(indices, groups, invariants, modifier, weights, functions, properties, custom_groups, settings, input)`
   validates everything at once; `pdc_project_write(project, path, dialect = "protdcal4")`
   writes a file the JAR runs unchanged (checked against the JAR), or
   `dialect = "annotated"` a commented file.

A project, its file in either dialect and its IDL give identical values
(tested), weighted 3D indices included.

### Constants

Every fixed constant (radii, probe, tessellation, hydrogen-bond geometry and
energies, unfolded areas, energy constants, contact windows, the weights of
the project functions) is in `inst/constants/r-engine.yml` (version 7). The
constants that ProtDCal fitted to experimental data were fitted to its own
versions of the terms; the R engine's are fitted to its own terms
(`data-raw/fitting`, `docs/FITTING_FEASIBILITY.md`), with the published
values in their sources: $k_{LJ}$ 52.56, $k_{el}$ 18.71 and $k_{tor}$ 16.92
kJ/mol against Amber ff14SB energies of 152 proteins (electrostatics in
water, generalized Born); $k_{np}$ 0.04648 kJ/(mol Å²) and $k_w$ 0.08248 on
1151 proteins (DGwat = −DGconf); $w_1$ 0.004162, $w_2$ −0.05242 and $w_3$
−7.565 kJ/mol on experimental stabilities (30 proteins, validated on 57);
$\gamma$ = $w_1$, chosen on two decoy sets; the `ln(kf)` coefficients 11.19,
−439.7, 421.5 and 25.45 on experimental folding rates (67 proteins,
validated on 16), with `DGpack` weighted by $w_1$ in its energy term. A refit
needs only a new version of the file; base constants first, then the
weights of the functions (`docs/tables/composites.Rmd`).

## 3. Validation against ProtDCal

ProtDCal 4.5 is the reference (4.0 and the development build supplied by
the author give bit-identical values). The comparisons label each value
with the identifier of the documented difference that applies to it, if
any, and require exact agreement elsewhere.

**Parity benchmark** (`benchmarks/parity-r-engine.R`; sequences, custom
properties and groups, and six example structures of ProtDCal): 111,888
values. 66,329 carry a documented difference (D018 41,848; D016/D017 9,808;
D066 6,084; D001 2,728; D032 1,356; D029 1,188; D028 972; D024 283; D038 360;
D067 360, with D018 180 and D066 150 more; D050 240; D052 240; D044 180; D048
180; D034 120; D003 52). Of the other 45,559, **99.99 % agree to a relative
1e-9**; the 4 that differ are coefficients of variation and dispersions
(`CV`, `DE` of `HP` and `DHf`) of groups whose values are all equal, where ProtDCal returns
rounding noise (below 1e-13) and the R engine 0. Every `HBd` value agrees:
with ProtDCal's template for the amide hydrogens (D056) the two engines find
the same hydrogen bonds. The D067 values times the ratio of ProtDCal's fitted
factor to the R engine's give its values.

| Agreement where no difference applies | Indices |
|---|---|
| exact everywhere | `Mw`, `ISA`, `Xi`, `Ap`, `L1-9`, `Gw(U)`, `W(U)`, `HBd`; every contact index (`wNc`, `wCO`, `wLCO`, `wCTP`, `wFLC`, `wNLC`, `wR2`) with every weight; torsion classes; `lnFD`, `Phi`, `Psi`; `DGLJ`, `DGtor` times the fitted factor |
| exact except named cases (≥ 99.9 %) | `HP`, `DHf`: `CV` and `DE` of groups whose values are all equal (ProtDCal's variance is rounding noise there) |

**Residue values** (`benchmarks/residue-parity.R`, the 4.5 residue table of
five chain-A structures and 2CI2): `Mw`, `HP`, `Gw(U)`, `W(U)`, `Phi`, `Psi`,
`HBd`, `lnFD`, `wNc`, `wCO`, `wLCO`, `wCTP`, `wFLC`, `wNLC`, `wR2` agree for
every residue of the chain-A structures (2CI2 differs through its doubled
chain, D032), `DGLJ` and `DGtor` times their factors, and `DGc(F)` for every
residue but the first of each chain, which ProtDCal sets to 0 (D044); the areas and the indices
built on them follow the documented surface differences (D038, D066).

**Source-level confirmation** (`benchmarks/jar-source-repro.R`): ProtDCal's
algorithms for the surface (D038) and the unpaired hydrogen bonds (D048),
recomputed in R from the decompiled source, reproduce every residue area and
`wDHBd`/`HBd` value of six structures (469 residues) to 6e-13; correcting
the defect gives areas that no longer depend on the position of the
structure.

**Both engines through the front end** (`benchmarks/engines.R`): 450,000
values of 500 proteins × 900 common sequence descriptors agree to a relative
difference of at most 5.9e-13, except the property scales with the GLN/GLU
exchange (D018) and `Gs(U)` (D066), with `NA` in the same places.

**Project functions** (`tests/testthat/test-r-energy.R`): `DGconf` exact;
`DGHBd` with ProtDCal's energies and the full bond search; `DGpack` the full
packing term (contacts, torsions, `DGHBd`) built from the indices; `DGscr`,
`DGfold` and `ln(kf)` with the fitted weights of the constants file; the
area term of `DGwat` sums `DAnp` over every residue (D074). For 1UBQ:
`DGpack` −3,234.15, `DGwat` −384.01, `DGconf` 356.03, `DGscr` −397.47,
`DGfold` −19.56 kJ/mol, `ln(kf)` 5.23.

## 4. Performance

`benchmarks/r-engine.R`, Windows 11, laptop Intel i7-8550U (4 cores, 8
threads), R 4.4.3 from the Conda environment; wall-clock seconds of one run
(JAR: OpenJDK of the same environment, IDL mode, run directly without the
wrapper's checks).

| Input | Engine | Workers | Proteins | Descriptors | Seconds |
|---|---|---|---|---|---|
| 2,000 random sequences (median 250 residues) | R | 1 | 2,000 | 1,080 | 27.5 |
| | R | 2 | 2,000 | 1,080 | 21.8 |
| | R | 4 | 2,000 | 1,080 | 16.2 |
| | JAR (4.0 and 4.5 alike) | 1 | 2,000 | 1,080 | 58.5 |
| 16 example structures | R | 1 | 16 | 555 | 21.6 |
| | R | 2 | 16 | 555 | 17.8 |
| | R | 4 | 16 | 555 | 13.6 |
| | JAR (one Java start per file) | | 16 | 556 | 23.5 |

Serial R is about twice as fast as the JAR on these sequence descriptors
(modifier `NO`); with the modifier `ES`, which dominates the JAR's time, the
R engine is 20 times faster (`ARCHITECTURE.md`). On structures the cost is
dominated by the accessible surface (about 1 s for 100 residues). Starting
workers costs about 1.2 s (each loads the package), so the gain from workers
grows with the size of the request; a cluster can be reused across calls
with `cluster =`.

## 5. Two engines as plugins of one front end

Summary of `ARCHITECTURE.md`:

- An engine is an S3 object with four methods (prepare, run a chunk, number
  of chunks, provenance) and two optional ones (identity, memory). The JAR
  plugin is about 60 lines and reuses `dev`'s plan,
  workspace, Java launch and output verification unchanged; its values are
  identical to those of the wrapper's own runner. Dispatch costs less than measurement noise.
- The JAR gets parallel workers from the shared front end. The wrapper runs
  Java with `-XX:+UseSerialGC`, which gives the same values as the default
  parallel garbage collector with a quarter of the CPU, so that workers do
  not compete for cores.
- A staged migration (M1-M8, done on `dev`) removed the code that did the
  same jobs twice (custom resources, sequence checks, tag parsing, catalogs,
  project and IDL files, the public entry point), keeping `dev`'s fail-closed
  allowlist inside the JAR plugin. What remains written twice is listed in
  `ARCHITECTURE.md` section 4.2 (project expansion and settings, 46 lines of
  the JAR wrapper against 34 shared).
- The same tag can mean different values in the two engines, so every result
  records its engine and constants, and a frozen feature set
  (`pdc_freeze()`) records them too; its replay with another engine or other
  constants is refused.

## 6. Tests

| File | Content | Needs the JAR |
|---|---|---|
| `test-core-engines.R` | the front end with a test engine (order, shape, `NA`), both engines through one interface, JAR values = the wrapper's runner, printed numbers on request, worker refusals with their classes, JAR = R engine where no documented difference applies, JAR with workers = serial, custom resources, refusals, one kurtosis warning | partly |
| `test-core-project.R` | project building, both dialects, template, IDL, JAR runs of written files, weighted 3D round trip | partly |
| `test-r-engine.R` | parsing, modifiers, invariants, standard S and K, means, custom resources, property files in both layouts and their refusals, FASTA, parallel = serial | no |
| `test-r-engine-parity.R` | sequence indices, custom properties, groups and settings against the JAR | yes |
| `test-r-structure.R` | PDB reading, chains, alternate locations, secondary structure, torsions; comparison on nine structures | partly (example data) |
| `test-r-surface.R` | radii, isolated residues (exact), non-polar areas of all 20 residue types, `DA`/`DAnp`/polar difference never positive, chain ends and gaps, file hydrogens, OXT, `INT`/`SUP`/`wSp`, `W(F)`, `Gw(F)`, `DGw` | no |
| `test-r-constants.R` | the constants file: complete, sources given, residue codes N and Y kept, fitted constants 1 and 0, malformed files refused, an edited file changes the values, provenance in the result | no |
| `test-r-energy.R` | `HBd`, `lnFD` exact, `DGel`, `DGLJ`, `DGtor` exact up to the fitted factors, chain B = chain A, `DGc(F)` sums to `DGconf`, `wDHBd`, functions | no |
| `test-r-contacts.R` | every contact index and weight, chains and residue numbers | no |
| `test-jar-*.R` | `dev`'s tests of the JAR wrapper, unchanged | partly |

Full suite (`bash .local/suite.sh`, JAR engine ProtDCal 4.5 required) and
`R CMD check`: see `TESTING.md` for the current baseline.
