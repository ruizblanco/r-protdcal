# ProtDCal in R: report on the R engine and the two-engine package

Branch `feature/native-r-engine` (not merged). This report is for the author of
ProtDCal, to review before merging into `dev`. It says what was built, how the
R engine compares with ProtDCal 4.0 (the JAR), how the two engines share the
package, and which decisions are still open. Details of every difference are
in `ENGINE_DISCREPANCIES.md` (D-numbers); the plan, checkpoints and findings
log are in `R_ENGINE_PLAN.md`; the layout and its measured costs are in
`ARCHITECTURE.md`.

## 1. What was built

The package now has two engines behind one front end:

- **R engine** (`pdc_engine_r()`, the default): a pure-R implementation of the
  ProtDCal descriptor engine. It needs no Java (only base R: `stats`,
  `utils`, `parallel`), calculates sequences and structures, allows weighted
  3D indices, always corrects the confirmed errors of 4.0, and gives `NA` for
  undefined values. Corrections still awaiting your decision keep the 4.0
  behaviour unless switched on.
- **JAR engine** (`pdc_engine_jar()`): `dev`'s wrapper of the 4.0 JAR,
  unchanged, kept as the legacy engine for the values of 4.0, errors included.
  Sequences only, and only descriptors whose JAR output has been characterized.

The R engine's former legacy mode, which imitated the errors of 4.0, was
removed on 2026-12-22 (your decision): the values of 4.0 come from the JAR.

| Part | Files | Content |
|---|---|---|
| Front end | `R/core-calculate.R`, `R/core-request.R`, `R/core-engine.R` | `pdc_calculate()`; request (tags or project, custom resources, settings) validated once; four-method plugin interface; chunks and parallel workers for any engine |
| Shared input and grammar | `R/core-input.R`, `R/core-pdb.R`, `R/core-grammar.R`, `R/core-data.R` | FASTA, sequences, PDB (first model, first altLoc, chains, HELIX/SHEET/TURN); descriptor grammar and catalog; residue tables (GLN/GLU in place) |
| Projects and IDL | `R/core-project.R` | `.proj` reading and writing (4.0 format and an annotated dialect), comprehensive template, expansion, IDL files |
| R engine | `R/r-*.R` | 15 property indices, 146 TAE indices, `Gw(U)`, `Gs(U)`, `W(U)`, custom properties; modifiers `NO`, `AC`, `GR`, `KH`, `IB`, `ES`; residue, property, custom and structure groups; the 23 invariants; torsions, surface (`A`, `DA`, `DAnp`, `INT`, `SUP`, `wSp`, `W(F)`, `Gw(F)`, `Gs(F)`, `DGs`, `DGw`), energies (`HBd`, `wDHBd`, `DGel`, `DGLJ`, `DGtor`, `lnFD`, `Gc(F)`), contact indices with any weight, project functions; corrections registry |
| JAR engine | `R/jar-*.R` | `dev`'s wrapper (catalog, tags, files, specs, diagnostics, plan, workspace, run, output) and the plugin adapter `R/jar-backend.R` |

### Interface

- `pdc_calculate(x, descriptors = NULL, project = NULL, engine = pdc_engine_r(), properties, groups, settings, workers = 1, cluster = NULL)`:
  sequences (named character vector), FASTA or PDB files, directories, or
  proteins from `pdc_read_pdb()`. Returns a data frame, one row per protein,
  with the attribute `engine` (which engine, its corrections or the JAR
  fingerprints).
- `pdc_engine_r(corrections = NULL)`, `pdc_engine_jar(jar, java, decimals = -1, timeout, memory_mb)`.
- `pdc_corrections(corrections)`: the registry and what an engine applies.
- `pdc_catalog_r(type)`, `pdc_parse_descriptors()`, `pdc_read_fasta()`, `pdc_read_pdb()`.
- Projects: `pdc_project()`, `pdc_project_template()`, `pdc_project_read()`, `pdc_project_write()`, `pdc_project_descriptors()`, `pdc_project_summary()`; IDL: `pdc_project_to_idl()`, `pdc_idl_read()`, `pdc_idl_write()`.
- `dev`'s functions (`pdc_run()`, `pdc_engine()`, `pdc_doctor()`, `pdc_catalog()`, `read_pdc_*`) are unchanged.

### Parallel runs

Proteins are split into contiguous chunks of similar total length. Each worker
of a PSOCK cluster calculates every descriptor of its chunk; the R engine uses
a per-protein cache of shared quantities (distances, areas, hydrogen bonds).
Results are identical to a serial run for both engines (tested). The JAR
engine runs one Java process per worker.

### Creating projects

1. **Comprehensive template, then simplify.** `pdc_project_template("my.proj", input = "pdb")`
   writes every available descriptor in the annotated dialect, one item per
   line with its description and a guide at the top; deleting lines removes
   descriptors. `pdc_project_summary()` shows the resulting size.
2. **Programmatic.** `pdc_project(indices, groups, invariants, modifier, weights, functions, properties, custom_groups, settings, input)`
   validates everything at once; `pdc_project_write(project, path, dialect = "protdcal4")`
   writes a file the JAR runs unchanged (checked against the JAR), or
   `dialect = "annotated"` a commented file.

Weighted 3D indices are allowed in projects for the R engine
(`weights = list(wNc = c("HP", "EP1"))`); a project, its file in either dialect
and its IDL give identical values (tested), which the JAR does not guarantee
(D025, D036, D037).

## 2. Corrections

| ID | Status | 4.0 behaviour (the JAR engine) |
|---|---|---|
| D018 | applied | GLN and GLU values exchanged in IP, Pa, Pb, Z1, Z2, Z3 |
| D016 | applied | Skewness S divides by n(n - 2) instead of (n - 1)(n - 2) |
| D017 | applied | Kurtosis K sums squared running totals; depends on the order of residues |
| D027 | applied | Sizes in S and K multiplied as 32-bit integers (overflow above 1,292 residues for K) |
| D026 | applied | -9999 used both as a value and as the code for an undefined result (R: `NA`) |
| D032 | applied | Structures whose chain is not A: every residue counted twice in PRT, residue and property groups |
| D033 | applied | Structures with a blank chain identifier lose their secondary structure |
| D034 | applied | A residue listed in several HELIX, SHEET or TURN records counts several times in its group |
| D040 | applied | SUP<p> holds the internal residues (the same set as INT<p>) |
| D044 | applied | Gc(F) is not calculated |
| D050 | applied | wCLQ divides by the weights of connected pairs only |
| D052 | applied | wRWCO is not calculated |
| D001 | open | Information content uses k + 1 bins (the maximum gets its own bin) |
| D004 | open | AC and GR keep the unmodified value of residues without a neighbour at distance k |
| D005 | open | KH: each segment contributes product^(1/(2L)) instead of the square root of the product |
| D006 | open | IB: factor (N - 1)/2 instead of N - 1 |
| D015 | open | N1 and N3 sum signed values instead of absolute values |
| D024 | open | Geometric mean of a negative product: signed root instead of undefined |
| D030 | open | A custom range that ends after the last residue is ignored instead of truncated |
| D039 | open | DA and DAnp are A - A(unfolded); the help describes A(unfolded) - A |
| D047 | open | lnFD divides by N - 1 - x; the help gives N - x |
| D036 | open | wCO ignores the sequence separation of the contact order |

Applied corrections cannot be switched off (`pdc_engine_r(c(D018 = FALSE))` is
an error that points to the JAR engine). Open corrections are switched on with
`pdc_engine_r(corrections = c(D005 = TRUE))`.

Constants and rules recovered from the JAR where it differs from the help
(kw 0.295857, kel 7.607573 with the radius of gyration, kLJ 63.9809, knp
0.078953, k_conf RT 2.47815, W(F) gate, local contacts from separation 2) are
used by the R engine; they are listed for your decision in section 6.

## 3. Agreement with ProtDCal 4.0

`benchmarks/parity-r-engine.R` compares the R engine with the JAR value by
value: 8 random sequences of 31-333 residues (every non-TAE sequence index, 10
TAE indices, all six modifiers, whole-protein, property and residue groups,
every invariant) and 6 example structures (1UBQ, 1CSP, 1SHG, 1N88, 1BNI_A and
the chain-B structure 2CI2; every structure index, weights `None`, `HP`, `Mw`,
`TopDist`, secondary-structure and surface groups). Each value is labelled with
the correction that explains a difference, if any; values and a per-index
summary are written to `.local/parity/`.

**Result: 172,152 values. 49,102 are changed by an applied correction (D018
31,416; D016/D017 15,568; D032 1,320; D034 318; D050 240; D052 240). Of the
123,050 values no correction touches, 98.97 % are exact (relative difference
≤ 1e-9) and 99.17 % within 1 %.**

| Agreement (values without corrections) | Indices |
|---|---|
| exact everywhere | `Mw`, `ECI`, `ISA`, `Pt`, `Xi`, `Ap`, `Gs(U)`; every contact index (`wNc`, `wCO`, `wLCO`, `wCTP`, `wFLC`, `wNLC`, `wR2`; `wCLQ` and `wRWCO` are corrected) with every weight; torsion classes `wPhi*`, `wPsi*`; `Gw(F)`, `DGw` |
| exact except named cases (≥ 99.7 %) | `HP`, `DHf`, `L1-9`, TAE indices: `CV` and `DE` of groups whose values are all equal (the JAR's variance is rounding noise there), `IB` next to zero values (D029), information content when a value lies exactly on a bin edge (D001 ties) |
| 95-99.5 % | `Gw(U)`, `W(U)` (`IB`, D001 ties); `DGel`, `DGLJ`, `DGtor`, `lnFD`, `Phi`, `Psi` (exact on `PRT` and secondary-structure groups, differ on `INT` groups, whose membership follows the areas, D038) |
| follow the areas (D038) | `HBd` 89 %, `W(F)` 82 %, `wSp` 87 % (residues near the surface threshold); `A`, `DA`, `DAnp`, `Gs(F)`, `DGs` approximate (typically 7-12 % for `A`) |
| not reproduced | `wDHBd` (D048) |

The project functions are compared in `tests/testthat/test-r-energy.R` (D049):
`DGconf` exact, `DGwat` approximate, `DGHBd` per the help; `DGpack`,
`ln(kf)`, `DGscr` and `DGfold` follow the help's formulas, which do not give
the 4.0 values.

Through the shared front end (`benchmarks/engines.R`), the two engines give
the same values (relative difference at most 6.1e-13) on 450,000 values of
500 proteins × 900 common sequence descriptors, except the D018 indices, and
`NA` in the same places.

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
| | JAR 4.0 | 1 | 2,000 | 1,080 | 58.5 |
| 16 example structures | R | 1 | 16 | 555 | 21.6 |
| | R | 2 | 16 | 555 | 17.8 |
| | R | 4 | 16 | 555 | 13.6 |
| | JAR 4.0 (one Java start per file) | | 16 | 556 | 23.5 |

Serial R is about twice as fast as the JAR on these sequence descriptors
(modifier `NO`); with the modifier `ES`, which dominates the JAR's time, the R
engine is 20 times faster (`ARCHITECTURE.md`). On structures the cost is
dominated by the accessible surface (about 1 s for 100 residues). Starting
workers costs about 1.2 s (each loads the package), so the gain from workers
grows with the size of the request. A cluster can be reused across calls with
`cluster =`.

The JAR engine through the shared front end, with workers, and the effect of
the Java garbage collector are measured in `ARCHITECTURE.md` (section 3).

## 5. Two engines as plugins of one wrapper

Summary of `ARCHITECTURE.md`:

- An engine is an S3 object with four methods (prepare, run a chunk, number of
  chunks, provenance). The JAR plugin is 53 lines and reuses `dev`'s plan,
  workspace, Java launch and output verification unchanged; its values are
  identical to `pdc_run()`'s. Dispatch costs less than measurement noise.
- The JAR gets parallel workers from the shared front end (`dev`'s planned
  C09). They gain little today because a JAR run already keeps about three
  cores busy with Java's parallel garbage collector; `-XX:+UseSerialGC` gives
  the same values with a third of the CPU and lets workers scale
  (four workers: 1.8 times faster with the default collector, 2.2 times
  with the serial one, on a 4-core laptop).
- About 420 lines of `dev` and 330 of the branch still do the same jobs twice
  (custom resources, sequence checks, tag parsing, catalogs, project and IDL
  files, project expansion). A staged migration (M1-M8) removes them, keeping
  `dev`'s fail-closed allowlist inside the JAR plugin.
- Risk to manage: the same tag means a corrected value in one engine and the
  4.0 value in the other, so every result and frozen feature set must record
  its engine.

## 6. Decisions for the author

**Confirm the applied corrections**: D016, D017, D018, D026, D027 (sequence
statistics and tables), D032, D033, D034 (chain and secondary-structure
handling), D040 (`SUP`), D044 (`Gc(F)`), D050 (`wCLQ`), D052 (`wRWCO`).

**Decide the open corrections**: D001 (information-content bins), D004 (AC/GR
at chain ends), D005 (KH root), D006 (IB factor), D015 (signed N1/N3), D024
(geometric mean of negative products), D030 (custom ranges past the end),
D036 (`wCO` without sequence separation), D039 (sign of `DA`, `DAnp`), D047
(`lnFD` denominator).

**Constants and formulas** where the help and the JAR disagree: D042 (kw),
D045 (kel and the radius), D046 (kLJ), D043 (W(F) gate on residue i), D051
(local contacts), D049 (the intended formulas of `DGpack`, `DGHBd`, `ln(kf)`,
and therefore `DGscr` and `DGfold`).

**Package structure**: approve merging with the two-engine layout (M1) and the
order of the migration steps M2-M8 in `ARCHITECTURE.md`, in particular one
public entry point (`pdc_calculate()`) with `pdc_run()` folded into it (M6),
and the Java option `-XX:+UseSerialGC` for the JAR engine (M7), which changes
`dev`'s fixed Java command.

**Could not be reproduced without the source** (decompiling the JAR was not
permitted in this work, so it was probed as a black box):

- D038: accessible areas of folded proteins are 7-12 % larger in the JAR than
  a numerical surface with the same radii (isolated atoms and residues agree
  exactly). Everything built on areas agrees only approximately.
- D048: `wDHBd` counts more buried backbone atoms than the help's rule gives.
- D049: the 4.0 values of `DGpack`, `ln(kf)`, `DGscr`, `DGfold`.
- D053: the JAR weights `Ap`, `NumAtoms`, `Psi`, `Phi` (and `TopDist` in
  `wR2`) are refused.
- D001 ties: a value exactly on a bin edge can fall in the other bin.

If the source code of 4.0 can be consulted, D038, D048, D049 and D053 are the
first candidates; each is a small, well-delimited question.

## 7. Tests

| File | Content | Needs the JAR |
|---|---|---|
| `test-core-engines.R` | the front end with a test engine (order, shape, `NA`), both engines through one interface, JAR values = `pdc_run()`, JAR = R engine on uncorrected tags, JAR with workers = serial, custom resources, refusals, one kurtosis warning | partly |
| `test-core-project.R` | project building, both dialects, template, IDL, JAR runs of written files, weighted 3D round trip | partly |
| `test-r-engine.R` | parsing, modifiers, invariants, standard S and K, means, corrections, custom resources, FASTA, parallel = serial | no |
| `test-r-engine-parity.R` | sequence indices, custom properties, groups and settings against the JAR | yes |
| `test-r-structure.R` | PDB reading, chains (D032, D033), secondary structure (D034), torsions; JAR comparison on nine structures | partly (example data) |
| `test-r-surface.R` | radii, isolated residues (exact), `DAnp` of all 20 residue types, `INT`/`SUP`/`wSp`, `W(F)`, `Gw(F)`, `DGw` | no |
| `test-r-energy.R` | `HBd`, `DGel`, `DGLJ`, `DGtor`, `lnFD` exact, chain B = chain A, `Gc(F)`, `wDHBd`, functions | no |
| `test-r-contacts.R` | every contact index and weight, corrections D036/D050/D052 | no |
| `test-jar-*.R` | `dev`'s tests of the JAR wrapper, unchanged | partly |

Full suite (`bash .local/suite.sh`, JAR required): 29 files, 208 blocks, 6,067
expectations passed, none failed or skipped. `R CMD check`: one NOTE about the
License field, inherited from `dev` (tests inside the check: 6,046 passed, 2
skipped where the JAR or the example data are needed).
