# ProtDCal in R: report on the R engine and the two-engine package

Branch `feature/native-r-engine` (not merged). This report is for the author of
ProtDCal, to review before merging into `dev`. It says what was built, how the
R engine compares with ProtDCal (the JAR: 4.5 since checkpoint R13, which gives
the same values as 4.0), how the two engines share the package, and which
decisions are still open. Details of every difference are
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
- **JAR engine** (`pdc_engine_jar()`): `dev`'s wrapper of the ProtDCal JAR,
  now 4.5 (section 1.1), kept as the legacy engine for the values of 4.0 and
  4.5, errors included.
  Sequences only, and only descriptors whose JAR output has been characterized.

The R engine's former legacy mode, which imitated the errors of 4.0, was
removed on 2026-12-22 (your decision): the values of 4.0 come from the JAR.

| Part | Files | Content |
|---|---|---|
| Front end | `R/core-calculate.R`, `R/core-request.R`, `R/core-engine.R` | `pdc_calculate()`; request (tags or project, custom resources, settings) validated once; four-method plugin interface; chunks and parallel workers for any engine |
| Shared input and grammar | `R/core-input.R`, `R/core-pdb.R`, `R/core-grammar.R`, `R/core-data.R` | FASTA, sequences, PDB (first model, first altLoc, chains, HELIX/SHEET/TURN); descriptor grammar and catalog; residue tables (GLN/GLU in place) |
| Projects and IDL | `R/core-project.R` | `.proj` reading and writing (4.0 format and an annotated dialect), comprehensive template, expansion, IDL files |
| R engine | `R/r-*.R` | 15 property indices, 146 TAE indices, `Gw(U)`, `Gs(U)`, `W(U)`, custom properties; modifiers `NO`, `AC`, `GR`, `KH`, `IB`, `ES`; residue, property, custom and structure groups; the 23 invariants; torsions, surface (`A`, `DA`, `DAnp`, `INT`, `SUP`, `wSp`, `W(F)`, `Gw(F)`, `Gs(F)`, `DGs`, `DGw`), energies (`HBd`, `wDHBd`, `DGel`, `DGLJ`, `DGtor`, `lnFD`, `Gc(F)`), contact indices with any weight, project functions; corrections registry |
| Constants | `inst/constants/r-engine.yml`, `R/r-constants.R` | every fixed constant of the R engine's indices and functions, with unit and source, read and checked when the package loads; `pdc_constants()` lists them; results record the file's version and SHA-256 |
| JAR engine | `R/jar-*.R` | `dev`'s wrapper (catalog, tags, files, specs, diagnostics, plan, workspace, run, output) and the plugin adapter `R/jar-backend.R` |

### 1.1 ProtDCal 4.5 replaces 4.0 (checkpoint R13)

ProtDCal 4.5 (`ProtDCal_v4.5/`, git-ignored like 4.0) is now the JAR the
package accepts. It was tested before the switch:

- **Same values.** The whole test suite of the JAR wrapper passes unchanged on
  4.5, including the tests that recover the errors D016, D017, D018 and D027
  from the output. The 172,152 values of the parity comparison and the residue
  tables of the R engine are bit-identical in 4.0 and 4.5. None of the errors
  in the register is fixed in 4.5.
- **No measurable speed-up** on the benchmark requests, despite the release
  notes.
- **New: the residue table** `<name>_AA.txt`, written by every command-line
  run. The wrapper now requires it and checks that it has one row per
  residue, in order. It holds the unmodified residue values of each index,
  all labelled `_NO` whatever the modifier (D054), and an IDL with `Gc(F)`
  breaks it with an exception (D055); it is therefore checked but not returned.
- **Residue-level evidence.** The residue table gives the JAR's per-residue
  values for the first time (`benchmarks/residue-parity.R`). On five chain-A
  structures every structure index that is not built on areas agrees with the
  R engine for every residue (sequence indices, torsions, `DGLJ`, `DGtor`,
  `lnFD`, `Gw(F)`, the contact indices except the corrected `wCLQ` and
  `wRWCO`; `DGel` with the JAR's `ECI` column, since the R engine corrects
  its GLN and GLU values, D018); `HBd` differs by two borderline bonds in 1BNI_A. The areas
  differ per residue by up to +173 %, not by a common factor (D038, explained
  in 1.2).
- **The development code you supplied** (`.local/old_java_code`) contains a
  compiled build and the web server's PHP front end, but no Java sources. Run
  as a black box, the development build gives the same 172,152 values as 4.0
  and 4.5, so every error measured here predates 4.0. With your approval the
  build and the 4.5 JAR were decompiled (section 1.2).

### 1.2 Implementation errors read in the source (checkpoint R13)

The development build and the 4.5 JAR were decompiled with CFR 0.152 after
you approved it (non-GUI classes; kept in `.local/decompiled`, git-ignored).
Apart from local variable names the two sources are the same, except for the
runner, tasks, workers, output writers and one line (`checkContact` of the
development build also refuses pairs of different chains). The register
(`ENGINE_DISCREPANCIES.md`) now has a section "Causes in the source code" with
the class and the statement behind 40 entries. The most important results:

- **D038 solved: the areas.** The neighbour list of the surface routine
  (`io.utils.NeighborList`) creates the list of a grid box for the first atom
  that falls into it without adding that atom, so the first atom of every
  9.4 A box occludes nothing. Recomputed in R with this defect, the JAR's
  amide hydrogens (template superposition, D056) and its tessellation, every
  residue area of six structures equals the 4.5 residue table to 6e-13
  (`benchmarks/jar-source-repro.R`); corrected, the totals fall by 6.6-10.4 %.
  Because the boxes are fixed in space, moving a structure changes its areas:
  1UBQ shifted by 5 A gives 5269.889 instead of 5224.161 in the JAR, exactly as
  predicted. All area-based indices and functions are affected.
- **D048 solved: `wDHBd`.** The missed-bond test stops at the first hydrogen
  bond of either kind, so a residue whose N-H bond is found first is never
  tested at its O (and the reverse). Recomputed, `wDHBd` and `HBd` agree for
  every residue; `DGHBd` of 1UBQ (298.737) follows with the energies 2.929 and
  11.715 kJ/mol (0.7 and 2.8 kcal/mol), not the help's 9.21 and 19.05.
- **D049: the formulas of the project functions** are now known (constants
  WF1-WF7 fixed in `IndicesParameters`), with two defects in `DGpack`,
  `DGfold`, `DGscr` (D057): the torsion constant is applied twice and the
  electrostatic term uses r_i^2 instead of r_i r_j.
- **New defects:** D058 (any of `AC`, `GR`, `IB`, `ES` loses a structure with
  two chains in IDL runs, `KH` gives 0; confirmed with a two-chain test
  structure) and D059 (per-residue weights shifted: `TopDist` is the polar
  unfolded area, `NumAtoms` the unfolded area, `Psi`/`Phi` are 1; confirmed
  with `wR2`), which also explains D053.
- **Causes of the known errors**, for example: D016 (`n * (n - 2)` for
  `(n - 1)(n - 2)`), D032 (the reader stores each chain again under a counter
  key `A`, `B`, ...), D033 (blank chains renamed `A`, records not), D040 (the
  IDL group builder overwrites the superficial residues with the internal
  ones under the same name), D041 (the threshold is cut from the group name),
  D008 (the modifier is stored under the previous tag's key when an index is
  refused), D052 (`ClassCastException` caught per residue), D044 (the help's
  `Gc(F)` formula exists but is not called; the catalog's `DGc(F)` is a
  residue `DGconf`), D002/D003 (option order and identical method bodies),
  D026 (denominators count undefined residues).
- **R engine consequences** (not changed in R13): its surface already uses a
  correct neighbour search, i.e. it applies the D038 correction; with the
  JAR's hydrogen placement (D056) it would equal 4.5 with D038 corrected
  exactly, and `HBd` would agree on the four remaining residues. `wDHBd`,
  `DGHBd` and the project functions can now be implemented as 4.0 does them,
  with D048 and D057 corrected. Proposed as the next checkpoint (section 6).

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
| D018 | applied | GLN and GLU values exchanged in IP, Pa, Pb, Z1, Z2, Z3, ECI; Pt of unknown source (R: Levitt LEVM780103) |
| D016 | applied | Skewness S divides by n(n - 2) instead of (n - 1)(n - 2) |
| D017 | applied | Kurtosis K sums squared running totals; depends on the order of residues |
| D027 | applied | Sizes in S and K multiplied as 32-bit integers (overflow above 1,292 residues for K) |
| D026 | applied | -9999 used both as a value and as the code for an undefined result (R: `NA`) |
| D032 | applied | Structures whose chain is not A: every residue counted twice in PRT, residue and property groups |
| D033 | applied | Structures with a blank chain identifier lose their secondary structure |
| D034 | applied | A residue listed in several HELIX, SHEET or TURN records counts several times in its group |
| D040 | applied | IDL runs: SUP<p> holds the internal residues; INT<p> the superficial ones when no residue is internal (project runs correct) |
| D044 | applied | Gc(F) is not calculated |
| D050 | applied | wCLQ divides by the weights of connected pairs only |
| D052 | applied | wRWCO is not calculated |
| D007 | applied | KH<m> gives 0 for proteins shorter than m (IDL); IB loses proteins of one to three residues (R: unmodified value where the operator cannot be applied) |
| D028 | applied | GR leaves x_i undivided when its neighbours sum to exactly 1 |
| D029 | applied | IB counts a zero vicinity sum as 1 (R: unmodified value, 0) |
| D001 | applied | Information content uses k + 1 bins: the maximum gets a bin of its own (R: k bins, the maximum in the last) |
| D003 | applied | Mean option 1 does not print -9999; G of an all-zero group is 0 (R: G, M undefined for empty and all-zero groups, zeros otherwise skipped but counted) |
| D058 | applied | Modifiers lose structures with several chains in IDL runs (R: each chain modified separately) |
| D024 | applied | G takes the sign of the product (R: the sign of the majority of the non-zero values) |
| D030 | applied | A custom range that ends after the last residue is ignored instead of truncated |
| D041 | applied | IDL runs: all INT tags share one group and all SUP tags another, whatever their thresholds (R: each tag its own threshold) |
| D061 | applied | dHSG has no effect: W(F), Gw(F) and DGw always use 9.4 A (R: the distance dHSG) |
| D036 | applied | wCO gives no values in project runs (R: the IDL values; the formula is kept, the separation enters as the weight TopDist) |
| D062 | applied | Contacts between chains are ignored (R: allowed; TopDist the shorter of the two chain orders) |
| D038 | applied | The neighbour list drops the first atom of every grid box: accessible areas 6-10 % too large (R: every neighbour) |
| D048 | applied | wDHBd, DGHBd: the bond search stops at the first bond of either kind (R: every bond; buried below 0.01 A^2, as the JAR) |
| D057 | applied | DGpack, DGfold, DGscr: torsion constant twice, electrostatic term with r_i^2 (R: built from the indices DGtor and DGel) |
| D066 | applied | DA, DAnp: folded residues exceed the unfolded areas (R: maximum exposure of the model residue between its flanking peptide units, separate values at chain ends; also for INT, SUP, wSp, the surface rule of W(F), Gw(F), DGw, and Gs(U), DGs) |
| D067 | applied | Fitted constants (kLJ, kel, ktor, knp, kw, the weights of DGscr and DGfold, the coefficients of ln(kf)) belong to ProtDCal's terms (R: factors 1, intercepts 0 until refitted) |

No correction is open: D039, the last one, is decided (below).

D002 (options field 2 for `G`, field 3 for `M`), D004 (AC and GR keep the
value of residues without a neighbour), D005 (KH: square root of the
geometric mean of each segment), D006 (IB factor (N - 1)/2, the per-residue
form of SM-10), D011 (`Ar` arithmetic, `M` harmonic), D015 (signed `N1`,
`N3`), D035 (torsion classes: irregular is the complement of helix and sheet,
weights over the two residues of the angle), D043 (water indices: fixed 5 %
surface threshold, gate on residue i), D047 (lnFD divides by N - 1 - x, as in
SI Table SM-3), D039 (`DA`, `DAnp` folded minus unfolded, never positive), D060 (I50 of one residue is its value), D064 (the N of proline
is never an unpaired donor) and D065 (`DGHBd` energies 2.929 and 11.715
kJ/mol, Ruiz-Blanco et al. 2014) were decided as
intended: the R engine keeps ProtDCal's behaviour without a switch, and
asking for one is an error that says so. Two general rules decided by the author apply to all
modifiers and residue-level formulas (register, "Rules decided by the
author").

Applied corrections cannot be switched off (`pdc_engine_r(c(D018 = FALSE))` is
an error that points to the JAR engine). The decided corrections are
documented table by table in `docs/tables/` (R Markdown counterparts of the
SI tables, with notes on the legacy engine); SM-4 to SM-11 are written (SM-5 for the project functions), SM-3 for the areas, contacts, `wCO` and the torsion classes, and SM-1 for the water indices and the unpaired hydrogen bonds. A correction left open in future would be switched on with
`pdc_engine_r(corrections = c(Dxxx = TRUE))`; none is open now.

D022 (decided): the R engine calculates every combination of index,
modifier, group and invariant, from tags and from projects, where the JAR
leaves an undocumented list of combinations out. Trivial columns, without
any defined value or with all defined values equal for the proteins
calculated, are removed on request: `pdc_calculate(..., drop_trivial = TRUE)`
or `pdc_trivial_columns()` (also for results of `pdc_run()`).

Rules recovered from the JAR where it differs from the help (kel with the
radius of gyration, k_conf RT 2.47815, W(F) gate, local contacts from
separation 2) are used by the R engine; they are listed for your decision in
section 6. The constants that ProtDCal fitted to experimental data (kw
0.295857, kel 7.607573, kLJ 63.9809, ktor 1.219202, knp 0.078953, the weights
of `DGscr` and `DGfold`, the coefficients of `ln(kf)`; the help has another
fitted set) are not used: the R engine computes their terms differently, so
it sets every fitted factor to 1 and every fitted intercept to 0 until they
are refitted (D067).

All fixed constants of the R engine (energy constants, radii, hydrogen-bond
geometry and energies, torsion classes, water counts and threshold, the
unfolded areas, the weights of the project functions, and ProtDCal's own
unfolded areas for comparison) are set in one file shipped with the package,
`inst/constants/r-engine.yml`, each with its unit and source (help, SI,
ProtDCal source, register entry). `R/r-constants.R` reads it when the
package loads and stops on a malformed file (missing residue, non-finite
value, unknown map key); the code reads the values with `pdc_constant()`.
`pdc_constants()` lists them (fitted constants are marked `factor` or
`intercept` in the column `fitted`), and every result of the R engine
records the file's version and SHA-256 (`attr(result, "engine")$constants`).
Refitted constants are used by editing the file, with no code change
(`test-r-constants.R`). The move changed no value: 66 of 83 descriptor
columns of four structures are bit-identical before and after, and the other
17 changed only through the unfolded areas (D066).

## 3. Agreement with ProtDCal 4.0

`benchmarks/parity-r-engine.R` compares the R engine with the JAR value by
value: 8 random sequences of 31-333 residues (every non-TAE sequence index, 10
TAE indices, all six modifiers, whole-protein, property and residue groups,
every invariant) and 6 example structures (1UBQ, 1CSP, 1SHG, 1N88, 1BNI_A and
the chain-B structure 2CI2; every structure index, weights `None`, `HP`, `Mw`,
`TopDist`, secondary-structure and surface groups). Each value is labelled with
the correction that explains a difference, if any; values and a per-index
summary are written to `.local/parity/`.

**Result: 172,152 values. 74,899 are labelled with an applied correction
(D018 41,848, with `ECI` and `Pt`; D016/D017 15,568; D066 6,084 for `DA`,
`DAnp`, `W(F)`, `Gw(F)`, `wSp`, `Gs(U)`, `DGs` and the `INT` groups; D001
5,608; D032 1,320; D029 1,188; D028 972; D024 429; D038 360 for `A`,
`Gs(F)`; D067 360 for `DGLJ`, `DGtor`, with D018 180 for `DGel` and with
D066 150 for `DGw`; D050 240; D052 240; D048 180 for `wDHBd`; D034 120;
D003 52). D028, D029, D003 and D024 are labelled only where the data trigger
them (`GR` with neighbours summing to exactly 1, `IB` with a zero sum, `G` of
an all-zero group, `G` with the JAR's magnitude and the other sign); 88.9 %
of the D001 values still equal the JAR's (the maximum alone in the last
bin). Of the 97,253 values no correction touches, 99.99 % are exact
(relative difference ≤ 1e-9); the 12 others are `HBd` of 1BNI_A (two
borderline bonds, D056). The D067 values times the JAR's fitted factor give
the JAR's values.** (Rerun on 2026-12-23 after D067 and the revised unfolded
areas of D066; before, 97,517 comparable values, 99.99 % exact, after the
unfolded areas of D066 were extended to every index that uses them; 103,123,
99.82 %, before that. After
D038, D048 and D066 were first decided: 104,113 comparable values, 99.02 % exact. On
2026-12-22 after the revised D024, 104,636 comparable values, 99.02 % exact. After the fourth round of decisions the information-content
values, almost all exact before, are now labelled D001. Before the first
round, with the JAR's columns, `ECI` and `Pt` were exact everywhere and
`DGel` behaved like `DGLJ`.)

| Agreement (values without corrections) | Indices |
|---|---|
| exact everywhere | `Mw`, `ISA`, `Xi`, `Ap`, `Gw(U)`, `W(U)`; every contact index (`wNc`, `wCO`, `wLCO`, `wCTP`, `wFLC`, `wNLC`, `wR2`; `wCLQ` and `wRWCO` are corrected) with every weight; torsion classes `wPhi*`, `wPsi*`; `lnFD`, `Phi`, `Psi` on every group but `INT` (D066); `DGLJ`, `DGtor` times the fitted factor (D067) |
| exact except named cases (≥ 99.7 %) | `HP`, `DHf`, `L1-9`, TAE indices: `CV` and `DE` of groups whose values are all equal (the JAR's variance is rounding noise there), `IB` next to zero values (D029) |
| 99 % | `HBd` (two borderline bonds of 1BNI_A, hydrogen positions, D056) |
| follow the areas (D038) | `A`, `Gs(F)` approximate (typically 7-12 % for `A`) |
| corrected | `DA`, `DAnp`, `INT`, `wSp`, `W(F)`, `Gw(F)`, `DGw`, `Gs(U)`, `DGs` (D066: unfolded areas of maximum exposure, internal ones 1.2-1.8 times the JAR's), `wDHBd` (D048); `DGLJ`, `DGtor`, `DGel`, `DGw` without the fitted factor (D067: the JAR's value divided by it) |

The project functions are compared in `tests/testthat/test-r-energy.R` (D049):
`DGconf` exact; `DGHBd` with the 4.0 energies (D065) but the full bond
search (D048); `DGpack` the full packing term of 4.0 (contacts, torsions,
`DGHBd`) without its scale and defects (D049, D057), contained in `DGscr` and
`DGfold`; `ln(kf)` the help's model. Fitted factors are 1 and intercepts 0
(D067): `DGwat` = Σ δ `DAnp` + Σ`DGw`, `DGscr` = `DGwat` + `DGpack`,
`DGfold` = `DGpack` + `DGconf` + `DGwat`. With these, the area term
dominates (1UBQ: Σ δ `DAnp` −4411 against `DGpack` −72), since it is in A^2
with knp = 1 kJ/(mol A^2); the functions are only meaningful again after a
refit.

Through the shared front end (`benchmarks/engines.R`), the two engines give
the same values (relative difference at most 5.9e-13) on 450,000 values of
500 proteins × 900 common sequence descriptors, except the D018 indices
(`IP`, `Pa`, `Pb`, `Z1`-`Z3`, `ECI`, `Pt`: 68.9 % of their 200,000 values differ)
and `Gs(U)` (D066: the unfolded areas, every value differs), and `NA` in the
same places (rerun 2026-12-23).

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
| | JAR 4.0 (4.5: no measurable change) | 1 | 2,000 | 1,080 | 58.5 |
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

**Decided so far (2026-12-23)**: D001, D002, D003, D004, D005, D006, D007,
D011, D013, D015, D016, D017, D018 (with `ECI` and `Pt`), D022, D024 (sign
of the majority), D027, D028, D029, D030, D032, D033, D034, D035, D036, D040, D041, D043,
D038, D039, D047, D048, D049 (the full `DGpack`), D057, D058, D060, D061, D062, D064, D065, D066, D067,
and the two general rules (register header);
documented in `docs/tables/`.

**Confirm the applied corrections**: D026 (`NA` for undefined), D044
(`Gc(F)`), D050 (`wCLQ`), D052 (`wRWCO`). D032-D034, D040, D041 and D061
(chain, secondary-structure and surface-group handling; `dHSG`) are
confirmed.

**No open correction is left** (D039 decided). D063 (topological distance
from residue numbers, as the JAR) is followed by the R engine.

**Constants and formulas** where the help and the JAR disagree: D045 (the
radius of `DGel`), D051 (local contacts). D049 is decided (`ln(kf)` keeps
the help's model, with its coefficients following D067). The
fitted constants (D042 kw, D045 kel, D046 kLJ, ktor, knp, the weights of
`DGscr` and `DGfold`, the `ln(kf)` coefficients) are decided (D067): 1 for
factors and 0 for intercepts until they are refitted to the R engine's
terms, when the data are at hand. The two published sets (the JAR's, also in
the SI, and the help's, with the opposite sign on `DGconf` + `DGwat`) are
compared in `docs/tables/sm05-functions.Rmd`. Not treated as fitted: the
relative weight 0.256 of the ψ term of `DGtor`, taken from Thukral et al.
(2007) to account for the larger variability of ψ (author, 2026-12-23). Composite descriptors (`DGw`, `DGs`, `DA`,
`DAnp`, the surface groups, the water indices, `DGpack`, `DGwat`, `DGscr`,
`DGfold`, `ln(kf)`) change whenever a parameter of their base descriptors
changes; a refit must treat the base indices first and the functions after
them, or both together (`docs/tables/composites.Rmd`).

**Package structure**: approve merging with the two-engine layout (M1) and the
order of the migration steps M2-M8 in `ARCHITECTURE.md`, in particular one
public entry point (`pdc_calculate()`) with `pdc_run()` folded into it (M6),
and the Java option `-XX:+UseSerialGC` for the JAR engine (M7), which changes
`dev`'s fixed Java command.

**Explained by the source (section 1.2), decisions needed:**

- D056: whether the R engine should adopt the JAR's template hydrogen
  (D038 is decided as a bug; the R engine keeps its correct surface).
- D059: confirm as a bug and decide the intended meaning of the
  per-residue weights `NumAtoms`, `DHf`, `Ap`, `TopDist`, `Psi`, `Phi` and of
  the pair weight `Ap`.
- D044: whether `Gc(F)` is meant to be the help's random-walk index (the
  R engine computes it) or the residue `DGconf` that 4.0 calls `DGc(F)`.

**Still open:** D010. (Why a project gives `wCO` = 0 is found: D036.)

**ProtDCal 4.5**: approve the switch of the JAR engine to 4.5 (4.0 is no
longer accepted by the wrapper), and decide whether the residue table should
carry the modified values and identifying labels (D054) and whether D055
should be fixed in a 4.5.x release.

## 7. Tests

| File | Content | Needs the JAR |
|---|---|---|
| `test-core-engines.R` | the front end with a test engine (order, shape, `NA`), both engines through one interface, JAR values = `pdc_run()`, JAR = R engine on uncorrected tags, JAR with workers = serial, custom resources, refusals, one kurtosis warning | partly |
| `test-core-project.R` | project building, both dialects, template, IDL, JAR runs of written files, weighted 3D round trip | partly |
| `test-r-engine.R` | parsing, modifiers, invariants, standard S and K, means, corrections, custom resources, FASTA, parallel = serial | no |
| `test-r-engine-parity.R` | sequence indices, custom properties, groups and settings against the JAR | yes |
| `test-r-structure.R` | PDB reading, chains (D032, D033), secondary structure (D034), torsions; JAR comparison on nine structures | partly (example data) |
| `test-r-surface.R` | radii, isolated residues (exact), non-polar areas of all 20 residue types, `DA`/`DAnp`/polar difference never positive (D066), file hydrogens, OXT, old element columns, `INT`/`SUP`/`wSp`, `W(F)`, `Gw(F)`, `DGw` | no |
| `test-r-constants.R` | the constants file: complete, sources given, residue codes N and Y kept, fitted constants 1 and 0 (D067), malformed files refused, an edited file changes the values, provenance in the result | no |
| `test-r-energy.R` | `HBd`, `lnFD` exact, `DGel`, `DGLJ`, `DGtor` exact up to the fitted factors (D067), chain B = chain A, `Gc(F)`, `wDHBd`, functions | no |
| `test-r-contacts.R` | every contact index and weight, corrections D036/D050/D052, chains and residue numbers (D062, D063) | no |
| `test-jar-*.R` | `dev`'s tests of the JAR wrapper, unchanged | partly |

Full suite (`bash .local/suite.sh`, JAR engine ProtDCal 4.5 required): 30 files,
227 blocks, 6,397 expectations passed, none failed or skipped (after D067, fitted constants 1 and 0, and the revised unfolded areas of D066, 2026-12-23).
`R CMD check`: one NOTE about the License field, inherited from `dev` (tests inside
the check: 6,376 passed, 2 skipped where the JAR or the example data are needed).
