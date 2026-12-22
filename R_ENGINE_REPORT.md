# ProtDCal in R: report on the native engine

Branch `feature/native-r-engine` (not merged). This report is for the author of
ProtDCal, to review before merging into `dev`. It says what was built, how it
compares with ProtDCal 4.0 (the JAR), and which decisions are still open.
Details of every difference are in `ENGINE_DISCREPANCIES.md` (D-numbers);
the plan, checkpoints and findings log are in `R_ENGINE_PLAN.md`.

> **Revision in progress (R10-R12, 2026-12-22).** The legacy mode described
> below has been removed: the R engine always applies the confirmed
> corrections, and the values of ProtDCal 4.0 come from the JAR wrapper,
> maintained as the legacy engine. This report is rewritten at the end of R12.

## 1. What was built

A pure-R implementation of the ProtDCal descriptor engine. It needs no Java;
the package imports only base R packages (`stats`, `utils`, `parallel`).
The GUI is out of scope.

| Part | Files | Content |
|---|---|---|
| Sequence engine | `R/engine-calculate.R`, `engine-indices.R`, `engine-operators.R`, `engine-groups.R`, `engine-data.R` | 15 property indices, 146 TAE indices, `Gw(U)`, `Gs(U)`, `W(U)`, custom properties; modifiers `NO`, `AC`, `GR`, `KH`, `IB`, `ES`; residue, property, custom and structure groups; all invariants of 4.0 |
| Structures | `R/engine-pdb.R`, `engine-structure.R` | PDB reader (first model, first altLoc), chains, HELIX/SHEET/TURN groups, `Phi`, `Psi`, torsion classes `wPhi*`, `wPsi*` |
| Surface | `R/engine-surface.R` | numerical surface with the radii of 4.0, `A`, `DA`, `DAnp`, `INT`, `SUP`, `wSp`, `W(F)`, `Gw(F)`, `Gs(F)`, `DGs`, `DGw` |
| Energies | `R/engine-energy.R` | `HBd`, `wDHBd`, `DGel`, `DGLJ`, `DGtor`, `lnFD`, `Gc(F)`; project functions `DGfold`, `DGwat`, `DGconf`, `DGpack`, `ln(kf)`, `DGscr`, `DGHBd` |
| Contacts | `R/engine-contacts.R` | `wNc`, `wCO`, `wLCO`, `wRWCO`, `wCTP`, `wCLQ`, `wFLC`, `wNLC`, `wR2` with any residue property, TAE or custom property as weight, plus `TopDist` |
| Modes | `R/engine-corrections.R` | `corrected` (default) and `legacy`; a registry of corrections keyed to the D-numbers |
| Projects and IDL | `R/project.R` | `.proj` reading and writing (4.0 format and an annotated dialect), comprehensive template, IDL files |

### Interface

- `pdc_calculate(x, descriptors = NULL, project = NULL, mode = "corrected", corrections = NULL, properties, groups, settings, workers = 1, cluster = NULL)`:
  sequences (named character vector), FASTA or PDB files, directories, or proteins from `pdc_read_pdb()`. Returns a data frame, one row per protein.
- `pdc_corrections(mode, corrections)`: the registry and what a call applies.
- `pdc_catalog_r(type)`: indices, modifiers, groups, invariants, weights.
- `pdc_parse_descriptors()`, `pdc_read_fasta()`, `pdc_read_pdb()`.
- Projects: `pdc_project()`, `pdc_project_template()`, `pdc_project_read()`, `pdc_project_write()`, `pdc_project_descriptors()`, `pdc_project_summary()`; IDL: `pdc_project_to_idl()`, `pdc_idl_read()`, `pdc_idl_write()`.

### Parallel runs

Proteins are split into contiguous chunks of similar total length; each worker
of a PSOCK cluster calculates every descriptor of its chunk in one pass, with a
per-protein cache of shared quantities (distances, areas, hydrogen bonds).
Results are identical to a serial run (tested).

### Creating projects

Two routes, both usable on `dev` as well:

1. **Comprehensive template, then simplify.** `pdc_project_template("my.proj", input = "pdb")`
   writes every available descriptor in the annotated dialect, one item per
   line with its description and a guide at the top; deleting lines removes
   descriptors. `pdc_project_summary()` shows the resulting size.
2. **Programmatic.** `pdc_project(indices, groups, invariants, modifier, weights, functions, properties, custom_groups, settings, input)`
   validates everything at once, then `pdc_project_write(project, path, dialect = "protdcal4")`
   writes a file the JAR runs unchanged (checked against the JAR), or
   `dialect = "annotated"` for a commented file.

Weighted 3D indices are allowed in projects (`weights = list(wNc = c("HP", "EP1"))`);
a project, its file in either dialect and its IDL give identical values in the
R engine (tested), which the JAR does not guarantee (D025, D036, D037).

## 2. Modes and corrections

`mode = "legacy"` reproduces 4.0, errors included, with -9999 for undefined
results. `mode = "corrected"` applies the corrections marked *confirmed*;
*pending* ones keep the 4.0 behaviour in both modes until you decide, and each
can be switched on with `corrections = c(Dxxx = TRUE)`.

| ID | Corrected by default | Status | 4.0 behaviour |
|---|---|---|---|
| D018 | yes | confirmed | GLN and GLU values exchanged in IP, Pa, Pb, Z1, Z2, Z3 |
| D016 | yes | confirmed | Skewness S divides by n(n - 2) instead of (n - 1)(n - 2) |
| D017 | yes | confirmed | Kurtosis K sums squared running totals; depends on the order of residues |
| D027 | yes | confirmed | Sizes in S and K multiplied as 32-bit integers (overflow above 1,292 residues for K) |
| D026 | yes | confirmed | -9999 used both as a value and as the code for an undefined result |
| D032 | yes | confirmed | Structures whose chain is not A: every residue counted twice in PRT, residue and property groups |
| D033 | yes | confirmed | Structures with a blank chain identifier lose their secondary structure (HEX, SHT, TRN empty) |
| D034 | yes | confirmed | A residue listed in several HELIX, SHEET or TURN records counts several times in its group |
| D040 | yes | confirmed | SUP<p> holds the internal residues (the same set as INT<p>) |
| D044 | yes | confirmed | Gc(F) is not calculated (projects refuse it, IDL prints 0) |
| D050 | yes | confirmed | wCLQ divides by the weights of connected pairs only (unweighted index 0 or 1) |
| D052 | yes | confirmed | wRWCO is not calculated (sums 0, other invariants -9999) |
| D001 | no | pending | Information content uses k + 1 bins (the maximum gets its own bin) |
| D004 | no | pending | AC and GR keep the unmodified value of residues without a neighbour at distance k |
| D005 | no | pending | KH: each segment contributes product^(1/(2L)) instead of the square root of the product |
| D006 | no | pending | IB: factor (N - 1)/2 instead of N - 1 |
| D015 | no | pending | N1 and N3 sum signed values instead of absolute values |
| D024 | no | pending | Geometric mean of a negative product: signed root instead of undefined |
| D030 | no | pending | A custom range that ends after the last residue is ignored instead of truncated |
| D039 | no | pending | DA and DAnp are A - A(unfolded); the help describes A(unfolded) - A |
| D047 | no | pending | lnFD divides by N - 1 - x; the help gives N - x |
| D036 | no | pending | wCO ignores the sequence separation of the contact order |

Constants and rules recovered from the JAR where it differs from the help
(kw 0.295857, kel 7.607573 with the radius of gyration, kLJ 63.9809, knp
0.078953, k_conf RT 2.47815, W(F) gate, local contacts from separation 2) are
used in both modes; they are listed for your decision in section 5.

## 3. Agreement with ProtDCal 4.0 (legacy mode)

`benchmarks/parity-r-engine.R` compares legacy mode with the JAR value by value:
8 random sequences of 31-333 residues (every non-TAE sequence index, 10 TAE
indices, all six modifiers, whole-protein, property and residue groups, every
invariant) and 6 example structures (1UBQ, 1CSP, 1SHG, 1N88, 1BNI_A and the
doubled chain 2CI2; every structure index, weights `None`, `HP`, `Mw`,
`TopDist`, secondary-structure and surface groups). Values and a per-index
summary are written to `.local/parity/`.

**Result: 172,152 values; 98.90 % exact (relative difference ≤ 1e-9), 99.07 % within 1 %.**

| Agreement | Indices |
|---|---|
| exact everywhere | the property indices `Mw`, `ECI`, `ISA`, `Pa`, `Pt`, `Xi`, `Z1`-`Z3`, `Ap`, `Gs(U)`; every contact index (`wNc`, `wCO`, `wLCO`, `wCTP`, `wCLQ`, `wFLC`, `wNLC`, `wR2`) with every weight; the torsion classes `wPhi*`, `wPsi*`; `Gw(F)` |
| exact except named cases (≥ 99.5 %) | `HP`, `DHf`, `IP`, `Pb`, `L1-9`, TAE indices: S, K, CV, DE of residue groups whose values are all equal, where the JAR's variance is rounding noise (about 1e-16) and its S and K are meaningless numbers while R reports them as undefined; `IB` on short groups (D006/D007/D029) |
| exact except known gaps (90-99 %) | `Gw(U)`, `W(U)` (IB with `Gw(U)`, information-content ties D001); `DGel`, `DGLJ`, `DGtor`, `lnFD`, `Phi`, `Psi`, `HBd` (exact on `PRT` and secondary-structure groups; differ on `INT` groups through the areas, D038; variance of `Phi` on the doubled chain 2CI2; in 1BNI_A one hydrogen-bond half is attributed to a neighbouring residue, totals equal) |
| follow the areas (D038) | `W(F)`, `wSp`, `DGw` (86-94 % exact: residues near the surface threshold), `A`, `DA`, `DAnp`, `Gs(F)`, `DGs` (approximate, typically 7-12 % for `A`) |
| not reproduced by design | `wRWCO` (D052: 4.0 gives 0 or −9999; legacy gives −9999), `wDHBd` (D048) |

The functions are compared in `tests/testthat/test-r-energy.R` (D049):
`DGconf` exact, `DGwat` approximate, the other functions not reproduced.


## 4. Performance

`benchmarks/r-engine.R`, Windows 11, 8 logical cores, R 4.4.3 from the Conda
environment; wall-clock seconds of one run (JAR: OpenJDK of the same
environment, IDL mode).

| Input | Engine | Workers | Proteins | Descriptors | Seconds |
|---|---|---|---|---|---|
| 2,000 random sequences (median 250 residues) | R corrected | 1 | 2,000 | 1,080 | 29.9 |
| | R corrected | 2 | 2,000 | 1,080 | 20.9 |
| | R corrected | 4 | 2,000 | 1,080 | 16.1 |
| | R legacy | 1 | 2,000 | 1,080 | 33.7 |
| | JAR 4.0 | (its own threads) | 2,000 | 1,080 | 63.9 |
| 16 example structures | R corrected | 1 | 16 | 555 | 21.8 |
| | R corrected | 2 | 16 | 555 | 17.8 |
| | R corrected | 4 | 16 | 555 | 13.7 |
| | JAR 4.0 (one JVM start per file) | | 16 | 556 | 23.7 |

Serial R is about twice as fast as the JAR on sequences; legacy is slower than
corrected because the 4.0 kurtosis needs the Java hashtable visiting order. On
structures the cost is dominated by the accessible surface (about 1 s for 100
residues). Starting workers costs about 1.2 s (each loads the package); with
16 structures of very different sizes the gain from 4 workers is therefore
limited, while large sets scale better. A cluster can be reused across calls
with `cluster =`.

A defect found while benchmarking was fixed: the worker functions were
closures that sent all proteins with every task (4 workers were slower than
1); they now carry only their chunk.


## 5. Decisions for the author

**Confirm the default corrections** (applied in corrected mode): D016, D017,
D018, D026, D027 (sequence statistics and tables), D032, D033, D034 (chain and
secondary-structure handling), D040 (`SUP`), D044 (`Gc(F)`), D050 (`wCLQ`),
D052 (`wRWCO`).

**Decide the pending corrections** (opt-in today): D001 (information-content
bins), D004 (AC/GR at chain ends), D005 (KH root), D006 (IB factor), D015
(signed N1/N3), D024 (geometric mean of negative products), D030 (custom
ranges past the end), D036 (`wCO` without sequence separation), D039 (sign of
`DA`, `DAnp`), D047 (`lnFD` denominator).

**Constants and formulas** where the help and the JAR disagree: D042 (kw),
D045 (kel and the radius), D046 (kLJ), D043 (W(F) gate on residue i), D051
(local contacts), D049 (the project functions: intended formulas of `DGpack`,
`DGHBd`, `ln(kf)`, and therefore `DGscr` and `DGfold`).

**Could not be reproduced without the source** (decompiling the JAR was not
permitted in this work, so it was probed as a black box):

- D038: accessible areas of folded proteins are 7-12 % larger in the JAR than
  a numerical surface with the same radii (isolated atoms and residues agree
  exactly). Everything built on areas (`A`, `DA`, `DAnp`, `Gs(F)`, `DGs`,
  `wDHBd`, `DGwat`; `INT`/`SUP`/`wSp` near the threshold) agrees only
  approximately.
- D048: `wDHBd` counts more buried backbone atoms than the help's rule gives.
- D049: `DGpack`, `ln(kf)`, `DGscr`, `DGfold`: legacy mode gives -9999 with a
  warning rather than invented values.
- D053: the JAR weights `Ap`, `NumAtoms`, `Psi`, `Phi` (and `TopDist` in
  `wR2`) are refused.
- Legacy `K` on structure groups: the visiting order of 4.0 is unknown there.
- D001 ties: a value exactly on a bin edge can fall in the other bin (a few
  hundred of about 21,800 information-content cells).

If the source code of 4.0 can be consulted, D038, D048, D049 and D053 are the
first candidates; each is a small, well-delimited question.

## 6. Tests

| File | Content | Needs the JAR |
|---|---|---|
| `test-r-engine.R` | parsing, modifiers, invariants, S/K, hashtable order, means, corrections, custom resources, FASTA, parallel = serial | no (values read from the JAR earlier) |
| `test-r-engine-parity.R` | sequence indices, custom properties/groups/settings against the JAR | yes |
| `test-r-project.R` | project building, both dialects, template, IDL, JAR runs of written files, weighted 3D round trip | partly |
| `test-r-structure.R` | PDB reading, chains (D032, D033), secondary structure (D034), torsions; JAR parity on nine structures | partly (example data) |
| `test-r-surface.R` | radii, isolated residues (exact), `DAnp` of all 20 residue types, `INT`/`SUP`/`wSp`, `W(F)`, `Gw(F)`, `DGw` | no |
| `test-r-energy.R` | `HBd`, `DGel`, `DGLJ`, `DGtor`, `lnFD` exact, doubled chains, `Gc(F)`, `wDHBd`, functions | no |
| `test-r-contacts.R` | every contact index and weight, corrections D036/D050/D052, doubled chains | no |

Full suite (`bash .local/suite.sh`): 28 files, 202 blocks, 6,014 expectations
passed, none failed; `R CMD check`: one NOTE about the License field,
inherited from `dev` (tests inside the check: 6,002 passed, 2 skipped where
the JAR or the example data are needed).

