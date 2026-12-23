# Open points between the engines and the ProtDCal documentation

**Purpose.** Working list of the questions that still need a decision of the ProtDCal author. It is not user documentation. When a point is settled, the R engine is adjusted if needed, the entry moves to the user page [docs/tables/legacy.Rmd](tables/legacy.Rmd) ("Moving from the legacy engine") under the same identifier, the affected descriptor page is updated, and the entry is deleted here. Every settled point is already on that page; identifiers are stable keys, also used in code comments, tests and benchmarks.

**Engines.** The R engine (`pdc_engine_r()`) applies the behaviour described under "R engine" below. The legacy engine (`pdc_engine_jar()`) runs ProtDCal 4.5 (JAR SHA-256 `ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c`; 4.0 gives bit-identical values) and never changes its values.

**Evidence.** `[E]` tests/testthat/test-r-engine.R and the other test-r-*.R files (values read from the JAR), `[Q]` test-r-engine-parity.R, `[S]` test-r-structure.R, test-r-surface.R, test-r-contacts.R, `[P]` test-jar-native-parameters.R, `[R]` test-jar-native-run.R, `[A]` benchmarks/residue-parity.R (4.5 residue table), `[D]` the decompiled 4.5 source (kept outside the repository), recomputed in benchmarks/jar-source-repro.R.

## Summary

| ID | Subject | R engine now | Decision needed |
|---|---|---|---|
| D044 | `Gc(F)` | the help's chain-entropy formula | which `Gc(F)` is intended |
| D045 | Normalization of `DGel` | mean of r_i^2, as the JAR | the help's "averaged radius" or the JAR's |
| D051 | Local contacts of `wFLC`, `wNLC` | from a separation of 2, as the JAR | the JAR's 2 or the help's 1 |
| D056 | Amide hydrogen placement | from the C=O direction of the previous residue | adopt the JAR's template placement or keep |
| D053, D059 | Weights `Ap`, `NumAtoms`, `Psi`, `Phi` | refused | their intended meaning, if any |
| D054, D055 | The 4.5 residue table | not returned by the JAR engine | whether the JAR engine should return it |
| D026 | -9999 as a value | an ordinary number; undefined is `NA` | confirm |
| D050 | `wCLQ` denominator | all pairs of contacts (help) | confirm |
| D052 | `wRWCO` | the help's formula | confirm |
| D063 | Topological distance | difference of residue numbers, as the JAR | confirm |
| D021 | `t_cont` and `s_cont` on the help page *wCO* | — | documentation only; suspected |
| D023 | TAE names shadowing custom properties | the package refuses such names | documentation only; suspected |

## Decisions needed

### D044 - `Gc(F)`
- **Help** *Gc(F)*: Gc(F)_i = RT (N − 1) p_i ln p_i, p_i the random-walk probability of the C-alpha of residue i around the N-terminal one (3.8 A steps); 0 for the first residue.
- **JAR:** a project refuses `Gc(F)` ("not defined in this ProtDCal version"); IDL runs print 0.0 for every invariant. The help's formula exists in the source (`FunctionsTools.DGc_formula`) but no index calls it. The index catalogue lists `DGc(F)`, implemented as −5.15456 times the effective length change of each residue: the residue form of `DGconf` (350.9746 for 1UBQ, `DGc(F)_NO_PRT_N1` in IDL). `[S]`, `[D]`
- **R engine:** the help's formula (p ln p = 0 where p underflows).
- **Question:** is the intended `Gc(F)` the help's chain entropy, or the residue `DGconf` that the JAR wires under `DGc(F)`?

### D045 - Normalization of `DGel`
- **Help** *DGel*: −kel / (2 r̄²) Σ_j q_i q_j r_i r_j / r_ij with r̄ "the averaged radius of the protein", pairs closer than 4 A left out.
- **JAR:** r̄² is the mean of r_i² (the squared radius of gyration of the C-alpha atoms, not the squared mean radius); reproduced to 1e-14 on five proteins. `[S]`
- **R engine:** the JAR's normalization; kel is a fitted constant (1).
- **Question:** which normalization is intended. The choice changes `DGel` by a factor per protein, and so `DGpack`, `DGscr`, `DGfold`, `ln(kf)`.

### D051 - Local contacts of `wFLC`, `wNLC`
- **Help:** local contacts are |j − i| ≤ 4 within the spatial cut-off; `wFLC` divides by all weighted contacts.
- **JAR:** local contacts are 2 ≤ |j − i| ≤ 4 within `s_cont`; the denominator of `wFLC` sums the pairs with |j − i| ≥ 2 within `s_cont`. Exact for three proteins, three weights and two parameter sets. `[S]`, `[D]`
- **R engine:** the JAR's rule (constants `contacts/local_min`, `local_max`).
- **Question:** separation 2 (the consecutive residue is always within 3.8 A and carries no information) or 1.

### D056 - Amide hydrogen placement
- **JAR** (`io.utils.StructureRepair`): one amide hydrogen per residue by superposing a template with CDK's Kabsch alignment (prolines included, by a dead test; no numerical effect found); none added to a residue that has one in the file; **none at all** if any residue lacks N, CA, C or O. Reproduces every residue area and `HBd`/`wDHBd` value of six structures together with the corrected surface. `[D]`, `[A]`
- **R engine:** one hydrogen at N + (C − O) of the previous residue (the residue's own C=O for the first), none for proline, file hydrogens left out. Totals differ from the JAR's algorithm with the surface corrected by about 0.5 % (1UBQ 4795 against 4772.52 A^2); `HBd` of 1BNI_A differs in two borderline bonds (the only differences of the parity benchmark outside the documented ones).
- **Question:** adopt the template placement (with or without the all-or-nothing rule for incomplete backbones), or keep the current one. The unfolded areas would have to be estimated again with the new placement (`data-raw/unfolded-areas.R`).

### D053, D059 - Weights `Ap`, `NumAtoms`, `Psi`, `Phi`
- **JAR** (`WeightsFunctions`): pair weights — `NumAtoms` the product of the residues' atom counts, `Psi`/`Phi` a torsion angle of the pair, `Ap` = A(U)_i × Anp(U)_i × (A(U)_j − Anp(U)_j) (apparently a typo for the product of the polar areas; about 1,000 per residue). Per-residue weights (`wR2`, `wDHBd`, `wSp`) are shifted from `NumAtoms` on: `NumAtoms` gives the unfolded area, `DHf` the atom count, `Ap` the `DHf` value, `TopDist` the polar unfolded area, `Psi` and `Phi` give 1. Confirmed on 1UBQ. `[S]`, `[D]`
- **R engine:** refuses `Ap` (as a weight), `NumAtoms`, `Psi`, `Phi`; `TopDist` is the sequence separation for pair weights; every residue, TAE and custom property is accepted.
- **Question:** were these weights meant to exist, and with which meaning? Until then the R engine does not offer them.

### D054, D055 - The 4.5 residue table
- **JAR 4.5:** `<name>_AA.txt` holds the residue values of the indices **without their modifier**, every column labelled `<index>_NO`; in IDL runs consecutive tags of one index share a column. The help describes "all the descriptors for each residue". An IDL with `Gc(F)` throws at `OutputWriterSpecific.printAALine` and the table stops after its header (status 0). NATIVE_CONTRACT.md section 13.
- **Package:** the JAR wrapper checks that the residue table is complete but does not return it; it refuses `Gc(F)`.
- **Question:** should the JAR engine return the residue table (with its limitation documented), and is 4.5 approved as the characterized JAR?

## Corrections awaiting confirmation

The R engine applies these already; a confirmation moves them to the legacy page.

- **D026 - -9999 is both a value and the code for undefined.** The JAR skips a residue whose custom value is −9999 but counts it in the group size, and prints a calculated −9999 like an undefined value. `[R]` The R engine treats −9999 as an ordinary number and uses `NA` for undefined results; the JAR wrapper refuses −9999 as a property value.
- **D050 - `wCLQ` denominator.** The JAR sums the denominator over the connected pairs only, so the unweighted index is 1 for every residue with a triangle (1UBQ: 16 ones) and mixed-sign weights can almost cancel it (1SHG `wCLQ(HP)` 4.6e17). `[S]`, `[D]` The R engine divides by all pairs, as the help (`NA` when that sum is 0).
- **D052 - `wRWCO`.** The JAR stores −9999 for every residue (a `ClassCastException` in `wRWCO.execute`), so its sums are 0 and order statistics −9999. `[S]`, `[D]` The R engine computes the help's formula, Σ_j δ_ij w_ij / N.
- **D063 - Topological distance.** The JAR uses the difference of PDB residue numbers, so missing residues count (1UBQ without residues 30-34: `wNc(TopDist)` 3677; file positions would give 3392) and insertion codes are ignored. `[E]` The R engine follows; between chains it uses the shorter concatenation (D062, settled).

## Documentation points, suspected

- **D021 - `t_cont` and `s_cont`.** Help *Projects* and the tutorial: `t_cont` the sequence separation, `s_cont` the spatial cut-off; help *wCO* states the reverse. Both engines use the first meaning; only the help page needs checking.
- **D023 - Hidden built-in names.** A custom property named like a built-in one is ignored by the JAR without a message `[P]`; that the ~140 TAE names shadow custom properties too is assumed, not tested. The package refuses such names in both engines.
