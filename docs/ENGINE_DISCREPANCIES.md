# Open points between the engines and the ProtDCal documentation

**Purpose.** Working list of the points that still need a confirmation of the ProtDCal author. It is not user documentation. When a point is settled, the R engine is adjusted if needed, the entry moves to the user page [docs/tables/legacy.Rmd](tables/legacy.Rmd) ("Moving from the legacy engine") under the same identifier, the affected descriptor page is updated, and the entry is deleted here. Every settled point is already on that page; identifiers are stable keys, also used in code comments, tests and benchmarks.

**Engines.** The R engine (`pdc_engine_r()`) applies the behaviour described under "R engine" below. The legacy engine (`pdc_engine_jar()`) runs ProtDCal 4.5 (JAR SHA-256 `ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c`; 4.0 gives bit-identical values) and never changes its values.

**Evidence.** `[E]` tests/testthat/test-r-engine.R and the other test-r-*.R files (values read from the JAR), `[S]` test-r-structure.R, test-r-surface.R, test-r-contacts.R, `[P]` test-jar-native-parameters.R, `[R]` test-jar-native-run.R, `[D]` the decompiled 4.5 source (kept outside the repository), recomputed in benchmarks/jar-source-repro.R.

## Summary

| ID | Subject | R engine now | Needed |
|---|---|---|---|
| D026 | -9999 as a value | an ordinary number; undefined is `NA` | confirm |
| D050 | `wCLQ` denominator | all pairs of contacts (help) | confirm |
| D052 | `wRWCO` | the help's formula | confirm |
| D063 | Topological distance | difference of residue numbers, as the JAR | confirm |
| D021 | `t_cont` and `s_cont` on the help page *wCO* | — | documentation only; suspected |
| D023 | TAE names shadowing custom properties | the package refuses such names | documentation only; suspected |

## Corrections awaiting confirmation

The R engine applies these already; a confirmation moves them to the legacy page.

- **D026 - -9999 is both a value and the code for undefined.** The JAR skips a residue whose custom value is −9999 but counts it in the group size, and prints a calculated −9999 like an undefined value. `[R]` The R engine treats −9999 as an ordinary number and uses `NA` for undefined results; the JAR wrapper refuses −9999 as a property value.
- **D050 - `wCLQ` denominator.** The JAR sums the denominator over the connected pairs only, so the unweighted index is 1 for every residue with a triangle (1UBQ: 16 ones) and mixed-sign weights can almost cancel it (1SHG `wCLQ(HP)` 4.6e17). `[S]`, `[D]` The R engine divides by all pairs, as the help (`NA` when that sum is 0).
- **D052 - `wRWCO`.** The JAR stores −9999 for every residue (a `ClassCastException` in `wRWCO.execute`), so its sums are 0 and order statistics −9999. `[S]`, `[D]` The R engine computes the help's formula, Σ_j δ_ij w_ij / N.
- **D063 - Topological distance.** The JAR uses the difference of PDB residue numbers, so missing residues count (1UBQ without residues 30-34: `wNc(TopDist)` 3677; file positions would give 3392) and insertion codes are ignored. `[E]` The R engine follows; between chains it uses the shorter concatenation (D062, settled).

## Documentation points, suspected

- **D021 - `t_cont` and `s_cont`.** Help *Projects* and the tutorial: `t_cont` the sequence separation, `s_cont` the spatial cut-off; help *wCO* states the reverse. Both engines use the first meaning; only the help page needs checking.
- **D023 - Hidden built-in names.** A custom property named like a built-in one is ignored by the JAR without a message `[P]`; that the ~140 TAE names shadow custom properties too is assumed, not tested. The package refuses such names in both engines.
