# Open points between the engines and the ProtDCal documentation

**Purpose.** Working list of the points that still need a confirmation of the ProtDCal author. It is not user documentation. When a point is settled, the R engine is adjusted if needed, the entry moves to the user page [docs/tables/legacy.Rmd](tables/legacy.Rmd) ("Moving from the legacy engine") under the same identifier, the affected descriptor page is updated, and the entry is deleted here. Every settled point is already on that page; identifiers are stable keys, also used in code comments, tests and benchmarks.

**Engines.** The R engine (`pdc_engine_r()`) applies the behaviour described under "R engine" below. The legacy engine (`pdc_engine_jar()`) runs ProtDCal 4.5 (JAR SHA-256 `ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c`; 4.0 gives bit-identical values) and never changes its values.

**Evidence.** `[E]` tests/testthat/test-r-engine.R and the other test-r-*.R files (values read from the JAR), `[S]` test-r-structure.R, test-r-surface.R, test-r-contacts.R, `[P]` test-jar-native-parameters.R, `[R]` test-jar-native-run.R, `[D]` the decompiled 4.5 source (kept outside the repository), recomputed in benchmarks/jar-source-repro.R.

## Summary

No points are open. Every difference found so far has been settled by the ProtDCal author and is described on [docs/tables/legacy.Rmd](tables/legacy.Rmd) under its identifier; the last one, D023 (custom properties named like built-in or TAE indices are refused with an error in both engines), was settled on 2026-12-24. New points are added here until they are settled.
