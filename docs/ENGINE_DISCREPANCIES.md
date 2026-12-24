# Open points between the engines and the ProtDCal documentation

**Purpose.** Working list of the points that still need a confirmation of the ProtDCal author. It is not user documentation. When a point is settled, the R engine is adjusted if needed, the entry moves to the user page [docs/tables/legacy.Rmd](tables/legacy.Rmd) ("Moving from the legacy engine") under the same identifier, the affected descriptor page is updated, and the entry is deleted here. Every settled point is already on that page; identifiers are stable keys, also used in code comments, tests and benchmarks.

**Engines.** The R engine (`pdc_engine_r()`) applies the behaviour described under "R engine" below. The legacy engine (`pdc_engine_jar()`) runs ProtDCal 4.5 (JAR SHA-256 `ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c`; 4.0 gives bit-identical values) and never changes its values.

**Evidence.** `[E]` tests/testthat/test-r-engine.R and the other test-r-*.R files (values read from the JAR), `[S]` test-r-structure.R, test-r-surface.R, test-r-contacts.R, `[P]` test-jar-native-parameters.R, `[R]` test-jar-native-run.R, `[D]` the decompiled 4.5 source (kept outside the repository), recomputed in benchmarks/jar-source-repro.R.

## Summary

| ID | Subject | R engine now | Needed |
|---|---|---|---|
| D023 | Custom properties named like built-in or TAE indices | the package stops with an error naming the property | choose: error (now) or a warning |

## Decision needed

- **D023 - Custom properties with built-in names.** ProtDCal 4.5 neither refuses nor reports a custom property named like one of its indices. Depending on the index and on the other custom properties in the file, the custom values replace the built-in ones or are ignored: a custom `HP` replaces `HP`, but not when a custom `Fuk` (a TAE index) is defined too, which then replaces `Fuk`; a custom `Mw` is always ignored. `[P]` 104 of the 146 TAE names are valid custom names. Both engines share one check (`pdc_check_custom_properties()`): a custom property whose name is a built-in or TAE index stops the calculation with an error that names it (class `protdcal_invalid_resource`), before anything runs. A warning instead would leave the R engine with two properties under one tag (`HP_NO_PRT_N1`), so the output column could not say which one it holds; the error is kept unless decided otherwise.
