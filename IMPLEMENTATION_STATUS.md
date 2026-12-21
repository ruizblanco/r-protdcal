# ProtDCal implementation status

**Purpose:** compact, maintained entry point for resuming development. The authoritative checkpoint definitions and design are in [R_PACKAGE_IMPLEMENTATION_PLAN.md](R_PACKAGE_IMPLEMENTATION_PLAN.md#11-stepwise-checkpoint-roadmap); test coverage details are in [TESTING.md](TESTING.md); the observed engine behavior is in [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md); differences between the engine and its paper or help are in [ENGINE_DISCREPANCIES.md](ENGINE_DISCREPANCIES.md). Update this file at every checkpoint, replacing stale status rather than accumulating session transcripts.

## Current position

- **Current checkpoint:** C04 — minimal public sequence-only runner. **Not started.** C01 to C03 are complete for the sequence-only scope (see below).
- **Latest code checkpoint:** the commit that introduced [R/plan.R](R/plan.R) and [R/workspace.R](R/workspace.R) (C03), on `dev`. Recheck Git status and remote history at the start of each session.
- **Overall stage:** initial R package. Validated plans can be run in isolation through **internal** functions; there is no exported calculation runner, no output reconciliation and no inference replay.
- **Execution safety:** residue-property weighting of 3D topographic indices is forbidden. Unverified 3D topographic syntax currently fails closed; exposing verified unweighted forms remains a required deliverable.

## Checkpoint dashboard

| ID | Status | Summary / evidence |
|---|---|---|
| C00 | Partial | Isolated Windows R/Java environment, package skeleton, preliminary parsers, engine diagnostics, and native smoke tests exist. Licensing, cross-platform verification and parser parity remain open. |
| C01 | Done (sequence-only, one JAR, Windows) | Output layout/headers/order, numeric and sentinel tokens, resource lookup, locale behavior, input handling, and the failure catalogue are pinned by 25 native contract tests ([NATIVE_CONTRACT.md](NATIVE_CONTRACT.md)). Key result: **exit status and the success banner carry no information**; the runner must reconcile headers, identifiers and rows. Gaps carried to C02/C03/C07 are listed in that document. |
| C02 | Done (sequence-only, one JAR, Windows) | For IDL runs of sequence tags only `decimalNumbers`, `geometricMeanOption` and `armonicMeanOption` matter; projects ignore `parameter.cfg`. Modifier parameters and bin counts live in the tags. Modifier formulas, bin rule, custom resources and short-protein failures are recorded in [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) sections 7-8, with replay requirements and blockers. |
| C03 | Done (sequence-only, one JAR, Windows; internal API) | Typed plan with an allowlist checked against all 26,496 index/modifier/group/invariant combinations, generated-only workspace, revalidation before launch, enforced limits, cleanup ([NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) section 11). Tampered plans never reach Java in the tests. Bin-edge rule resolved; discrepancy register created. |
| C04 | Next | Implement minimal safe, single-process sequence execution for both modes, with output reconciliation. |
| C05 | Pending | Complete sequence indices, modification operators, applicable groups/invariants and customization. |
| C06 | Pending | Freeze/replay exact inference features with full context. |
| C07 | Pending | Independently characterize all unit-contact/unweighted 3D forms and safety. |
| C08 | Pending | Expose all verified unweighted 3D functionality. |
| C09 | Pending | Add deterministic batch/parallel execution and benchmarking. |
| C10 | Pending | Scientific, cross-platform, documentation and licensing release gates. |
| C11 | Pending | Assess PPI, HPC and other extended capabilities after core parity. |

## Exact next action: C04

1. Recheck `dev`, the working tree and remote history; read [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) §3, §5, §6 and §11 and the C04 row of the roadmap.
2. Export one small function that builds a plan, runs it with the internal `pdc_execute_plan()`, and returns data only after reconciliation: exact header, exact protein ids, complete rows, strict tokens, and no `ERROR` or exception in stderr or the run log.
3. Raise specific errors for partial output with the raw run attached; never return a partial table as complete.
4. Record provenance with the result (engine and Java fingerprints, settings, resources), document the function and its limited scope.
5. Test corrupted output (short rows, missing protein, renamed column, extra files, `ERROR` lines), out-of-memory and an externally killed process, plus independently checked examples in both modes.
6. Run the entire suite with native integration **required**, run `R CMD check`, update this status, [TESTING.md](TESTING.md), [ENGINE_DISCREPANCIES.md](ENGINE_DISCREPANCIES.md) and NATIVE_CONTRACT.md if evidence changed, commit/push to `dev`, then ask whether to continue or stop.

## Last verified test baseline

At the C03 checkpoint: **131 test blocks, 4,940 passing assertions, 0 failures, 0 warnings, 0 skips**, with the local ProtDCal JAR and Conda Java enabled and native integration **required**. New in C03: `test-plan.R` (13 blocks / 409 assertions, no engine needed), `test-native-plan.R` (4 / 46) and `test-native-formulas.R` (4 / 41). The 73,416 semantic tag combinations remain grouped into assertions and are **not** 73,416 native runs. The suite runs as eight parallel parts.

`R CMD check --no-manual` (built and run from a scratch directory inside the Conda environment): **0 errors, 0 warnings, 1 NOTE** — the pre-existing `License stub is invalid DCF` NOTE.

## Changes made to package behavior in C03

- No exported function changed. New internal functions: `pdc_plan()`, `pdc_validate_plan()`, `pdc_execute_plan()` and helpers.
- The Java version probe used by `pdc_doctor()` ignores `JAVA_TOOL_OPTIONS`, `_JAVA_OPTIONS`, `JDK_JAVA_OPTIONS` and `CLASSPATH`.

## Open blockers and evidence boundaries

- **Scientific defects in the engine:** kurtosis (`K`) is miscalculated, skewness (`S`) has a wrong factor, and GLN/GLU values are exchanged for at least three properties, in the paper as well. The package reproduces them; whether to warn users or change the engine is the author's decision. See ENGINE_DISCREPANCIES.md D016-D018.
- **Silent engine failures:** the tested JAR exits 0 with a success banner on every failure mode, can drop or rewrite requested columns (an undefined index overwrites its neighbour's modifier), can omit cells or whole short proteins, aborts a run at the first invalid record, repeats the first record's numbers for duplicate ids, and leaves stale results in a reused output directory. The plan refuses every input known to cause this; checking the output (NATIVE_CONTRACT.md §6) is C04. The semantic parser alone grants no execution approval and still accepts engine-undefined indices such as `Vm`.
- **3D safety and completeness:** exact unit-contact syntax and independent correctness for each topographic index remain unverified. Keep weighted 3D topographic requests forbidden and unknown forms fail-closed; do not treat all `w`-prefixed IDs as inherently weighted. Boolean `datasetType` values read FASTA in this JAR; their PDB meaning is unresolved.
- **Inference:** replay needs tags, `parameter.cfg` values, exact resource files and engine fingerprint together (NATIVE_CONTRACT.md §8). `KH<m>` on proteins shorter than m differs between project and IDL and must be refused. The 3D parameters are not visible in tags (C07).
- **Cleanup limits:** interrupt cleanup is tested with a simulated signal only; a forced kill of R leaves the workspace in its temporary folder.
- **Modifiers not yet exposed:** the tag parser accepts only `NO` and `ES`; `AC<k>`, `GR<k>`, `KH<m>` and `IB` were verified for positive values and are to be exposed in C05.
- **Observed, not universal:** one tested v4.0 JAR logged `Vm`, `Anp`, `At` as undefined and omitted eleven `Gw(U)`/FASTA-group outputs; group/invariant restrictions were also observed on a small fixture. These are fingerprint- and fixture-scoped observations.
- **Platform:** all contract evidence is Windows/OpenJDK 8. Identifier byte handling and multi-file ordering on Linux/macOS are unverified.
- **Distribution:** the paper states GNU GPL while the repository has MIT terms; verify the exact JAR/source and third-party rights before bundling or distributing. The local engine and article are ignored, not packaged.
- **Environment:** the Windows Conda R runtime requires its R DLL directories in `PATH` (see the resume handoff); keep build/check scratch inside the Conda environment, not within the source tree.

## Maintenance rule

After every major checkpoint: update the dashboard and exact next action, replace the baseline with measured test blocks/assertions/failures/warnings/skips and native-test scope, update `TESTING.md` if coverage changed, list new blockers and the relevant code commit, and keep the roadmap's IDs stable. Commit/push tracked project changes to `dev` only. If stopping, refresh the ignored local handoff. This interface cannot auto-resume after five minutes without a new message.
