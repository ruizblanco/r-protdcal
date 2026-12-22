# ProtDCal implementation status

**Purpose:** compact, maintained entry point for resuming development. The authoritative checkpoint definitions and design are in [R_PACKAGE_IMPLEMENTATION_PLAN.md](R_PACKAGE_IMPLEMENTATION_PLAN.md#11-stepwise-checkpoint-roadmap); test coverage details are in [TESTING.md](TESTING.md); the observed engine behavior is in [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md); differences between the engine and its paper or help are in [ENGINE_DISCREPANCIES.md](ENGINE_DISCREPANCIES.md). Update this file at every checkpoint, replacing stale status rather than accumulating session transcripts.

## Current position

- **Current checkpoint:** C05 — sequence and grouping parity. **Not started.** C01 to C04 are complete for the sequence-only scope (see below).
- **Latest code checkpoint:** the commit that introduced [R/jar-run.R](../R/jar-run.R) (C04), on `dev`. Recheck Git status and remote history at the start of each session.
- **Overall stage:** initial R package with a first public runner, `pdc_run()`: sequences only, one process, one characterized JAR, modifiers `NO` and `ES`. There is no inference replay, no 3D support and no batch execution.
- **Execution safety:** residue-property weighting of 3D topographic indices is forbidden. Unverified 3D topographic syntax currently fails closed; exposing verified unweighted forms remains a required deliverable.

## Checkpoint dashboard

| ID | Status | Summary / evidence |
|---|---|---|
| C00 | Partial | Isolated Windows R/Java environment, package skeleton, preliminary parsers, engine diagnostics, and native smoke tests exist. Licensing, cross-platform verification and parser parity remain open. |
| C01 | Done (sequence-only, one JAR, Windows) | Output layout/headers/order, numeric and sentinel tokens, resource lookup, locale behavior, input handling, and the failure catalogue are pinned by 25 native contract tests ([NATIVE_CONTRACT.md](NATIVE_CONTRACT.md)). Key result: **exit status and the success banner carry no information**; the runner must reconcile headers, identifiers and rows. Gaps carried to C02/C03/C07 are listed in that document. |
| C02 | Done (sequence-only, one JAR, Windows) | For IDL runs of sequence tags only `decimalNumbers`, `geometricMeanOption` and `armonicMeanOption` matter; projects ignore `parameter.cfg`. Modifier parameters and bin counts live in the tags. Modifier formulas, bin rule, custom resources and short-protein failures are recorded in [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) sections 7-8, with replay requirements and blockers. |
| C03 | Done (sequence-only, one JAR, Windows; internal API) | Typed plan with an allowlist checked against all 26,496 index/modifier/group/invariant combinations, generated-only workspace, revalidation before launch, enforced limits, cleanup ([NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) section 11). Tampered plans never reach Java in the tests. Bin-edge rule resolved; discrepancy register created. |
| C04 | Done (sequence-only, one JAR, Windows) | `pdc_run()` runs exact tags or a project and returns a table only after full reconciliation; every failure carries the raw run. Tested with single-defect output, real out-of-memory and a really killed engine ([NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) section 12). Two unsafe custom-resource inputs accepted by C03 are now refused (D025, D026). |
| C05 | Next | Complete sequence indices, modification operators, applicable groups/invariants and customization. |
| C06 | Pending | Freeze/replay exact inference features with full context. |
| C07 | Pending | Independently characterize all unit-contact/unweighted 3D forms and safety. |
| C08 | Pending | Expose all verified unweighted 3D functionality. |
| C09 | Pending | Add deterministic batch/parallel execution and benchmarking. |
| C10 | Pending | Scientific, cross-platform, documentation and licensing release gates. |
| C11 | Pending | Assess PPI, HPC and other extended capabilities after core parity. |

## Exact next action: C05

1. Recheck `dev`, the working tree and remote history; read [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) sections 7, 10 and 12 and the C05 row of the roadmap.
2. Establish how `KH<m>` and `IB` treat zero and negative values, by engine runs and class files, before exposing them.
3. Add `AC<k>`, `GR<k>`, `KH<m>` and `IB` to the tag parser, the plan allowlist and `pdc_run()`, in both modes. Refuse `KH<m>` with any protein shorter than m, `IB` with two-residue proteins, and malformed parameters. Extend the exhaustive combination check to the new modifiers.
4. Compare the remaining built-in indices with independent formulas or tables (`Gw(U)`, `Gs(U)`, `W(U)`, `Ap`, `L1-9`, `DHf`, `Xi`) and test D023 (D024 is pinned in test-r-engine.R).
5. Decide on `X`, `U`, `B` residues and test `groups.gdm` and `PropertyIndices.idx` edge cases, including chains. Track every remaining omission explicitly.
6. Run the entire suite with native integration **required** and `R CMD check`, update the documents, commit/push to `dev`, then ask whether to continue or stop.

## Last verified test baseline

After the third C04 follow-up (`K` warning, validity of `S` and `K`, GLN/GLU table check): **157 test blocks, 5,691 passing assertions, 0 failures, 0 warnings, 0 skips**, with the local ProtDCal JAR and Conda Java enabled and native integration **required**. New in C04: `test-jar-run.R` (8 blocks / 352 assertions, no engine needed), `test-jar-native-run.R` (8 / 59) and `test-jar-moments.R` (5 / 95, no engine needed). The 73,416 semantic tag combinations remain grouped into assertions and are **not** 73,416 native runs.

`R CMD check --no-manual` (built and run from a scratch directory inside the Conda environment, native tests included): **0 errors, 0 warnings, 1 NOTE** — the pre-existing `License stub is invalid DCF` NOTE. Inside the check one test is skipped, because `environment.yml` is not part of the package. Test files run in parallel (`Config/testthat/parallel`).

## Changes made to package behavior in C04

- New exported function `pdc_run()` with help page, result class `protdcal_result` and its print method.
- Custom property names starting with a lowercase `w` and the property value -9999 are refused.
- Every verified result with a `K` column comes with one warning of class `protdcal_kurtosis_warning`; values are unchanged.
- The strict reader and the internal plan and workspace functions are otherwise unchanged.

## Open blockers and evidence boundaries

- **Scientific defects in the engine:** the implemented formulas of kurtosis (`K`) and skewness (`S`) are now known exactly (D016, D017), `K` also overflows above 1,292 residues (D027), and GLN/GLU values are exchanged in `IP`, `Pa`, `Pb` and `Z1`-`Z3`, in the paper and help as well; `Pt`, `ECI`, `ISA` are unchecked against their original sources (D018; update 2026-12-22: the author found `ECI` exchanged too and `ISA` correct; `Pt` is still unchecked). The published `S` and `K` are the standard G1 and excess G2; the engine's `S` is still a skewness, its `K` is not a kurtosis. The package reproduces the values and warns at run time about `K` (author decision); whether to change the engine is open.
- **Silent engine failures:** the tested JAR exits 0 with a success banner on every failure mode, can drop or rewrite requested columns (an undefined index overwrites its neighbour's modifier), can omit cells or whole short proteins, aborts a run at the first invalid record, repeats the first record's numbers for duplicate ids, and leaves stale results in a reused output directory. The plan refuses every input known to cause this, and `pdc_run()` checks the output (NATIVE_CONTRACT.md §12). The semantic parser alone grants no execution approval and still accepts engine-undefined indices such as `Vm`.
- **Exploration must be replayable:** projects accept only what IDL can calculate (author decision). For C07: `wCO(None)` is the probable unweighted IDL form; a bare `wCO` tag should crash (D025, bytecode only).
- **3D safety and completeness:** exact unit-contact syntax and independent correctness for each topographic index remain unverified. Keep weighted 3D topographic requests forbidden and unknown forms fail-closed; do not treat all `w`-prefixed IDs as inherently weighted. Boolean `datasetType` values read FASTA in this JAR; their PDB meaning is unresolved.
- **Undefined values:** a calculated result of exactly -9999 cannot be told from an undefined value (D026). `pdc_run()` keeps -9999 by default and converts it to `NA` on request.
- **Runner strictness:** any text on stderr is a refusal; harmless warnings of newer Java versions are untested.
- **Inference:** replay needs tags, `parameter.cfg` values, exact resource files and engine fingerprint together (NATIVE_CONTRACT.md §8). `KH<m>` on proteins shorter than m differs between project and IDL and must be refused. The 3D parameters are not visible in tags (C07).
- **Cleanup limits:** interrupt cleanup is tested with a simulated signal only; a forced kill of R leaves the workspace in its temporary folder.
- **Modifiers not yet exposed:** the tag parser accepts only `NO` and `ES`; `AC<k>`, `GR<k>`, `KH<m>` and `IB` were verified for positive values and are to be exposed in C05.
- **Observed, not universal:** one tested v4.0 JAR logged `Vm`, `Anp`, `At` as undefined and omitted eleven `Gw(U)`/FASTA-group outputs; group/invariant restrictions were also observed on a small fixture. These are fingerprint- and fixture-scoped observations.
- **Platform:** all contract evidence is Windows/OpenJDK 8. Identifier byte handling and multi-file ordering on Linux/macOS are unverified.
- **Distribution:** the paper states GNU GPL while the repository has MIT terms; verify the exact JAR/source and third-party rights before bundling or distributing. The local engine and article are ignored, not packaged.
- **Environment:** the Windows Conda R runtime requires its R DLL directories in `PATH` (see the resume handoff); keep build/check scratch inside the Conda environment, not within the source tree.

## Maintenance rule

After every major checkpoint: update the dashboard and exact next action, replace the baseline with measured test blocks/assertions/failures/warnings/skips and native-test scope, update `TESTING.md` if coverage changed, list new blockers and the relevant code commit, and keep the roadmap's IDs stable. Commit/push tracked project changes to `dev` only. If stopping, refresh the ignored local handoff. This interface cannot auto-resume after five minutes without a new message.
