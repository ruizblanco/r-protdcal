# ProtDCal implementation status

**Purpose:** compact, maintained entry point for resuming development. The authoritative checkpoint definitions and design are in [R_PACKAGE_IMPLEMENTATION_PLAN.md](R_PACKAGE_IMPLEMENTATION_PLAN.md#11-stepwise-checkpoint-roadmap); test coverage details are in [TESTING.md](TESTING.md); the observed engine behavior is in [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md). Update this file at every checkpoint, replacing stale status rather than accumulating session transcripts.

## Current position

- **Current checkpoint:** C03 — safe typed plan and isolated workspace. **Not started.** C01 and C02 are complete for the sequence-only scope (see below).
- **Latest code checkpoint:** the commit that introduced [tests/testthat/test-native-parameters.R](tests/testthat/test-native-parameters.R) (C02), on `dev`. Recheck Git status and remote history at the start of each session.
- **Overall stage:** initial R package, limited configuration readers and output parsing exist; native Java runs are still **test-only**. There is no public production calculation runner or inference replay.
- **Execution safety:** residue-property weighting of 3D topographic indices is forbidden. Unverified 3D topographic syntax currently fails closed; exposing verified unweighted forms remains a required deliverable.

## Checkpoint dashboard

| ID | Status | Summary / evidence |
|---|---|---|
| C00 | Partial | Isolated Windows R/Java environment, package skeleton, preliminary parsers, engine diagnostics, and native smoke tests exist. Licensing, cross-platform verification and parser parity remain open. |
| C01 | Done (sequence-only, one JAR, Windows) | Output layout/headers/order, numeric and sentinel tokens, resource lookup, locale behavior, input handling, and the failure catalogue are pinned by 25 native contract tests ([NATIVE_CONTRACT.md](NATIVE_CONTRACT.md)). Key result: **exit status and the success banner carry no information**; the runner must reconcile headers, identifiers and rows. Gaps carried to C02/C03/C07 are listed in that document. |
| C02 | Done (sequence-only, one JAR, Windows) | For IDL runs of sequence tags only `decimalNumbers`, `geometricMeanOption` and `armonicMeanOption` matter; projects ignore `parameter.cfg`. Modifier parameters and bin counts live in the tags. Modifier formulas, bin rule, custom resources and short-protein failures are recorded in [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) sections 7-8, with replay requirements and blockers. |
| C03 | Next | Implement a validated typed execution plan and isolated workspace. Requirements are in NATIVE_CONTRACT.md §6 and §8. |
| C04 | Pending | Implement minimal safe, single-process sequence execution for both modes. |
| C05 | Pending | Complete sequence indices, modification operators, applicable groups/invariants and customization. |
| C06 | Pending | Freeze/replay exact inference features with full context. |
| C07 | Pending | Independently characterize all unit-contact/unweighted 3D forms and safety. |
| C08 | Pending | Expose all verified unweighted 3D functionality. |
| C09 | Pending | Add deterministic batch/parallel execution and benchmarking. |
| C10 | Pending | Scientific, cross-platform, documentation and licensing release gates. |
| C11 | Pending | Assess PPI, HPC and other extended capabilities after core parity. |

## Exact next action: C03

1. Recheck `dev`, the working tree and remote history; read [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) §6-§8 and the C03 row of the roadmap.
2. Design a typed plan object: validated sequences, ordered index-first tags, precision and zero policies, resources, engine and Java fingerprints, time limit. Keep it internal; the public runner is C04.
3. Generate (never copy user text into) the FASTA, IDL or project, `parameter.cfg`, `PropertyIndices.idx` and `groups.gdm` in a fresh private workspace with a fresh output directory, and clean up on success, error and interrupt.
4. Revalidate everything immediately before launch. Refuse 3D or weighted requests, engine-undefined indices, malformed modifiers or bin counts, duplicate ids, and the replay blockers in §8. Reject silent-drop combinations such as `Mw_NO_ALA_Ar`.
5. Add adversarial and failure-injection tests: hung engine, missing JAR, changed fingerprint, stale output, and proof that no forbidden configuration reaches Java.
6. Run the entire suite with native integration **required**, run `R CMD check`, update this status, [TESTING.md](TESTING.md) and NATIVE_CONTRACT.md if evidence changed, commit/push to `dev`, then ask whether to continue or stop.

## Last verified test baseline

At the C02 checkpoint: **110 test blocks, 4,444 passing assertions, 0 failures, 0 warnings, 0 skips**, with the local ProtDCal JAR and Conda Java enabled and native integration **required**. New in C02: 13 blocks / 175 assertions in `test-native-parameters.R` and 1 block in `test-engine.R`. The 73,416 semantic tag combinations remain grouped into assertions and are **not** 73,416 native runs. The full suite takes about 3 minutes (measured while the package check ran alongside) when run as six parallel parts.

`R CMD check --no-manual` (built and run from a scratch directory inside the Conda environment): **0 errors, 0 warnings, 1 NOTE** — the pre-existing `License stub is invalid DCF` NOTE.

## Changes made to package behavior in C02

- `pdc_doctor(timeout = )` is in milliseconds as documented; the Java probe previously treated the value as seconds.
- `read_pdc_project()` maps options field 2 to the geometric and field 3 to the harmonic mean setting, as the engine does. Validation results are unchanged because both accept the same values.
- Test helpers now have a real 120-second limit per engine run.

## Open blockers and evidence boundaries

- **Silent engine failures (new):** the tested JAR exits 0 with a success banner on every failure mode, can drop or rewrite requested columns (an undefined index overwrites its neighbour's modifier), can omit cells or whole short proteins, aborts a run at the first invalid record, repeats the first record's numbers for duplicate ids, and leaves stale results in a reused output directory. A runner must satisfy NATIVE_CONTRACT.md §6; the semantic parser alone grants no execution approval and still accepts engine-undefined indices such as `Vm`.
- **3D safety and completeness:** exact unit-contact syntax and independent correctness for each topographic index remain unverified. Keep weighted 3D topographic requests forbidden and unknown forms fail-closed; do not treat all `w`-prefixed IDs as inherently weighted. Boolean `datasetType` values read FASTA in this JAR; their PDB meaning is unresolved.
- **Inference:** replay needs tags, `parameter.cfg` values, exact resource files and engine fingerprint together (NATIVE_CONTRACT.md §8). `KH<m>` on proteins shorter than m differs between project and IDL and must be refused. Rounding at bin edges in `MI`/`SI`/`TI` is unresolved. The 3D parameters are not visible in tags (C07).
- **Engine hang (new):** a negative bin count makes the engine loop forever, so a runner needs an enforced time limit.
- **Modifiers not yet exposed:** the tag parser accepts only `NO` and `ES`; `AC<k>`, `GR<k>`, `KH<m>` and `IB` were verified for positive values and are to be exposed in C05.
- **Observed, not universal:** one tested v4.0 JAR logged `Vm`, `Anp`, `At` as undefined and omitted eleven `Gw(U)`/FASTA-group outputs; group/invariant restrictions were also observed on a small fixture. These are fingerprint- and fixture-scoped observations.
- **Platform:** all contract evidence is Windows/OpenJDK 8. Identifier byte handling and multi-file ordering on Linux/macOS are unverified.
- **Distribution:** the paper states GNU GPL while the repository has MIT terms; verify the exact JAR/source and third-party rights before bundling or distributing. The local engine and article are ignored, not packaged.
- **Environment:** the Windows Conda R runtime requires its R DLL directories in `PATH` (see the resume handoff); keep build/check scratch inside the Conda environment, not within the source tree.

## Maintenance rule

After every major checkpoint: update the dashboard and exact next action, replace the baseline with measured test blocks/assertions/failures/warnings/skips and native-test scope, update `TESTING.md` if coverage changed, list new blockers and the relevant code commit, and keep the roadmap's IDs stable. Commit/push tracked project changes to `dev` only. If stopping, refresh the ignored local handoff. This interface cannot auto-resume after five minutes without a new message.
