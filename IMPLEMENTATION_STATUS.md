# ProtDCal implementation status

**Purpose:** compact, maintained entry point for resuming development. The authoritative checkpoint definitions and design are in [R_PACKAGE_IMPLEMENTATION_PLAN.md](R_PACKAGE_IMPLEMENTATION_PLAN.md#11-stepwise-checkpoint-roadmap); test coverage details are in [TESTING.md](TESTING.md); the observed engine behavior is in [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md). Update this file at every checkpoint, replacing stale status rather than accumulating session transcripts.

## Current position

- **Current checkpoint:** C02 — parameter and IDL-context characterization. **Not started.** C01 is complete for the sequence-only scope (see below).
- **Latest code checkpoint:** the commit that introduced [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) (C01), on `dev`. Recheck Git status and remote history at the start of each session.
- **Overall stage:** initial R package, limited configuration readers and output parsing exist; native Java runs are still **test-only**. There is no public production calculation runner or inference replay.
- **Execution safety:** residue-property weighting of 3D topographic indices is forbidden. Unverified 3D topographic syntax currently fails closed; exposing verified unweighted forms remains a required deliverable.

## Checkpoint dashboard

| ID | Status | Summary / evidence |
|---|---|---|
| C00 | Partial | Isolated Windows R/Java environment, package skeleton, preliminary parsers, engine diagnostics, and native smoke tests exist. Licensing, cross-platform verification and parser parity remain open. |
| C01 | Done (sequence-only, one JAR, Windows) | Output layout/headers/order, numeric and sentinel tokens, resource lookup, locale behavior, input handling, and the failure catalogue are pinned by 25 native contract tests ([NATIVE_CONTRACT.md](NATIVE_CONTRACT.md)). Key result: **exit status and the success banner carry no information**; the runner must reconcile headers, identifiers and rows. Gaps carried to C02/C03/C07 are listed in that document. |
| C02 | Next | Determine IDL parameters/resource precedence and replay requirements (see next action). |
| C03 | Pending | Implement a validated typed execution plan and isolated workspace. Requirements are in NATIVE_CONTRACT.md §6. |
| C04 | Pending | Implement minimal safe, single-process sequence execution for both modes. |
| C05 | Pending | Complete sequence indices, modification operators, applicable groups/invariants and customization. |
| C06 | Pending | Freeze/replay exact inference features with full context. |
| C07 | Pending | Independently characterize all unit-contact/unweighted 3D forms and safety. |
| C08 | Pending | Expose all verified unweighted 3D functionality. |
| C09 | Pending | Add deterministic batch/parallel execution and benchmarking. |
| C10 | Pending | Scientific, cross-platform, documentation and licensing release gates. |
| C11 | Pending | Assess PPI, HPC and other extended capabilities after core parity. |

## Exact next action: C02

1. Recheck `dev`, the working tree and remote history; read [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) §2 and §8 and reuse the helpers in [tests/testthat/helper-native.R](tests/testthat/helper-native.R) (`native_workspace`, `native_run_idl`, `native_write_project`, `native_outputs`). Never run a weighted or 3D configuration.
2. Vary **one setting at a time** in the working directory's `parameter.cfg` (`t_cont`, `s_cont`, `n`, `percentArea`, `dHSG`, `k`, `intervals`, `subGraphNumber`, `windexID`, `decimalNumbers`, `geometricMeanOption`, `armonicMeanOption`, `outputOrder`) and compare IDL and project outputs on sequence descriptors; record which keys the IDL path honors, which the project overrides, and which are ignored. Include malformed/missing keys.
3. Establish whether `MI`/`SI`/`TI` suffixes (`MI25`, `MI100`, …) change the binning with independent calculations, and how they relate to `intervals`; determine the meaning of `ES` and of modifier parameters (`k`), and why an undefined-index `NO` tag rewrites an adjacent `ES` column (NATIVE_CONTRACT.md §3). Check custom property/group resources only if they can be done without 3D.
4. Decide, with evidence, what a replayable "inference-ready" IDL context must contain (parameters + resources + fingerprints); mark non-reproducible cases as blockers instead of inferring equivalence from matching labels.
5. Run the entire suite with native integration **required**, run `R CMD check`, update this status, [TESTING.md](TESTING.md) and NATIVE_CONTRACT.md, commit/push to `dev`, then ask whether to continue or stop.

## Last verified test baseline

At the C01 checkpoint: **96 test blocks, 4,268 passing assertions, 0 failures, 0 warnings, 0 skips**, with the local ProtDCal JAR and Conda Java enabled and native integration **required**. New in C01: 25 blocks / 271 assertions in `test-native-contract.R` and 2 blocks in `test-parsers.R`. The 73,416 semantic tag combinations remain grouped into assertions and are **not** 73,416 native runs. The contract tests perform on the order of 90 short real JVM launches in isolated temporary workspaces; the full suite takes about 2.5–3 minutes.

`R CMD check --no-manual` (built and run from a scratch directory inside the Conda environment): **0 errors, 0 warnings, 1 NOTE** — the pre-existing `License stub is invalid DCF` NOTE.

## Changes made to package behavior in C01

- `read_pdc_idl()` / `write_pdc_idl()` reject group-first tags and bare `MI`/`SI`/`TI` (class `protdcal_unsupported_tag_form`): the engine drops the former and renames the latter. `pdc_parse_tag()` / `pdc_validate_idl_tags()` still parse them semantically.
- Configuration readers reject a leading UTF-8 BOM (the engine rejects it in projects and folds it into the first IDL tag).
- Native test helpers moved from `test-native-execution.R` into `tests/testthat/helper-native.R`.

## Open blockers and evidence boundaries

- **Silent engine failures (new):** the tested JAR exits 0 with a success banner on every failure mode, can drop or rewrite requested columns (including ES→NO), aborts a run at the first invalid record, repeats the first record's numbers for duplicate ids, and leaves stale results in a reused output directory. A runner must satisfy NATIVE_CONTRACT.md §6; the semantic parser alone grants no execution approval and still accepts engine-undefined indices such as `Vm`.
- **3D safety and completeness:** exact unit-contact syntax and independent correctness for each topographic index remain unverified. Keep weighted 3D topographic requests forbidden and unknown forms fail-closed; do not treat all `w`-prefixed IDs as inherently weighted. Boolean `datasetType` values read FASTA in this JAR; their PDB meaning is unresolved.
- **Inference:** IDL parameter/configuration/resource precedence beyond "working directory wins" and the meaning of bin suffixes remain unverified (C02); bare IDL tags are not a complete feature contract.
- **Observed, not universal:** one tested v4.0 JAR logged `Vm`, `Anp`, `At` as undefined and omitted eleven `Gw(U)`/FASTA-group outputs; group/invariant restrictions were also observed on a small fixture. These are fingerprint- and fixture-scoped observations.
- **Platform:** all contract evidence is Windows/OpenJDK 8. Identifier byte handling and multi-file ordering on Linux/macOS are unverified.
- **Distribution:** the paper states GNU GPL while the repository has MIT terms; verify the exact JAR/source and third-party rights before bundling or distributing. The local engine and article are ignored, not packaged.
- **Environment:** the Windows Conda R runtime requires its R DLL directories in `PATH` (see the resume handoff); keep build/check scratch inside the Conda environment, not within the source tree.

## Maintenance rule

After every major checkpoint: update the dashboard and exact next action, replace the baseline with measured test blocks/assertions/failures/warnings/skips and native-test scope, update `TESTING.md` if coverage changed, list new blockers and the relevant code commit, and keep the roadmap's IDs stable. Commit/push tracked project changes to `dev` only. If stopping, refresh the ignored local handoff. This interface cannot auto-resume after five minutes without a new message.
