# ProtDCal implementation status

**Purpose:** compact, maintained entry point for resuming development. The authoritative checkpoint definitions and design are in [R_PACKAGE_IMPLEMENTATION_PLAN.md](R_PACKAGE_IMPLEMENTATION_PLAN.md#11-stepwise-checkpoint-roadmap); test coverage details are in [TESTING.md](TESTING.md). Update this file at every checkpoint, replacing stale status rather than accumulating session transcripts.

## Current position

- **Current checkpoint:** C01 — characterize the native sequence execution contract. **Not started as a dedicated checkpoint**; some prerequisites already have smoke-test evidence.
- **Latest code checkpoint:** `80544ad` — expanded semantic/native regression coverage, on `dev`, pushed to `origin/dev`. This status document was prepared afterward; recheck Git status and remote history at the start of each session.
- **Overall stage:** initial R package, limited configuration readers and output parsing exist; native Java runs are currently **test-only**. There is no public production calculation runner or inference replay.
- **Execution safety:** residue-property weighting of 3D topographic indices is forbidden. Unverified 3D topographic syntax currently fails closed; exposing verified unweighted forms remains a required deliverable.

## Checkpoint dashboard

| ID | Status | Summary / evidence |
|---|---|---|
| C00 | Partial | Isolated Windows R/Java environment, package skeleton, preliminary parsers, engine diagnostics, and native smoke tests exist. Licensing, cross-platform verification and parser parity remain open. |
| C01 | Next | Establish the sequence execution contract through controlled project/IDL experiments and fixture-backed tests. See next action below. |
| C02 | Pending | Determine IDL parameters/resource precedence and replay requirements. |
| C03 | Pending | Implement a validated typed execution plan and isolated workspace. |
| C04 | Pending | Implement minimal safe, single-process sequence execution for both modes. |
| C05 | Pending | Complete sequence indices, modification operators, applicable groups/invariants and customization. |
| C06 | Pending | Freeze/replay exact inference features with full context. |
| C07 | Pending | Independently characterize all unit-contact/unweighted 3D forms and safety. |
| C08 | Pending | Expose all verified unweighted 3D functionality. |
| C09 | Pending | Add deterministic batch/parallel execution and benchmarking. |
| C10 | Pending | Scientific, cross-platform, documentation and licensing release gates. |
| C11 | Pending | Assess PPI, HPC and other extended capabilities after core parity. |

## Exact next action: C01

1. Recheck `dev`, the working tree, remote history and the current tests; inspect [R/engine.R](R/engine.R), [R/parsers.R](R/parsers.R), [R/output.R](R/output.R) and [tests/testthat/test-native-execution.R](tests/testthat/test-native-execution.R).
2. Add controlled, isolated **sequence-only** project and IDL tests for input identifier handling and expected versus actual output columns/order. Include at least one failure/missing-output scenario and inspect process status, stdout/stderr and generated logs, not exit code alone. Preserve the external installation unchanged. Do not launch weighted 3D topographic configurations.
3. Record observations against the tested JAR fingerprint; distinguish fixture-specific behavior from general engine guarantees. Keep the existing safety restrictions. Do not claim C01 complete until its roadmap exit conditions are evidenced; carry unresolved questions into C02 or an explicit blocker.
4. Run the entire suite with native integration **required**, troubleshoot failures immediately, build/check the package, update this status and [TESTING.md](TESTING.md), commit/push the checkpoint to `dev`, then ask whether to continue or stop.

## Last verified test baseline

At code commit `80544ad`: **69 test blocks, 2,378 passing assertions, 0 failures, 0 warnings, 0 skips**, with the local ProtDCal JAR and Conda Java enabled. The 73,416 semantic tag combinations are grouped into assertions and are **not** 73,416 native runs. Native tests include both project and IDL modes and the fixture-specific sequence/group matrices described in [TESTING.md](TESTING.md).

The preceding `R CMD check --no-manual` had no errors or warnings and one existing **license-stub DCF NOTE**. It preceded restoration of four independent test assertions; the full source test run after that restoration passed. Rerun the package check on the next code checkpoint. No tests were rerun for this documentation-only status update.

## Open blockers and evidence boundaries

- **3D safety and completeness:** exact unit-contact syntax and independent correctness for each topographic index remain unverified. Keep weighted 3D topographic requests forbidden and unknown forms fail-closed; do not treat all `w`-prefixed IDs as inherently weighted.
- **Inference:** IDL parameter/configuration/resource precedence and bin suffix meaning remain unverified; bare IDL tags are not a complete feature contract.
- **Observed, not universal:** one tested v4.0 JAR logged `Vm`, `Anp`, `At` as undefined and omitted eleven `Gw(U)`/FASTA-group outputs; group/invariant restrictions were also observed on a small fixture. These are fingerprint- and fixture-scoped observations, not proof of universal unavailability.
- **Distribution:** the paper states GNU GPL while the repository has MIT terms; verify the exact JAR/source and third-party rights before bundling or distributing. The local engine and article are ignored, not packaged.
- **Environment:** the Windows Conda R runtime previously required its R DLL directories in `PATH`; verify activation. Keep build/check scratch inside the Conda environment, not within the source tree.

## Maintenance rule

After every major checkpoint: update the dashboard and exact next action, replace the baseline with measured test blocks/assertions/failures/warnings/skips and native-test scope, update `TESTING.md` if coverage changed, list new blockers and the relevant code commit, and keep the roadmap's IDs stable. Commit/push tracked project changes to `dev` only. If stopping, refresh the ignored local handoff. This interface cannot auto-resume after five minutes without a new message.
