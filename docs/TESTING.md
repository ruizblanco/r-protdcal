# ProtDCal package test suite

## Current baseline

On the isolated Windows environment (R 4.4.3, the Conda OpenJDK 8 runtime, and the locally supplied ProtDCal 4.5 JAR), the complete suite on `dev` (both engines) last reported:

- **29 files, 223 test blocks**
- **7,352 passing expectations**
- **0 failures, warnings, or skips** (native integration required)
- Native test files run in parts, the others in one batch (`bash .local/suite.sh`)
- With the JAR of the companion package protdcaljar instead of the full distribution (`PROTDCAL_TEST_JAR` unset) the same suite passes; only the test that compares the two layouts is skipped
- R-only installation (no protdcaljar, no Java on the path, `PROTDCAL_TEST_*` unset): all 223 blocks run, 5,343 expectations pass, 0 failures; the 80 blocks that need ProtDCal and Java (the JAR engine and the comparisons of the R engine with it) are skipped
- `R CMD check --no-manual`: Status OK (0 errors, 0 warnings, 0 notes); inside the check 7,324 expectations pass and 2 are skipped (the example structures are not part of the built package)

The count is useful as a regression signal, but coverage is also recorded by dimensions and actual engine runs. The semantic tag matrix checks **73,416 combinations**: 21 documented sequence index IDs × 38 groups × 2 documented tag modifiers × 23 invariants × 2 tag orders. Parsing is chunked into assertions to keep diagnostics manageable.

The real-engine matrix executes 18 sequence indices across all 32 FASTA-compatible groups at N1. Eleven observed `Gw(U)`/group combinations were omitted in the fixture, leaving 565 observed index/group outputs; the reason for omission remains unverified. A second native matrix checks group/invariant output behavior for `Mw`: the tested JAR emits N1/N2/N3 for the 20 residue-type groups and all cataloged invariants for the 11 property groups plus PRT, totalling 336 expected columns.

## Test modules

- `test-jar-catalog-coverage.R`, `test-jar-catalog-matrix.R`: catalog relationships, both tag orders, suffixes, systematic identifier mutations, and the large deterministic semantic cross-product.
- `test-jar-engine-capability.R`: runtime-specific unavailable-ID and FASTA index/group observations, without treating fixture-specific results as universal exclusions.
- `test-jar-native-execution.R`: isolated real Java runs in project and IDL modes; independent numeric examples; pre-launch rejection checks; catalog-wide native matrices.
- `test-jar-native-contract.R` (25 blocks, 271 expectations): the native contract — exit status/banner versus real failures, IDL tag forms and file formats, FASTA defects and discovery, duplicate ids, resource lookup from the working directory, project label order and failure modes, sentinel/`-0`/grouped-digit tokens, locale-independent formatting, stale-output behavior, and the ES→NO rewrite. Each test is pinned to the characterized JAR SHA-256 (ProtDCal 4.5; the tests were written on 4.0 and pass unchanged on 4.5) and fails (when native tests are required) or skips if the JAR differs. See [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md).
- `test-jar-native-parameters.R` (13 blocks, 179 expectations): the parameter and context characterization. One-key-at-a-time `parameter.cfg` changes, positional and malformed parameter files, project overrides, mean zero policies, bin suffixes, all modifiers against independent formulas, malformed tags (including one that makes the engine loop forever, stopped by a 10-second limit), short proteins, exact project-to-IDL replay, and custom properties and groups (including custom properties named like the JAR's own indices, D023). Pinned to the same JAR SHA-256.
- `test-jar-plan.R` (13 blocks, 410 expectations): the execution plan without an engine. Forbidden 3D, weighted, undefined and silently dropped tags; malformed sequences, settings, resources and fingerprints; generated file contents; serialization; tampered plans that must never launch; changed engine, Java or workspace files; cleanup after success, launch error, timeout and simulated interrupt. Uses a dummy engine directory and never starts Java.
- `test-jar-native-plan.R` (4 blocks, 46 expectations): real runs of plans in both modes, including a workspace path with accents, custom resources and byte-identical project/IDL replay; all 26,496 index x modifier x group x invariant combinations (19,623 accepted and returned exactly, 6,873 refused); a really hung engine stopped at its limit; hostile Java environment variables.
- `test-jar-run.R` (10 blocks): the output checks without an engine, and the residue table of ProtDCal 4.5 (missing, cut, short, out of order or ragged tables are refused; the columns must be those of the request; the table is returned with each index once). One complete raw run with a single defect at a time: messages on stderr or in the log, statuses, missing success lines, missing and additional files, missing proteins, columns and cells, cuts at every byte of the last row, renamed or reordered columns, invalid numbers. Also what the JAR engine of `pdc_calculate()` passes to the plan (request, resources, settings, limits, printed numbers), and the single classed warning that accompanies every verified result with `K` columns.
- `test-jar-native-run.R` (8 blocks, 59 expectations): the wrapper's runner in both modes (tags and project) against hand-entered residue values; custom resources; damage to real output; a real out-of-memory failure; an engine really killed while writing; a Java machine that cannot start; and engine evidence for D025 and D026.
- `test-jar-native-formulas.R` (8 blocks, 265 expectations): recovery of the implemented `S` and `K` formulas from the output, the visiting order of residues, and the overflow limit (D016, D017, D027); the property table against AAindex and the z-scales, and the effect of the GLN/GLU exchange on real descriptors (D018); engine values against SI Tables SM-4, SM-6 to SM-9 and SM-11, with the differences listed in [tables/legacy.Rmd](tables/legacy.Rmd), and the bin-edge rule for information content.
- `test-jar-moments.R` (5 blocks, 95 expectations, no engine): whether the published `S` and `K` are a skewness and a kurtosis. Their equality with the standard estimators G1 and G2 (k-statistics and Fisher's g1, g2), invariances, the bounds |G1| <= sqrt(n) and -2(n - 1)/(n - 3) <= G2 <= n, recovery of four known distributions, unbiasedness of G2 for normal samples; and the same checks failing for the engine's `K` (D016, D017).
- `helper-moments.R`: the published and the implemented `S` and `K`.
- `helper-jar-plan.R`: plans on a dummy engine, for tests that never start Java.
- `helper-jar-native.R`: shared real-engine helpers (disposable workspaces, isolated runs, output readers); test-only, not the package API.
- `test-jar-parsers.R` covers requests read from files: the plan refuses the IDL forms the engine drops or renames (group-first tags, bare `MI`/`SI`/`TI`) and every contact index with every weight name of the JAR, and a project read by the shared reader runs on the JAR only within its allowlist.
- `test-jar-engine.R`: JAR manifest parsing, safe Java version probing, path/resource checks, fingerprints, malformed engine fixtures, and optional real installation diagnostics.
- `test-jar-output.R`, `test-jar-output-edge.R`: numeric locale grammar, exact schemas, identifiers, BOM/CRLF, sentinel policy, malformed TSV, and large/edge numeric tokens.
- `test-jar-tags.R`: the JAR wrapper's tag classifier (both tag orders, unknown and ambiguous syntax, 3D tags refused in either order, IDL files classified in order).
- `test-core-environment.R`: validates the tracked Conda environment specification outside package builds.
- `test-core-engines.R`: the shared front end `pdc_calculate()` with a test engine (order of proteins and columns, wrong shapes, non-finite values), both engines through the same interface, JAR values through the front end identical to those of the wrapper's runner, the JAR's printed numbers (`tokens`) in input order, a refusal on a parallel worker raised with its classes, residue values of both engines (in input order, also with workers; the R engine's after the modifier, summing to the protein values), JAR equal to the R engine where no documented difference applies, JAR with workers equal to serial, custom resources and settings, refusals before Java starts, one kurtosis warning per calculation; settings checked once, before any engine works, with the same allowed values for the request, projects and the JAR plan.
- `test-core-features.R`: frozen feature sets (`pdc_freeze()`): exact replay on new proteins with the recorded columns, resources and settings (also with workers, after `saveRDS()`, and with project functions); refusals before any calculation (another engine, other constants, another JAR or other decimals, a request given beside the feature set, damaged feature sets); the warning for another package version; the memory check of runs at once (refusal before any run, warning, engines and machines not checked).
- `test-core-project.R`: projects and IDL files shared by both engines: building, both dialects, template (with the `wCLQ` time note), expansion, round trips, JAR runs of written files.
- `test-r-engine.R` (also property files in every layout and their refusals), `test-r-structure.R`, `test-r-surface.R`, `test-r-energy.R`, `test-r-contacts.R`: the R engine against independent formulas and values read from the JAR; `test-r-engine-parity.R` against the JAR. See [R_ENGINE_REPORT.md](R_ENGINE_REPORT.md).
- `test-r-constants.R`: the constants file `inst/constants/r-engine.yml` (complete, sourced, fitted constants 1 and 0, malformed files refused, edits take effect, provenance recorded).
- `helper-oracle.R`: runs the JAR without the wrapper's allowlist, for the R engine's parity tests only.

Fixtures in `tests/testthat/fixtures/` are small synthetic inputs and output examples. The native integration test stages the engine, manifest dependencies, configuration resources, and FASTA into a disposable temporary workspace; it does not calculate inside or modify the original ProtDCal installation.

## Running tests

Run unit tests in the `protdcal-dev` environment. To require the real engine tests (recommended for local release checkpoints and engine-enabled CI), set:

- `PROTDCAL_TEST_JAR` to the `ProtDCal.jar` path; without it the JAR of the companion package protdcaljar is used, if installed
- `PROTDCAL_TEST_JAVA` to the Java executable path
- `PROTDCAL_TEST_REQUIRED=true`

If either path is not configured, native integration tests are skipped unless the required flag is set, in which case they fail. Do not copy the JAR, papers, or local PDB support data into the package solely to satisfy tests.

## Evidence and limits

The numeric test values use elementary residue properties and are independently calculated in the fixture tests. Successful execution proves only that the tested JAR produced the expected output for those cases. It does not prove the correctness of every ProtDCal formula, all supported JAR versions, every OS, or the scientific validity of descriptors.

The bin-edge rule for `MI`, `SI` and `TI` was read in the class file and is asserted for 11 properties, 15 bin counts and 4 sequences. The kurtosis model reproduces an engine defect; it is not a correct kurtosis, as `test-jar-moments.R` shows. It is asserted for sizes up to 3,000. Modifier formulas are verified for `Mw` (positive values) only.

`processx` timeouts are in seconds; the native helpers stop a run after 120 seconds.

The contract tests deliberately exercise failure modes of the engine itself (invalid FASTA, missing resources, unknown tags) in disposable workspaces; they never use the installation as a working directory and never run 3D or weighted configurations.

Current runtime characterization is build-specific: the local JAR reports Vm, Anp, and At as undefined, omits the listed Gw(U)/FASTA-group combinations, and emits a restricted invariant set for residue-type groups. Those differences from help listings are explicit test expectations, not claims about other ProtDCal releases. Re-characterize after changing the JAR and review its `pdc_doctor()` SHA-256 fingerprints before updating these expectations.
