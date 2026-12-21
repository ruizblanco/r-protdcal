# ProtDCal package test suite

## Current checkpoint

On the isolated Windows environment (R 4.4.3, the Conda OpenJDK 8 runtime, and the locally supplied ProtDCal 4.0 JAR), the complete suite last reported:

- **110 test blocks**
- **4,444 passing expectations**
- **0 failures, warnings, or skips** (native integration required)
- Full run time about 3 minutes (measured while the package check ran alongside) on the test workstation, run as six parallel parts
- `R CMD check --no-manual`: 0 errors, 0 warnings, 1 NOTE (license stub)

The count is useful as a regression signal, but coverage is also recorded by dimensions and actual engine runs. The semantic tag matrix checks **73,416 combinations**: 21 documented sequence index IDs × 38 groups × 2 documented tag modifiers × 23 invariants × 2 tag orders. Parsing is chunked into assertions to keep diagnostics manageable.

The real-engine matrix executes 18 sequence indices across all 32 FASTA-compatible groups at N1. Eleven observed `Gw(U)`/group combinations were omitted in the fixture, leaving 565 observed index/group outputs; the reason for omission remains unverified. A second native matrix checks group/invariant output behavior for `Mw`: the tested JAR emits N1/N2/N3 for the 20 residue-type groups and all cataloged invariants for the 11 property groups plus PRT, totalling 336 expected columns.

## Test modules

- `test-catalog-coverage.R`, `test-catalog-matrix.R`: catalog relationships, both tag orders, suffixes, systematic identifier mutations, and the large deterministic semantic cross-product.
- `test-engine-capability.R`: runtime-specific unavailable-ID and FASTA index/group observations, without treating fixture-specific results as universal exclusions.
- `test-native-execution.R`: isolated real Java runs in project and IDL modes; independent numeric examples; pre-launch rejection checks; catalog-wide native matrices.
- `test-native-contract.R` (25 blocks, 271 expectations): the C01 native contract — exit status/banner versus real failures, IDL tag forms and file formats, FASTA defects and discovery, duplicate ids, resource lookup from the working directory, project label order and failure modes, sentinel/`-0`/grouped-digit tokens, locale-independent formatting, stale-output behavior, and the ES→NO rewrite. Each test is pinned to the characterized JAR SHA-256 and fails (when native tests are required) or skips if the JAR differs. See [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md).
- `test-native-parameters.R` (13 blocks, 175 expectations): the C02 parameter and context characterization. One-key-at-a-time `parameter.cfg` changes, positional and malformed parameter files, project overrides, mean zero policies, bin suffixes, all modifiers against independent formulas, malformed tags (including one that makes the engine loop forever, stopped by a 10-second limit), short proteins, exact project-to-IDL replay, and custom properties and groups. Pinned to the same JAR SHA-256.
- `helper-native.R`: shared real-engine helpers (disposable workspaces, isolated runs, output readers); test-only, not the package API.
- `test-parsers.R` additionally covers the engine-form restrictions for `read_pdc_idl()`/`write_pdc_idl()` and BOM rejection.
- `test-engine.R`: JAR manifest parsing, safe Java version probing, path/resource checks, fingerprints, malformed engine fixtures, and optional real installation diagnostics.
- `test-output.R`, `test-output-edge.R`: numeric locale grammar, exact schemas, identifiers, BOM/CRLF, sentinel policy, malformed TSV, and large/edge numeric tokens.
- `test-parsers.R`, `test-specs.R`, `test-tags.R`, `test-parameters.R`: configuration parsing, semantic validation, parameter boundaries, and safety cases.
- `test-development-environment.R`: validates the tracked Conda environment specification outside package builds.

Fixtures in `tests/testthat/fixtures/` are small synthetic inputs and output examples. The native integration test stages the engine, manifest dependencies, configuration resources, and FASTA into a disposable temporary workspace; it does not calculate inside or modify the original ProtDCal installation.

## Running tests

Run unit tests in the `protdcal-dev` environment. To require the real engine tests (recommended for local release checkpoints and engine-enabled CI), set:

- `PROTDCAL_TEST_JAR` to the external `ProtDCal.jar` path
- `PROTDCAL_TEST_JAVA` to the Java executable path
- `PROTDCAL_TEST_REQUIRED=true`

If either path is not configured, native integration tests are skipped unless the required flag is set, in which case they fail. Do not copy the JAR, papers, or local PDB support data into the package solely to satisfy tests.

## Evidence and limits

The numeric test values use elementary residue properties and are independently calculated in the fixture tests. Successful execution proves only that the tested JAR produced the expected output for those cases. It does not prove the correctness of every ProtDCal formula, all supported JAR versions, every OS, or the scientific validity of descriptors.

Bin-count tests use property values whose bin edges are exact in binary. Values on inexact edges depend on floating-point rounding, and no formula tried reproduced all of them, so those cases are documented as unresolved rather than asserted. Modifier formulas are verified for `Mw` (positive values) only.

`processx` timeouts are in seconds. Before C02 the native helpers passed 120000, which gave no practical limit; they now stop a run after 120 seconds.

The contract tests deliberately exercise failure modes of the engine itself (invalid FASTA, missing resources, unknown tags) in disposable workspaces; they never use the installation as a working directory and never run 3D or weighted configurations.

Current runtime characterization is build-specific: the local JAR reports Vm, Anp, and At as undefined, omits the listed Gw(U)/FASTA-group combinations, and emits a restricted invariant set for residue-type groups. Those differences from help listings are explicit test expectations, not claims about other ProtDCal releases. Re-characterize after changing the JAR and review its `pdc_doctor()` SHA-256 fingerprints before updating these expectations.
