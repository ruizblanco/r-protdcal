# ProtDCal R package: implementation plan

**Navigation:** this document is the authoritative roadmap and design rationale.
[IMPLEMENTATION_STATUS.md](IMPLEMENTATION_STATUS.md) records the current step,
evidence, blockers and next action; [TESTING.md](TESTING.md) records test coverage.
Read the status first, then only the relevant checkpoint and design sections.
Update the status and test evidence at every checkpoint rather than appending
session histories to this plan. The phases in section 9 provide detailed
context; the dependency-ordered checkpoints below define the immediate sequence.

## 1. Objective and decisions

Build an R package, tentatively `protdcal`, that orchestrates the existing ProtDCal Java engine rather than reimplementing its scientific calculations. It must support two first-class, interoperable workflows:

1. **Exploration:** construct, validate, estimate and execute combinatorial `.proj` configurations over indices, groups, aggregation operators and eligible modification operators.
2. **Inference:** select an ordered set of exact descriptor tags using `.idl`, with every calculation parameter and external resource frozen into a portable specification. Reproduce the same features on new proteins and reject incompatible configurations or outputs.

Expose all engine-supported sequence indices, all engine-supported **unweighted** 3D indices, all applicable grouping approaches and all invariant aggregation procedures. Support custom groups and residue properties as well as built-in ones. Preserve the Java engine's definitions and numerical behavior; do not silently substitute new descriptor formulas.

**Exploration must be replayable (author decision, 2026-12-21):** IDL is the mode for fast inference, so a `.proj` exploration may contain only descriptors that IDL can calculate. Everything IDL cannot reproduce, including weighted contact indices and property names starting with a lowercase `w`, is excluded from exploration as well.

**Mandatory safety constraint:** the user reports a known defect in applying residue-property weights to 3D topographic indices; that combination must be unavailable through every public execution path. The inspected release notes do not establish its cause or scope, and it has not been reproduced during this review. The restriction remains mandatory regardless of the outcome of future reproduction attempts. The intended initial product also exposes 3D indices without modification-operator weighting, a conservative interpretation of “all 3D indices (without weighting).” This restriction does **not** disable sequence-based modification operators. Section 4 specifies enforcement and the distinction between the two kinds of weighting. No unsafe override or arbitrary raw CLI pass-through is part of the public interface.

Deliver a documented, testable package and an independently reviewable engine-compatibility and scientific-validation record. Initial releases should not claim support for functionality until the actual bundled engine has passed the acceptance tests below.

## 1.1. Stepwise checkpoint roadmap

Checkpoints are intentionally small enough to validate and commit separately.
States live in [IMPLEMENTATION_STATUS.md](IMPLEMENTATION_STATUS.md); the numbers
below identify the planned order, not claims that work is complete. A later
checkpoint may begin earlier if its prerequisites are met; mandatory safety and
the final coverage requirements are never deferred or dropped.

| ID | Checkpoint and dependency | Required deliverable / exit condition |
|---|---|---|
| C00 | Baseline: environment, skeleton and evidence | Installed isolated R/Java toolchain, initial parsers and real-JAR smoke tests. Partial: licensing, platform coverage and parser parity are still unresolved. |
| C01 | Native sequence execution contract; follows C00 | Controlled isolated `.proj` and `.idl` runs establish output IDs/headers/order, numeric and missing tokens, resource lookup, and error/log behavior. Check missing output and misleading exit codes with fixtures. Record fingerprint, observations and unresolved gaps; no public runner yet. |
| C02 | Parameter and IDL-context characterization; follows C01 | Vary IDL settings/resources one at a time: precision, bin suffix vs. configuration, modifiers and custom definitions. Record what can be controlled or mark a replay blocker; do not infer equivalence from matching labels. |
| C03 | Safe typed plan and isolated workspace; follows C01 | Input/spec models, strict revalidation, engine/resource fingerprints, deterministic staging and cleanup, bounded subprocess invocation; adversarial/failure-injection tests prove no forbidden 3D weights or raw unchecked configuration reach Java. |
| C04 | Minimal sequence-only runner; follows C01 and C03 | A deliberately limited public single-process calculation runs both native modes for independently verified FASTA fixtures; validates logs, exit status, exact output schema/IDs and partial failures. Document its limited scope. |
| C05 | Sequence and grouping parity; follows C02–C04 | Inventory and expose all sequence indices, sequence modifiers, groups and applicable aggregation operators, including custom property/group definitions. Resolve or explicitly track engine-specific omissions; no silent loss. Tests cover each supported family and boundary. |
| C06 | Exact feature freeze and replay; follows C02, C04–C05 | Export ordered IDL plus complete versioned parameters/resources/fingerprints, validate engine match and schema on replay, and prove selected project-to-IDL equivalence where supported. Explicitly block non-reproducible cases. |
| C07 | Unweighted 3D characterization; can proceed independently after C01 | For every structural/topographic index determine verified unit-contact syntax, dependencies and 3D grouping/aggregation compatibility; use tiny PDBs, cutoff boundaries and independent calculations. Property-weighted 3D topographic requests remain forbidden; unknown cases remain blocked. |
| C08 | Safe unweighted 3D execution; follows C03–C04 and C07 | Expose all verified unweighted 3D indices and structural/custom groups through both applicable workflows; test pre-launch safety, exact schemas and independent numerical examples. Unresolved required indices remain release blockers. |
| C09 | Performance and batch resilience; follows C04–C06 | Deterministic chunking/merging, bounded resources, failure handling and reproducible benchmarks; serial vs parallel equivalence, including supported 3D when available. |
| C10 | Scientific, cross-platform and release gates; follows C05–C09 | Independent numerical review, model-safe examples, complete docs and support matrix, clean documented package checks and Windows/Linux/macOS evidence. Resolve engine/source and dependency licensing before distribution. |
| C11 | Extended capabilities; follows core parity | Assess PPI, HPC, visualization and RMSD against the native engine, with separate tests and explicit limitations. |

**Checkpoint protocol:** before starting, verify branch/worktree and read the
status's next action; after each checkpoint, run targeted and full tests including
real engine runs where relevant, fix failures, run package checks, record test
blocks/assertions/skips and scope, update status, commit and push to `dev`, then
ask whether to continue or stop. If stopping, refresh the local handoff. The
interface cannot autonomously resume after five minutes of silence.

## 2. Evidence and important caveats

### 2.1 Sources reviewed

- [Original paper](../article/PDC.pdf), Ruiz-Blanco et al., *BMC Bioinformatics* 16:162 (2015), doi:10.1186/s12859-015-0586-0. Its four-stage model is index → optional modification operator → residue group → aggregation (pp. 3–6). Supplementary material documents formulas and group definitions ([supplement](../article/PDC_SI.pdf), tables SM-1–SM-11, pp. 2–16). The [tutorial](../article/PDC_Tutorial.pdf) details project configuration and examples (pp. 19–29).
- The paper supports broad sequence/structure exploration, but its 3D redundancy experiment specifically used hydrophobicity-weighted contacts (p. 8). Because of the reported bug, **do not claim that those weighted results validate this package's unweighted 3D descriptors**. Revalidate relevant results independently.
- The paper reports that cliquishness materially altered scaling with protein length (pp. 11–12). Use this as a benchmark hypothesis, not a current performance guarantee.
- [Project structure and documented IDs](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Help/pages/Projects.html), [example project](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Projects/example_proj.proj), [direct feature selection](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Help/pages/UserDescriptor.html), [example IDL](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Projects/example_idl.idl), [CLI](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Help/pages/CommandLine.html), and [parallel script](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/ProtDCal-parallel.pl).
- [Groups](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Help/pages/groups/topographic.html), [custom groups](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Help/pages/UserGroup.html), [custom properties](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Help/pages/UserProperties.html), [parameter defaults](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/parameter.cfg), and [output layout](../ProtDCal_v4_Cluster/ProtDCal_v4_Cluster/Help/pages/OutputCalculation.html).
- The repository now has an experimental R package skeleton as well as a local, ignored engine distribution and documentation. The paper states Java 7+ and GNU GPL (p. 13); the repository has an [MIT license](../LICENSE). These are not proof that the included engine and all its dependencies may be redistributed under MIT. Resolve separately before release.

### 2.2 Facts that must be established experimentally

> **C01 update:** the sequence-only native contract (exit status, failure modes, tag forms, resource lookup, tokens) is recorded in [NATIVE_CONTRACT.md](NATIVE_CONTRACT.md) and pinned by `tests/testthat/test-jar-native-contract.R`. The items below that remain open are carried forward there.

 The documentation and samples are not a complete machine-readable specification. The engine is a compiled JAR; no matching Java source was located in the distribution. The initial read-only inspection had no R or Java runtime available; a project-isolated R/Java environment has since been used to run sequence-only native fixtures against the local v4.0 JAR. Those tests characterize this build and these fixtures, not all engine behavior or scientific correctness. Use `pdc_doctor()` to record JAR/resource fingerprints and repeat characterization when the JAR changes.

- `t_cont` is the minimum sequence/topological separation and `s_cont` the spatial Cα distance cutoff according to the project documentation and tutorial p. 22. One index help page reverses these labels; resolve the implementation behavior with controlled structures, including boundary values.
- The example project uses `fasta` in `datasetType`; the older documentation describes boolean values. Similarly, the precise boolean/numeric meanings of output order and the actual IDs for several means need engine tests. Preserve supported input dialects without inventing meanings.
- A `.proj` stores calculation settings; an `.idl` is a list of labels, not a complete configuration. Determine exactly which values the IDL path reads from `parameter.cfg`, other working-directory resources and/or tag suffixes, and which options it ignores. In particular, test bin counts such as `TI50`, `SI50`, `MI50`, numerical precision, output order, modification-operator parameters and custom definitions.
- Several topographic indices have a `w` prefix even where the documented contact factor is fixed to one. **Do not remove or reject a 3D index merely because its name begins with `w`.** Establish the exact engine syntax and semantics for selecting the genuine unweighted form of each such index. `None`, the `NO` modification-operator tag, and a unit contact factor refer to different concepts and must not be assumed interchangeable.
- Acknowledged inconsistencies exist across the paper, tutorial, examples and v4 help, e.g. `M`, `Ar`, `V`, and harmonic-mean labels. Treat the shipped example and the actual v4 parser/output as separate evidence, and resolve differences with tests. Do not copy an illustrative index list as an authoritative exhaustive registry.
- **Observed in the tested local v4.0 JAR:** project runs logged `Vm`, `Anp`, and `At` as undefined even though help material lists them. The catalog retains these identifiers with that observed status. The cause and support in other builds/configurations remain to be tested; the semantic parser alone does not grant execution approval.
- **Observed group/invariant boundary in the two-sequence FASTA matrix:** residue-type groups emitted only `N1`, `N2`, and `N3`; property groups and `PRT` emitted all cataloged invariants, with information-theoretic labels using the configured bin suffix (e.g. `MI50`). The package records these as build/fixture-scoped results; it must not imply that every index × group × invariant combination is always supported.
- **Observed FASTA index/group gaps:** `Gw(U)` was missing for `ALA`, `CYS`, `GLY`, `ILE`, `LEU`, `MET`, `PHE`, `PRO`, `VAL`, `ALR`, and `UFR` in the tested matrix. These 11 combinations are cataloged as observations. Their cause, dependence on input and behavior in other builds remain unverified; any execution layer must compare expected and actual output and must not silently drop requested columns.
- Test coverage executes the 18 sequence indices accepted by the tested JAR across FASTA groups at `N1`, the observed group-category/invariant availability matrix for `Mw`, and crosses all 21 documented sequence tags × 38 groups × 2 documented modifier labels × 23 invariants in both tag orders (73,416 semantic combinations). These complementary matrices isolate observed omissions rather than implying universal support.

## 3. Package scope and capability model

Create a versioned registry derived from the exact distributed engine, its documentation, and executed conformance tests. Each entry must carry: canonical engine ID, aliases and case, category, FASTA/PDB eligibility, source of evidence, allowed contact weighting, eligible modification operators, applicable groups and invariants, parameter dependencies, required resources, emitted tag variants and validation status. Preserve native names; do not normalize labels in ways that create collisions.

| Surface | Required coverage | Validation guidance |
|---|---|---|
| 3D thermodynamic indices | All folded-state/structure indices implemented by the engine, unmodified | PDB; e.g. documented `Gc(F)`, `Gw(F)`, `Gs(F)`, `W(F)`, `DGs`, `HBd`, `DGel`, `DGw`, `DGLJ`, `DGtor`; inventory against the engine, not just this illustrative list. |
| 3D topographic indices | Every implemented index in its unit-contact/no-residue-property-weight form, without modification operators | Includes `A`, `DA`, `DAnp`, `Phi`, `Psi` and documented `w`-prefixed families such as `wCO`, `wNc`, `wCLQ`, and `wPhiH`; distinguish the name from selected contact weight. Verify per-index availability of a unit-weight form. |
| Sequence thermodynamics | All implemented unfolded/sequence indices | For example `Gw(U)`, `Gs(U)`, `W(U)`; available for FASTA and, where supported, PDB. |
| Residue properties | All built-ins, available TAE-derived properties and user-defined properties | The paper describes 147 TAE properties; verify which are actually in this distribution and how they are selected and named. They are residue properties, not presumed to require a per-input quantum calculation. |
| Groups | 20 residue-type groups; documented property groups `RTR`, `BSR`, `AHR`, `ALR`, `NPR`, `ARM`, `PLR`, `PCR`, `NCR`, `UCR`, `UFR`; structural groups `SHT`, `HEX`, `TRN`, `RCL`, `INT`, `SUP`; whole protein `PRT`; user-defined ranges, including multiple ranges and chain endpoints | FASTA must reject groups requiring structural annotations; verify exact compatibility and PDB behavior. The bundled `groups.gdm` contains range-group examples, not a complete list of all available grouping approaches. |
| Invariants | All implemented distance/norm, mean, statistical/dispersion and information-theoretic operators | Project docs list `N1 N2 N3`, `Ar P2 P3 M G V`, `CV Q3 S RA MN K Q1 MX DE Q2 I50`, and `SI MI TI`; reconcile ID/meaning discrepancies empirically. Support bins and zero-handling options as engine-defined. |
| Sequence modification operators | None and each of autocorrelation, gravitational, Kier–Hall, Ivanciuc–Balaban, electrotopological state | A project selects one `windexID` globally. If users request several, compile to separate jobs and join by stable keys; verify mappings for the engine. Document parameters such as `K` and subgraph count. |
| Thermo&kinetics functions | Documented models such as `DGfold`, `DGwat`, `DGconf`, `DGpack`, `ln(kf)`, `DGscr`, `DGHBd` | Inventory and evaluate CLI support and their 3D dependencies. Expose eligible unweighted functions when verified; otherwise report explicitly unsupported with a tracked blocker, not silently omit. |

Other native capabilities should be inventoried: residue-level outputs, protein-pair calculations, profile/histogram visualization, descriptor-based distance matrices and structure RMSD. Prioritize descriptor parity first; see phase 7 for secondary features. Do not present an R reimplementation of a GUI-only function as native parity without verification.

## 4. Safety boundary: two distinct weighting mechanisms

1. **Contact/residue-property weights:** the 3D topographic index may select properties such as hydrophobicity as factors in residue contacts. The paper also describes a factor fixed at one and sequence-separation weighting. Expose **only the demonstrably unit-contact/no-property-weight setting** for 3D topographic indices. Do not expose property-, custom-property-, atom-count-, sequence-distance- or other non-unit contact weighting in the initial package. If the engine cannot produce an index with unit weighting, report the gap; do not label another mode “unweighted.”
2. **Modification operators (`Windex`):** separate transformations of residue-level indices before grouping. Permit the available operators for eligible sequence-based indices. For intrinsically 3D indices, compile only the no-operator mode initially. A sequence index evaluated on PDB input remains sequence-derived; classify by index semantics, not merely file format. Structural grouping of sequence indices needs its own tested compatibility rule; don't conflate the group with a contact-weight factor.

**Fail closed at all ingress and egress points:**

- Apply the same semantic validator to R constructors, direct tag strings, imported `.proj` and `.idl`, deserialized specifications, generated jobs, cached artifacts and resume manifests; validate again immediately before launching the engine. File extension, capitalization, aliases, output tag order and whitespace must not bypass validation.
- Parse `w`-prefixed index names and explicit per-index project sections with a registry-backed grammar; reject unknown, ambiguous, malformed, missing, duplicate or unrecognized weight settings rather than guessing. Disallow custom property names as contact weights too. Restrict resource-loading paths so a custom definition cannot shadow a built-in ID or change a weight behind the validator's back.
- For `.idl` imports, do not assume underscores split each tag into exactly four parts. Native names, custom names, suffixes, parentheses and output order can complicate parsing. Use catalog-driven parsing and reject ambiguity; do not infer safety from `NO` alone because it can indicate the separate modification layer. Accept a 3D tag only after resolving and testing its contact-weight form.
- A mixed project with a sequence operator and 3D indices cannot safely use one global operator. Partition it into equivalent safe subprojects and merge with explicit provenance **only when exact equivalence can be proved**; otherwise reject with a clear remediation. Never silently replace a user's requested weight or change the meaning of an imported descriptor. Imported unsafe descriptors must produce a specific error identifying the offending input/tag and the supported alternative.
- No shell command string, precompiled unchecked project, alternate backend, arbitrary Java arguments, PPI mode, parallel worker or restore path may bypass validation. Validate output columns against the approved request before returning data. Include adversarial tests for all paths and for both weighting layers.

## 5. Proposed user-facing API

Names below describe the intended design, not existing functions. Keep the core usable with base R data frames and ordinary paths; add optional integrations only where valuable.

| Function family | Purpose |
|---|---|
| `pdc_engine()` / `pdc_doctor()` | Locate a user-supplied engine installation and Java, inspect compatible versions/resources, report capability and actionable diagnostics. No installation or network download during package load. |
| `pdc_catalog()` | Query indices, operators, group and invariant metadata, accepted syntax, support level, provenance and safety restrictions. |
| `pdc_input()` | Accept FASTA/multi-FASTA, PDB directory/files, and optionally named in-memory sequences by explicitly staging them. Preserve an input ID mapping. |
| `pdc_parameters()` | Named, validated configuration: contact cutoffs, surface threshold, hydrophilic distance, `n`, bins, `K`, subgraph count, decimal precision, mean-zero modes and output order. Distinguish parameters that are irrelevant/unsupported in each mode. |
| `pdc_groups()` / `pdc_properties()` | Create or import validated range groups and residue-property tables. Provide explicit, collision-free namespaces and portable serialization. |
| `pdc_project()` | Declaratively select indices, modification operators, groups, invariants, parameters and resources; validate, estimate descriptor count and create an execution plan. |
| `pdc_features()` | Represent an ordered list of native tags plus a complete frozen context. Import/export `.idl`, parse against the registry, reject duplicates or ambiguous tags, and validate every item. |
| `read_pdc_project()` / `write_pdc_project()` | Import/export supported `.proj` dialects, with semantic round-trip checks and portable path handling. |
| `read_pdc_idl()` / `write_pdc_idl()` | Import/export exact ordered tags; pair with a separate versioned context/manifest because `.idl` alone is not an inference contract. |
| `pdc_plan()` / `pdc_run()` | Dry-run first; execute a validated project or frozen feature set with explicit resources, timeout, worker count, failure policy, retained artifacts and progress reporting. |
| `pdc_freeze()` / `predict()` | Freeze selected exploratory output into a feature specification; calculate precisely those ordered features for new inputs, checking engine and configuration compatibility. `predict()` is an optional S3 convenience, not a trained statistical model. |
| `pdc_results()` | Return protein-level numeric data with an explicit ID column, optional residue-level table if the selected engine mode actually emits it, status/diagnostics and provenance. Preserve exact feature names. |

**Exploration workflow:** build a project from a queryable catalog → preview a bounded expansion and estimate output and memory → execute → inspect missingness/redundancy in training data only → select tags → freeze the feature specification. Avoid implicit all-by-all generation without a count and confirmation/limit.

**Inference workflow:** load a frozen feature spec and matching engine/resources → stage new data → generate IDL and its matching parameter/resources environment → calculate → validate exact descriptor identity and order → return the saved feature schema, including an explicit missing-value policy. Do not fit filters, imputation, normalization, PCA or feature selection on the inference set. Store the trained preprocessing separately or in an optional explicitly fitted preprocessing object. `NA` imputation is never implicit.

## 6. Internal model, configuration and reproducibility

Use a typed intermediate representation independent of native file formatting:

```text
InputSpec + EngineSpec + ResourceBundle
  + (ExplorationSpec | FeatureSpec)
  -> validate -> semantic execution graph -> native .proj / .idl
  -> isolated process jobs -> validated shard outputs -> ordered result
```

The feature identity is a **structured tuple**, not only a label: index ID and intrinsic parameters; contact factor (unit for 3D topography); modification operator and its parameters; group definition/version; invariant and its parameters; input/structure semantics; relevant global options and engine build. Distinct tuples must not collide in a result even if the native output labels do. Detect collisions and either split outputs with explicit namespacing or error; never overwrite a column.

- Record the exact ordered native labels, parsed tuples, format/dialect, engine JAR and dependency hashes, Java vendor/version, package/registry/schema versions, operating system, resource hashes, source input hashes and stable input identifiers. Include all settings from `.proj` and any `parameter.cfg` values actually used by IDL, including precision, output order, contact thresholds, zero handling, bins and modifiers. Record separately the wrapper's missing-value policy and any input preprocessing.
- Keep both the original imported native file and canonical semantic form. Native files may contain absolute dataset paths: rewrite only the staged copy; do not alter user files. Export portable manifests that use logical paths and embedded or separately checksummed custom resources, not machine-specific locations. Validate the entire manifest after loading.
- Provide schema versions, forward-compatibility errors and migrations. An engine fingerprint mismatch should stop inference by default; an explicit compatibility procedure can be added only after verified equivalence. Hashes identify versions; they do not prove numerical correctness.
- A bare `.idl` import is useful for exploration, but it is **not inference-ready** until its full environment is attached and verified. Do not promise that arbitrary project-to-IDL conversion is faithful: compare tags and parameter influence against actual engine outputs. Export a manifest, exact IDL, parameter/resource snapshots and the reference schema; include a small acceptance fixture where licensing permits.
- Default to engine-equivalent precision for compatibility, but expose a documented higher-precision option only if the engine demonstrably supports it. The tutorial states `-1` means no rounding; verify this and store it as part of the model contract. Avoid loss of precision through CSV locale conversion.

## 7. Execution architecture and optimization

### 7.1 Process and workspace isolation

- Prefer a managed Java subprocess such as `processx` over an embedded JVM: cross-platform argument vectors, explicit working directory, streaming stdout/stderr, timeouts, cancellation and exit status; no shell interpolation. Only depend on Perl if the user explicitly selects a tested legacy adapter. The shipped scripts are a reference, not the package's mandatory execution engine.
- Establish a supported JRE matrix experimentally, not simply “Java 7+.” Locate the JAR, manifest classpath/dependency JARs, `parameter.cfg`, `groups.gdm`, `PropertyIndices.idx` and other required assets; confirm which are read relative to the working directory. Probe headless operation and path encodings, including spaces and Windows paths.
- Create a unique, writable workspace per run and per shard, populate it with the verified resources and one intended configuration, and stage inputs without modifying the engine installation. Directories, not necessarily individual files, are passed to several CLI arguments. Use atomic output publication and cleanup on success; offer opt-in retention of logs and temporary artifacts for failures. Never run two workers against shared mutable configuration.
- Parse the engine's tab-separated protein and residue outputs by verified format; preserve headers, numeric special values, IDs and row order. IDL documentation promises a protein output; do not promise an AA output in that mode until verified. Treat a zero exit status as insufficient: check expected files, headers, descriptor set, row IDs, parse diagnostics and logs.

### 7.2 Concurrency, size control and caching

- Split FASTA at record boundaries and PDB at file boundaries, not lines; assign stable internal IDs, retain original full headers, reject duplicates or make an explicit reversible ID policy. Test ordering and identifier semantics against actual engine behavior. Balance by sequence length or empirical timing, not merely record count; keep all records of one protein together.
- Build deterministic chunk manifests. Merge by explicit input IDs and exact expected columns, never by positional concatenation alone. Detect duplicate/missing/unexpected rows or columns and conflicting headers. Reorder only after validating identity. Return per-protein/per-shard success and errors; fail the full inference request by default on missing outputs. Partial exploration is opt-in and visibly marked.
- Limit worker count by configured cores, total RAM and `workers × JVM heap` plus overhead; avoid nested parallelism and bound concurrent processes. Process startup and writing very wide matrices may dominate small jobs: benchmark chunk sizes, no weights vs sequence operators, 3D topographic families including cliquishness, and selected IDL vs combinatorial execution. Don't claim sparse computations or incremental JVM internals that the engine may not implement.
- Preflight the number of requested combinations accounting for index-specific compatibility and global operator partitioning; estimate output bytes, memory and disk usage. Enforce configurable safety limits, give a breakdown and provide a streaming/on-disk mode for large output. Evaluate streaming TSV to chunked columnar storage as an optional backend, after exactness tests.
- Optional cache keys must cover input bytes, engine/dependency/resource hashes, all calculation settings and requested descriptor semantics, including zero and precision modes. Hash-based shard checkpoints with atomic completion markers enable safe resume; reject stale or partial caches. Never share results across different safety policies or engine versions.
- HPC later: define a backend-neutral immutable plan, scheduler adapter, manifests, idempotent jobs, job status and checked gather. The existing split/run/join scripts and SLURM examples are useful references but do not monitor all failures automatically. Avoid embedding site-specific paths or scheduler assumptions.

### 7.3 Protein-pair mode

Investigate the distribution's `ppi` and `ppi_idl` modes as an additional use case, not a substitute for core single-protein completeness. The provided parallel script restricts them to FASTA; verify direct JAR behavior separately. Define pair ID parsing, ordering and directionality, repeated proteins, missing partners, output schema, IDL reproducibility and partitioning. Reuse validated sequence descriptors or invoke native PPI only after equivalence and performance testing; never assume the pair algebra. Apply the same schema and safety gates. Schedule after core parity, not as a prerequisite to make all requested descriptor families available.

## 8. Input and output contracts

- **FASTA:** explicit accepted alphabet and handling of ambiguous/nonstandard residues, gaps, lowercase, empty sequences, line wrapping, duplicate/full headers, long records and encodings. Fail or report unsupported inputs rather than silently dropping characters. Verify whether engine identity is full header or first token. Test empty and single-record batches.
- **PDB:** define accepted extensions and how chains, models, insertion codes, alternate locations, missing atoms/residues, heteroatoms, nonstandard amino acids, explicit hydrogens and incomplete secondary-structure annotations are handled. Do not silently repair, fetch, complete or choose chains/models. Offer explicit preprocessing only with provenance. The paper says structural groups rely on PDB annotations (p. 5); verify behavior of the shipped engine.
- **Results:** preserve exact native labels and use a separate metadata table mapping each to structured semantics. Parse scientific notation and decimal points consistently. Represent invalid or missing values with both raw engine tokens and an explicit status. The docs describe `-9999` as a missing sentinel, but determine whether it can also be a valid numerical result and whether other sentinel/error values occur; make conversion to `NA` deliberate and reversible where ambiguous.
- **Reproducibility:** input order is reconstructed through stable identifiers; missing or duplicate proteins and descriptor columns are errors by default. Validate no silent column-name repair, no unwanted sorting, and identical output schema between serial and parallel runs. Logs may contain sensitive local paths or sequences, so do not transmit data or telemetry by default.

## 9. Development phases and deliverables

### Phase 0 — Baseline and legal gates

1. Inventory files, JAR manifest/classpath and embedded version or notices, package checksums, third-party notices, data files, current `.proj`/`.idl` examples and article/tutorial revisions. Establish whether the engine matches the version studied in the paper. Choose a specific, reproducible engine build and test installation.
2. Resolve rights for the JAR, libraries, paper-derived content and bundled PDB fixtures. The paper states GNU GPL; determine actual GPL version/source availability and compatibility with the proposed R package license and distribution model. A user-provided external installation is the default until reviewed. Do not rely on an undocumented download URL, do not assume that external installation removes all license obligations, and do not bundle artifacts until cleared.
3. Install R and supported Java in a controlled development/CI environment. Establish headless smoke runs on Windows, Linux and macOS where possible; confirm exact files read/written and capture reference logs. Record real supported JRE versions.

**Exit:** legal/distribution decision recorded; executable baseline and environment fingerprint captured; blockers clearly identified.

### Phase 1 — Characterize engine behavior and close ambiguities

1. Create small, attributable FASTA/PDB fixtures from the distribution where permitted, plus synthetic sequences and carefully designed structures. Include records testing contacts on both sides of thresholds and exact boundary cases.
2. Run native `.proj` and `.idl` smoke cases, vary one parameter at a time, and build a machine-readable compatibility matrix: input and output layouts, IDs, options, native tags, group/parameter handling, custom-resource lookup, per-mode AA output, error/exit behavior, and whether `.idl` calculates only requested features internally.
3. Identify the exact no-contact-weight form for **every** topographic index; compare with independent tiny analytic fixtures where feasible. Investigate whether the known defect affects the unit-contact path. If safety cannot be established, mark that particular capability blocked instead of asserting parity.
4. Resolve all conflicting IDs and option mappings by controlled probes. Explicitly document per-index 3D eligibility, property inputs, modification support, invariant behavior, all custom group formats and any unimplemented GUI-only features. For each of the five modification operators, establish which global parameters apply, their valid ranges and defaults, and their native `.proj` and `.idl` representations. Test unit-contact topographic tags with the separate no-operator setting, and record the actual resource/parameter precedence rather than assuming it.

**Exit:** versioned catalog with complete requested-surface inventory; evidence-backed support/blocker status for each item; characterized unweighted safety boundary; repeatable golden fixtures. Any engine defect affecting required unweighted features is a release blocker, not an excuse to omit it.

### Phase 2 — Package skeleton and core parsers

Create `DESCRIPTION`, `NAMESPACE`, `R/`, tests, documentation and CI. Select supported R versions, minimal dependencies, a package license following phase 0, and a consistent public error/condition hierarchy. Implement registry, typed specs, strict parsers and serializers for `.proj`, `.idl`, parameter files, property tables and range groups. Support comments/blank lines only where confirmed by the target parser; provide useful diagnostics and round-trip tests. Add a dry-run planner and estimates. No raw unchecked execution.

**Exit:** round-trip and safety property tests pass against valid, invalid and ambiguous real examples; generated native files are byte- or semantics-validated against the engine dialect.

### Phase 3 — Safe single-process execution

Implement engine discovery, isolated resource staging, Java process execution, diagnostics and output parsing. Enable a small validated subset first, then implement **every sequence index**, all eligible modification operators, every group and invariant applicable to FASTA. Add 3D families in unit/no-weight form and PDB-specific groups. Keep capability listings explicit while parity work is in progress.

**Exit:** all documented and engine-discovered requested indices, groups and invariants have positive conformance tests, including independently checked examples. No residue-weighted 3D topographic configuration can execute through any entry point. Unsupported required items have owners and remain release-blocking.

### Phase 4 — Freeze, selective calculation and inference

Implement exact-tag selection, complete portable manifests and replay. Verify `.proj` exploration → selected output columns → `.idl` replay under an identical frozen context. Test selection of nonadjacent tags, order, modification operators, information-bin suffixes, custom groups/properties and precision. Detect configuration drift, mismatch, missing features and unknown tags.

**Exit:** exact output labels/order and numerical equality to the corresponding project calculation within explicitly specified precision-dependent tolerance; replay identical after save/load and on a second machine with the same verified engine. If native IDL cannot reproduce a feature exactly, flag the blocker and implement a demonstrably equivalent safe execution plan rather than silently returning a different feature.

### Phase 5 — Parallel execution, robustness and performance

Implement deterministic chunking, safe merging, bounded concurrency, failure isolation, timeouts, optional on-disk results, and checkpoints. Measure baseline vs optimized execution, memory, I/O, startup, descriptor count and protein length on documented hardware. Explicitly compare 3D projects with and without cliquishness across several protein lengths while holding the other selections fixed. Make optimization opt-in where it could affect semantics.

**Exit:** serial, chunked and multi-worker results match in values, status, schema and input order; crashes and incomplete shards cannot silently produce complete-looking results; measured speedups are reported with limits.

### Phase 6 — Scientific and usability validation

Build independent examples and numerical checks from formulas in the supplement; include hand-calculable values, empty/singleton groups and extreme cases. Evaluate known edge cases and isolate engine defects. Write vignettes for sequence exploration, unweighted 3D, custom groups/properties, exact inference, parallel runs and PPI when available. Document API, citations, warning conditions and limitations. Add an end-to-end train/test example with all fitted filtering performed inside training folds.

**Exit:** peer review by a domain expert, complete support matrix, reproducible benchmark reports, no unresolved high-severity safety defects, and cross-platform `R CMD check` passing under the documented installation model.

### Phase 7 — Extended functionality and release

After the requested descriptor core is complete, add verified protein-pair workflows, optional HPC scheduler integration, visualization and descriptor-based distances. Assess RMSD and empirical model support; implement only native CLI-accessible operations or carefully specified, separately validated R equivalents. Plan maintenance, issue templates, engine versioning, migration, regression CI and release artifacts. Evaluate CRAN/Bioconductor policies only after licensing, binary availability and offline checks are settled; hosted distribution is not an assumption.

## 10. Repository/package layout

Suggested package root is this repository, with the original engine kept separate from package logic:

```text
DESCRIPTION, NAMESPACE, LICENSE, README.md, NEWS.md
R/                 # API, registry, validation, parsers, runner, results
inst/extdata/      # small cleared fixtures and catalog; not an assumed bundled JAR
tests/testthat/    # unit, safety, integration, numeric and failure tests
vignettes/         # exploration, 3D, custom definitions, inference, performance
tools/             # developer-only catalog generation and reproducible benchmarks
ProtDCal_v4_Cluster/  # upstream engine distribution, subject to licensing review
article/           # source references, subject to redistribution review
```

Do not assume package builds can redistribute the existing engine or article merely because they are in the repository. If necessary, exclude them from package build artifacts after legal review; retain versioned, documented instructions for locating an approved engine.

## 11. Test matrix and release criteria

| Area | Required tests |
|---|---|
| Safety | Every unsafe contact weight, property alias, custom property, mixed project, `w`-prefix/unit-weight distinction, `.idl` ambiguity, all import/export/load/resume/worker/PPI paths; ensure errors occur before Java starts. Verify 3D operator restrictions and sequence operators still work. |
| Catalog completeness | Every engine-supported eligible index, grouping method, invariant and sequence modifier has an executable example or a specifically tracked engine blocker. Test topographic unit mode individually. |
| Config dialect | Native samples; ordering, case, trailing commas, missing sections, invalid sections, duplicate IDs, wrong option types, bad parameter bounds, output ordering, unknown future syntax and round trips. |
| Calculation | Golden Java outputs and independent formula checks; topological vs spatial cutoff probes, group membership, IDL/project equivalence, custom ranges/properties, all bins, both output orders, zero modes, rounding. |
| Input | FASTA wrapping, mixed case, multiple sequences, invalid characters and duplicate IDs; PDB chains/models, alternate locations, insertion codes, missing atoms, structural annotations and malformed files. |
| Output | Delimiters, locale, precision, scientific notation, sentinel and missing values, collision detection, duplicate/missing rows/columns, logs, partial output, nonzero and misleading zero exit statuses. |
| Operational | Windows/macOS/Linux; paths with spaces and non-ASCII; headless Java; unavailable Java/JAR/resources; timeouts; cancellation; concurrent isolation; permission/disk errors; cleanup; cache invalidation; interrupted resume. |
| Determinism | Serial vs chunked vs parallel, batch ordering, fixture order, repeated runs, manifest round trip, separate-machine replay and engine mismatch behavior. |
| ML integrity | Freeze selected features on training data; preserve exact feature order; no test-set feature selection or fitting; missing and extra features fail with clear diagnostics. |

Golden tests prove compatibility with the chosen JAR, **not scientific correctness**. Supplement them with independently calculated examples and domain review. Where numerical precision differs, use documented absolute/relative tolerances justified by the configured output precision; otherwise require exact native text equivalence.

## 12. Risks, dependencies and decisions log

| Risk | Mitigation / release gate |
|---|---|
| Unweighted topographic mode still affected by the reported bug | Reproduce and inspect using independent oracles; escalate to upstream/source fix if needed. No unsupported assurances; affected required capability blocks release. |
| No usable source or uncertain licensing | Resolve with rights holders, locate corresponding source and license notices, pin a legally usable build; external engine as interim approach, subject to review. |
| IDL reads hidden mutable defaults | Isolated resource snapshots, one-factor tests, complete manifest, strict replay checks. If not controllable, do not call the mode inference-ready. |
| Paper/documentation and shipped version disagree | Track provenance and observed behavior per capability; test native engine rather than guessing. |
| Huge combinatorial feature spaces | Estimate before execution, limits, staged calculation, optional on-disk storage, training-only feature selection. |
| Numerical/format drift | Pin engine and resources, record precision, schema and versions, test tolerances and cross-platform reproducibility. |
| Structure input variability | Explicit input contract, warn/fail for unsupported structure features, provenance for all preprocessing. |
| Modification operator semantics are confused with contact weights | Separate typed fields, catalog descriptions, strict validation and cross-product tests. |

## 13. Immediate execution checklist

1. Resolve the engine license and install/select R and a candidate headless Java runtime; fingerprint the JAR and all supporting resources.
2. Verify a simple FASTA project and the supplied IDL separately in isolated working directories; capture emitted headers, resource reads and failures.
3. Construct tiny PDB contact fixtures immediately below, at and above both configured sequence-separation and spatial-distance thresholds. Test `t_cont`/`s_cont`, each `w`-prefixed topographic index with its purported unit contact factor, and deliberately forbidden property weights. Confirm the reported defect's scope with a domain expert and independent calculations; retain the prohibition even if reproduction is inconclusive.
4. Establish whether `.idl` consumes `parameter.cfg`, and vary one setting at a time, including operator parameters and information bins. Reconcile all tag/mean/output-order dialect disagreements.
5. Generate the complete evidence-backed support registry and a coverage dashboard; list unresolved features as blockers rather than omitting them.
6. Implement strict semantic validation and configuration round trips before adding Java execution; then implement and test the two workflows in the phases above.

**Definition of done:** both native configuration use cases work end to end; every available sequence index, every available unweighted 3D index, all eligible group approaches and aggregation operators are exposed and tested; weighted 3D topographic contact configurations are unrepresentable or rejected across all ingress paths; inference faithfully reproduces a frozen feature schema and environment; results are scientifically and operationally validated, with unresolved engine limitations visible.
