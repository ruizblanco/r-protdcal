# Two engines, one wrapper: architecture and efficiency analysis

Branch `feature/native-r-engine`, checkpoint R12 (2026-12-22). Written for the
maintainers of the package, to decide how the branch joins `dev`.

**Decision being implemented** (user, 2026-12-22): the package maintains two
engines for the long term, the R wrapper of the ProtDCal 4.0 JAR (the legacy
engine, giving the values of 4.0) and the R implementation (the R engine,
correcting the confirmed errors). The file structure should reflect that, and
the efficiency of treating both engines as plugins of the wrapper built on
`dev`, so that the wrapper code is shared, is analysed here. A proof of concept
is in the branch; nothing is merged.

## 1. Summary

- **The plugin design works and costs almost nothing.** Both engines run
  through one front end, `pdc_calculate(x, descriptors | project, engine = )`.
  An engine is an S3 object with four methods; the JAR plugin is 53 lines that
  translate the shared request into a plan of `dev`'s JAR wrapper and run it
  with `dev`'s own code, unchanged. Dispatch costs less than the measurement
  noise (about 0.5 ms per call); the JAR values through the front end are
  identical to `pdc_run()`'s, and its run time is the same.
- **The JAR gains parallel runs for free** (checkpoint C09 of `dev`): the
  front end's chunking and workers apply to any engine. On the test laptop (4
  physical cores) four workers make a large JAR request 1.8 times faster.
  Each JAR run keeps more than three cores busy, mostly with Java's parallel
  garbage collector. With `-XX:+UseSerialGC` a run gives the same values with
  a quarter of the CPU time and four workers reach 2.2 times; the wrapper's
  fixed Java command does not allow the option yet (recommendation R-3).
- **What the JAR's time depends on.** Almost all of it is the `ES` modifier
  (nine times the cost of `NO` for the same number of tags); a request of `NO`
  tags is dominated by the 3 s start of Java, so workers help only large or
  `ES`-heavy requests. On the measured request the R engine is 20 times
  faster than the JAR.
- **Shared code.** About 750 lines are written twice today, once per engine:
  custom resources, sequence checks, tag parsing, catalogs, project and IDL
  files, project expansion and settings. The front end, chunking, parallel
  workers, request validation and result assembly are already shared.
- **Recommendation:** merge the branch with this layout, then remove the
  remaining duplicates in stages (section 6), each a small, separately tested
  change, keeping `dev`'s fail-closed rules inside the JAR plugin.

## 2. Layout

Files are grouped by role, and tests carry the same prefix:

| Prefix | Role | R files | Code lines (no comments or blank lines) | Tests |
|---|---|---|---|---|
| `core-` | shared by both engines: conditions, residue data, input (FASTA, PDB), descriptor grammar, projects and IDL, request, engine interface, front end | 9 | 1,380 | `test-core-*` (3 files) |
| `jar-` | the JAR engine: `dev`'s wrapper (catalog, tags, files, specs, engine diagnostics, plan, workspace, run, output) and its plugin adapter | 10 | 1,242 | `test-jar-*` (20 files) |
| `r-` | the R engine: indices, modifiers, groups, operators, structures, surface, energies, contacts, corrections, plugin | 10 | 809 | `test-r-*` (6 files) |

Documents are in `docs/`. The renames (R11) contain no code change, so `git`
follows `dev`'s files through them (section 7).

### 2.1 The plugin interface

`R/core-engine.R` defines four generics; an engine is an object of class
`c("pdc_engine_<name>", "pdc_engine")` with methods for them.

| Generic | Runs | Does |
|---|---|---|
| `pdc_plugin_prepare(engine, request, proteins)` | once, in the calling process | refuses what the engine cannot calculate and returns the job: everything the chunks need, serializable |
| `pdc_plugin_run(engine, job, proteins)` | once per chunk, on a worker | returns a numeric matrix, one row per protein and one column per tag (then per project function), `NA` for undefined values |
| `pdc_plugin_chunks(engine, workers, proteins)` | once | how many chunks: R engine four per worker (no start-up cost, better balance), JAR one per worker (each chunk starts Java) |
| `pdc_plugin_describe(engine, job, runs)` | once, after all chunks | provenance: R engine its corrections; JAR the fingerprints of the JAR and of Java and of each run's input and output |

The front end (`R/core-calculate.R`) does the rest: it resolves the request
(`R/core-request.R`: tags or project, custom properties and groups, settings,
validated once), reads the proteins, splits them into contiguous chunks of
similar total length, runs the chunks serially or on a PSOCK cluster, checks
the shape of each chunk's table, converts non-finite values to `NA`, restores
the input order and returns a data frame with the attribute `engine`.

### 2.2 The JAR plugin

`R/jar-backend.R` does not reimplement anything of `dev`:

- `prepare` refuses structures and project functions, fingerprints the JAR and
  Java once (`pdc_fingerprint_engine()`), converts custom properties to the
  wrapper's three-letter form, and builds one plan for all proteins with
  `pdc_build_plan()`, so that every rule of the wrapper (the allowlist of
  characterized tags, resource checks, names the JAR would misread) is applied
  before any work.
- `run` builds the plan of its chunk and runs it with `pdc_run_plan(plan,
  sentinel = "na")`: staging, the fixed Java command, timeouts, output
  verification and cleanup are `dev`'s.
- `describe` gives the kurtosis warning of `dev` once per calculation (the
  chunks suppress theirs) and collects the provenance of every run.

What differs from calling `pdc_run()` directly: the result is the front end's
data frame (`id` column, `NA` for -9999) instead of `protdcal_result` (raw
tokens and sentinel mask), and the default precision is unrounded
(`decimals = -1`) so that values can be compared with the R engine.

## 3. Runtime

Measured with the ProtDCal 4.0 JAR. Since checkpoint R13 the JAR engine is
ProtDCal 4.5, which gives bit-identical values and no measurable change in
speed (`NATIVE_CONTRACT.md` section 13); the wrapper additionally checks the
residue table that 4.5 writes.

`benchmarks/engines.R`, Windows 11, 8 logical cores, R 4.4.3 and OpenJDK of
the Conda environment. Request: 500 random sequences (median 245
residues) and 900 descriptors that both engines calculate (every sequence
index of `dev`'s catalog, modifiers `NO` and `ES`, groups `PRT`, `NPR`, `PLR`,
`AHR`, `BSR`, invariants `N1`, `Ar`, `V`, `MX`, `Q2`). One run each,
wall-clock seconds.

| Engine | Workers | Seconds |
|---|---|---|
| R engine | 1 | 12.1 |
| R engine | 4 | 8.7 |
| JAR, `pdc_run()` called directly | 1 | 242.6 |
| JAR through `pdc_calculate()` | 1 | 237.7 |
| JAR through `pdc_calculate()` | 2 | 172.7 |
| JAR through `pdc_calculate()` | 4 | 130.2 |

The front end adds nothing measurable to the JAR (the 2 % between the direct
call and the front end is run-to-run variation). Four workers give the JAR a
factor of 1.8 and the R engine a factor of 1.4 (its serial run takes only
12 s, and starting the workers, each of which loads the package, costs about 1.2 s). On larger
requests the R engine scales better: 2,000 sequences × 1,080 descriptors take
27.5 s serially and 16.2 s with four workers (`benchmarks/r-engine.R`).

**Dispatch.** On a tiny request (2 proteins, 2 tags), `pdc_calculate()` costs
5.5 ms per call and the R engine's internal steps alone 6.0 ms (500 calls
each): the interface costs less than the noise of the measurement. A
step-by-step timing gave 4.6 ms against 4.5 ms. Building the interface first
showed 3.7 ms of overhead, all from validating the request twice and building
the index catalog for empty custom resources; both were removed.

**Agreement.** Through the same front end, the two engines agree to a relative
difference of 6.1e-13 on all 450,000 values of this request except those of
the D018 indices (`IP`, `Pa`, `Pb`, `Z1`-`Z3`, `ECI`, the GLN/GLU values corrected by
the R engine, and `Pt`, replaced by Levitt's scale; 69 % of their values differ), and give `NA` in exactly the same places.

**Where the JAR's time goes.** Of a 200-protein run of this request, 85 s are
spent inside Java and 0.2 s in the wrapper's checks of the output table: the
wrapper's safety costs nothing measurable. Inside Java, the `ES` modifier
dominates: on 60 proteins, 450 `NO` tags take 3.1 s (about the start of Java)
and 450 `ES` tags 26.5 s. The R engine calculates `ES` from one distance
matrix per protein.

**Workers and the JVM.** A JAR run uses more than three cores although the
engine computes in one thread: the default parallel garbage collector takes
the rest. Several JAR runs at once therefore compete for the cores. Adding
`-XX:+UseSerialGC` (the same request, 500 proteins; four concurrent runs on
quarters of the proteins):

| Java | One run: wall s | One run: CPU s | Four concurrent runs: wall s |
|---|---|---|---|
| wrapper default | 238.6 | 757.8 | 129.8 |
| `-XX:+UseSerialGC` | 207.8 | 211.3 | 106.2 |

The values are identical with both collectors (checked by the benchmark);
`-XX:ActiveProcessorCount=1` has the same effect (26.7 s of CPU instead of
86.3 s on a 60-protein run). With the serial collector a single run is 13 %
faster and uses 3.6 times less CPU, and four runs finish 2.2 times faster than
one default run. The test machine is a laptop (Intel i7-8550U, 4 physical
cores, 8 threads) whose clock drops under load on all cores, so a factor near
2 is close to its limit; the CPU saving matters most on shared machines and
clusters. The
wrapper deliberately fixes the Java command (`pdc_java_arguments()`, "there is
no way to add arguments") and strips `JAVA_TOOL_OPTIONS`, so the option can
only be added in `dev`'s code (recommendation R-3).

**Memory.** Each JAR worker runs its own JVM with the plan's heap
(`memory_mb`, 1,024 MB by default) besides its R process: four workers can
reserve 4 GB of heap. R engine workers hold only their chunk and the job.

## 4. Code sharing

### 4.1 Already shared on the branch

| Part | Before R12 | Now |
|---|---|---|
| Front end, chunks, parallel workers | R engine only (`pdc_calculate()`), JAR none (`pdc_run()` single process) | `R/core-calculate.R` for both |
| Request: tags or project, custom resources, settings | inside the R engine | `R/core-request.R`, validated once for both |
| Result | `data.frame` (R) or `protdcal_result` (JAR) | `data.frame` with attribute `engine` from `pdc_calculate()`; `pdc_run()` unchanged |
| Input | FASTA and PDB readers of the R engine; named vectors in `dev` | `R/core-input.R`, `R/core-pdb.R` for both |

### 4.2 Still written twice

Lines of the functions that do the same job for each engine (counted from the
source, comments included):

| Job | JAR wrapper (`dev`) | Shared/R engine | How they differ |
|---|---|---|---|
| Custom properties and groups | 54 (`pdc_plan_*`) | 51 (`pdc_check_custom_*`) | the JAR also refuses -9999, overlapping ranges, names that start with `w` or a digit and names equal to any built-in name in any case (all caused by JAR behaviour) |
| Sequence checks | 19 | 18 | the same rules |
| Tag parsing | 74 (`pdc_parse_tag`) | 84 (`pdc_parse_descriptors`) | the JAR parser knows the catalog of characterized identifiers (`AC2` is unknown to it); the shared parser knows the whole grammar, weights and structure parts |
| Catalog | 69 (`pdc_catalog`, `pdc_registry`) | 48 (`pdc_catalog_r`) | the JAR catalog records evidence and validation status per identifier; the shared one records what the R engine calculates |
| Project and IDL files | 162 (`read_pdc_project`, `read_pdc_idl`, `write_pdc_idl`) | 99 (`pdc_project_read`, `pdc_idl_*`, `pdc_project_write`) plus the expansion and template code | both read the 4.0 format; the shared reader also reads the annotated dialect, weights, functions and custom resources and writes files the JAR runs unchanged |
| Project expansion | 39 | 17 | the same order (custom properties after built-in indices) |
| Settings | 7 | 17 | the same ranges for the zero treatments |
| **Total** | **424** | **334** | |

Tests mirror this: the JAR tests of these parts (`test-jar-parsers`,
`test-jar-tags`, `test-jar-catalog*`) and the shared ones (`test-core-project`)
check the same file formats twice.

`tests/testthat/helper-oracle.R` (173 lines), used by the R engine's parity
tests, stages and runs the JAR without the wrapper's allowlist, because the
parity tests must also run tags the wrapper refuses (structures, modifiers
not yet characterized). It is test-only and should stay separate until the
wrapper characterizes those tags.

## 5. Risks

1. **Same tag, different values.** `Z1_NO_PRT_N1` means the corrected value
   in one engine and the 4.0 value in the other. A result must say which engine
   made it: `pdc_calculate()` attaches `attr(, "engine")`; a frozen feature set
   (`dev`'s planned `pdc_freeze()`) must record the engine and, for the R
   engine, its corrections, and refuse to replay with another engine.
2. **The allowlist must stay inside the JAR plugin.** `dev`'s rule is
   fail-closed: a tag runs on the JAR only if its output has been
   characterized. A shared catalog must keep the JAR's validation status per
   identifier; the shared grammar accepting a tag never means the JAR may run
   it. The proof of concept keeps this: the plugin calls `dev`'s plan builder,
   so the allowlist is applied unchanged (tested: `Mw_AC2_PRT_N1` and residue
   groups with invariants other than `N1`-`N3` are refused before Java starts).
3. **API churn.** `dev` has public functions with overlapping jobs
   (`pdc_run()`, `read_pdc_project()`, `read_pdc_idl()`, `pdc_catalog()`,
   `pdc_parse_tag()`). Unifying them changes a public interface; it should
   happen once, before the first release, not piecemeal.
4. **Merge conflicts.** `dev`'s files were renamed on the branch. `dev` has no
   commits since the branch point, so a merge is clean today. Later commits on
   `dev` will follow the renames automatically, except `TESTING.md`
   (moved to `docs/` and rewritten, 40 % similar): merge with
   `git merge -X find-renames=30%` or apply `dev`'s changes to
   `docs/TESTING.md` by hand.
5. **Worker memory.** JAR workers multiply the JVM heap; the front end does
   not yet limit `workers × memory_mb` against available memory (planned in
   `dev`'s C09).

## 6. Recommended migration

Each step is one commit with its tests; none changes a value.

| Step | Change | Saves |
|---|---|---|
| M1 | Merge the branch into `dev` with this layout (both engines, shared front end) | — |
| M2 | One catalog: the R engine's grammar plus, per identifier, the JAR's evidence and validation status; `pdc_catalog()` gains a column per engine; `pdc_catalog_r()` removed | ~70 lines, one source of truth for identifiers |
| M3 | One tag parser (`pdc_parse_descriptors()`), the JAR's IDL-form rules kept as a check inside the JAR plugin; `pdc_parse_tag()` becomes a thin alias or is removed | ~70 lines |
| M4 | One project/IDL reader and writer (`pdc_project_read()` etc.), with `dev`'s strictness (the 4.0 dialect, unknown sections refused); `read_pdc_project()`/`read_pdc_idl()`/`write_pdc_idl()` removed or aliased | ~160 lines, one set of format tests |
| M5 | Custom resources and sequences validated once in `R/core-request.R`; the JAR plugin keeps only the JAR-specific restrictions | ~70 lines |
| M6 | `pdc_run()` becomes `pdc_calculate(engine = pdc_engine_jar())` plus `dev`'s raw-token output as an option; `protdcal_result` folded into the shared result | one public entry point |
| M7 | Java options per plan: `-XX:+UseSerialGC` (recommendation R-3) after re-checking the contract tests | JAR workers scale |
| M8 | `dev`'s C06 (freeze and replay) and C09 (resource limits) built once in the shared layer, recording the engine | features written once |

Recommendations:

- **R-1** Keep the plugin interface small (four generics). Engine-specific
  options belong in the engine constructor (`pdc_engine_r(corrections)`,
  `pdc_engine_jar(jar, java, decimals, timeout, memory_mb)`), never in
  `pdc_calculate()`.
- **R-2** Every result and every frozen feature set records its engine; replay
  with another engine is refused.
- **R-3** Run the JAR with `-XX:+UseSerialGC` (or `-XX:ActiveProcessorCount=1`):
  same values, a quarter of the CPU time, a faster single run and better
  parallel scaling. It needs a change to `dev`'s fixed Java command and a
  rerun of the contract tests.
- **R-4** Do M2-M5 before the first release, so that the public interface
  changes only once.
