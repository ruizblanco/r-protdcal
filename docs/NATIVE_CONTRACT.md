# Native sequence execution contract of the ProtDCal JAR

**Scope.** Observed behavior of the ProtDCal 4.5 JAR (SHA-256 `ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c`), characterized first on ProtDCal 4.0 (SHA-256 `3a3fb574a34b646ac8f054c3403fa95aa7a75f6bcb00f8d63e3264d0e0c65446`) and re-run in full on 4.5 (section 13), on Windows, OpenJDK 8, running **sequence-only FASTA** fixtures in `.proj` and `.idl` modes. Nothing here is a guarantee about other builds, platforms, structure (PDB) input, or scientific correctness. Statements in sections 1-5 are pinned by assertions in [tests/testthat/test-jar-native-contract.R](../tests/testthat/test-jar-native-contract.R) and those in sections 7-8 by [tests/testthat/test-jar-native-parameters.R](../tests/testthat/test-jar-native-parameters.R), except where marked untested or unknown; both files refuse to run (or are skipped if native integration is not *required*) when the JAR fingerprint differs. Re-characterize after any engine change.

The internal plan and workspace (section 11) enforce the input side of this contract. The wrapper's runner, which the JAR engine of `pdc_calculate()` uses for each chunk, checks the output (section 12). Differences from the paper, the help and the R engine are collected in [tables/legacy.Rmd](tables/legacy.Rmd) ("Moving from the legacy engine"); questions still open are in [ENGINE_DISCREPANCIES.md](ENGINE_DISCREPANCIES.md).

## 1. How the engine is invoked

| Mode | Command (after `java -Djava.awt.headless=true …`) | Result |
|---|---|---|
| Project | `-jar ProtDCal.jar -p <projects dir> -o <out dir>` | one `<out>/<project>/<project>_Prot.txt` per `.proj` |
| IDL | `-jar ProtDCal.jar -f fasta -i <input dir> -x <idl dir> -o <out dir>` | one `<out>/<idl>/<idl>_Prot.txt` per `.idl` |

- Relative `-i/-x/-o/-p` resolve against the **working directory**. A missing `-o` is created recursively. Omitting `-p`/`-o` starts the **GUI path** (`HeadlessException` when headless) and still exits 0; without the GUI libraries (section 14) it stops with `NoClassDefFoundError: javax/help/HelpSetException` and status 1. The wrapper always gives `-p` or `-o`.
- `-v 0|1` had no observable effect on descriptor names in either mode.
- Output is `\r\n`-terminated, tab-separated, no BOM; identifier bytes pass through unchanged (Windows only observed). Numbers use US formatting (`2,375.000`) **regardless of JVM locale** (en/es/de/fr compared byte-for-byte); the *log file name* is localized.
- Per run the engine also writes an (empty) timestamped `<date> <time>.log` into the **working directory** and `<out>/<name>/<name>.log` containing the same `ERROR` lines as stderr (but not Java stack traces).

## 2. Resources come from the working directory only

`parameter.cfg`, `groups.gdm` and `PropertyIndices.idx` are read from the **current working directory, never from beside the JAR**.

| Working directory has | Observed |
|---|---|
| all three (normal) | configured precision (`118.750`) |
| none | stdout "parameter file is not found … default configuration"; stderr `The group definition file is missing` / `The PropertyIndices file is missing`; numbers become raw doubles (`118.75`, `64.0`); **exit 0, success banner** |
| only `parameter.cfg` (`decimalNumbers=1`) with a different copy beside the JAR (`=5`) | the working-directory copy wins (`118.8`) |

## 3. Exit status 0 and the success banner carry no information

Their *absence* does mean failure (section 12). Every scenario below exits **0** and prints ` *** Calculations for these configurations concluded correctly ***`:

| Situation | What actually happens | How a caller can tell |
|---|---|---|
| unknown/unsupported tag, index, group, invariant | column silently **dropped**; `ERROR` on stderr and in the run log | header ≠ requested labels |
| `Vm`, `Anp`, `At` (catalogued, undefined in this JAR) | dropped like any unknown index | same |
| a tag dropped without a message (e.g. `Mw_NO_ALA_Ar`, `Gw(U)_NO_ALA_N1`) before an `MI`/`SI`/`TI` tag | the later column is **mislabelled** (`MI7` requested, `MI50` or a dropped tag's count returned); its value is that of the requested bins | header ≠ requested labels |
| bare `MI`/`SI`/`TI` | **renamed** to the configured bins (`MI50`) after an `ERROR` | header ≠ requested labels |
| undefined-index `…_NO_…` tag directly after an `ES` tag (e.g. `Mw_ES_ALA_N1`, `Vm_NO_PRT_N1`) | the ES column is **silently replaced by the NO column**: label *and values* change (46.29 → 71); general rule in section 7.3 | header ≠ requested labels |
| lowercase / digit / `-` / `*` in a sequence | `NullPointerException`; the bad record **and every later record** are lost | row count < the "N proteins will be processed" line; ids ≠ expected |
| FASTA header with trailing space | same abort as above | same |
| FASTA header containing a tab | row has one extra field | field count ≠ header |
| duplicate FASTA identifiers | results are keyed by id: **every later duplicate repeats the first record's numbers** | reject duplicate ids before launch |
| empty FASTA file | NPE, **no** `_Prot.txt` | missing file |
| FASTA without any `>` | `0 proteins`, header-only table (no line terminator) | row count |
| all IDL tags rejected / empty IDL | zero-byte (or header-only) table; `There are not indices defined` | unreadable table |
| missing input directory in a `.proj`; `datasetType` `pdb` with only FASTA | `…input address is wrong`, no table | missing file |
| missing `-p` directory | `StringIndexOutOfBoundsException`, nothing written | missing file |
| empty project directory | `There are 0 projects.` | missing file |
| **re-run into a used output directory after a failure** | the **previous** table is left in place and looks valid | always use a fresh output directory |

## 4. What the engine accepts as input

**IDL tags** are exactly `INDEX_MODIFIER_GROUP_INVARIANT`, case-exact. Rejected (dropped): group-first order (`PRT_Mw_NO_N1`), the double-underscore labels of group-major project output (`PRT_Mw_NO__N1`), 3- or 5-field tags, lowercase index/modifier, unknown modifier, `N150`. `MI25`/`MI100` are accepted as labels (they set the binning; see section 7.2). Tolerated: LF/CRLF, missing final newline, trailing space on a tag. Dropped with an `ERROR`: blank lines, leading space, UTF-8 BOM (folded into the first tag), `#` comments. Duplicate tags produce duplicate columns.

**Projects** accept CRLF and reject a UTF-8 BOM (`Format error in the project`). `outputOrder` selects labels: `true` → `INDEX_NO_GROUP_INV` (index-major), `false` → `GROUP_INDEX_NO__INV` (group-major, **double underscore**, not valid IDL tags). Unknown ids are dropped with a message. `datasetType` values `fasta`, `FASTA`, `true`, `false`, `1`, `0` all read FASTA files; only `pdb` switches (meaning of booleans for PDB data is unresolved).

**FASTA**: `.fasta`, `.FASTA`, `.txt` files are read; `.fa`, `.faa` and subdirectories are ignored. Wrapped lines, blank lines between records, CRLF and `X/U/B` are accepted; the header (after `>`) is the identifier verbatim, spaces and `|` included. Row order *across* files followed Windows directory order (not asserted).

## 5. Numeric and missing tokens

`-9999` (bare, no decimals) marks an undefined statistic (e.g. variance of one residue). `-0.000` and thousands separators (`280,925.953`) occur. Residue-type groups emit only `N1–N3` (earlier characterization). `decimals=0` yields integers such as `2,375` and `-0`. `NaN`, `Infinity`, empty and `NA` tokens were **not** observed in a 253-column × 4-protein probe; the reader keeps rejecting them.

## 6. Requirements this places on the runner

1. Validate and **pre-normalize** all inputs: ASCII identifiers without tab/leading/trailing space, **globally unique**, uppercase `ACDEFGHIKLMNPQRSTVWY` (plus the verified `X/U/B` decision), `.fasta` extension, no subdirectories, at least one record.
2. Run in a **fresh isolated working directory** with the three resources and a **fresh output directory**; write IDL/project files itself (LF, no BOM, index-first tags with explicit bin suffixes, ES tags never adjacent to engine-undefined tags).
3. Treat exit status and banner as irrelevant. After the run require, in order: output file exists and is non-empty; header **exactly equals** the requested labels; ids equal the submitted ids (order-insensitive across files); every token passes the strict parser; stderr and the run log contain no `ERROR`/`Exception`; no stray resource-missing messages.
   Every row must also have exactly as many fields as the header (section 7.4).
4. Always pass `-Djava.awt.headless=true`, explicit `-p/-o` (or `-f/-i/-x/-o`), a bounded timeout and process-tree cleanup.
5. Do not infer equivalence between project-order and IDL labels (`__` forms are not IDL tags).

## 7. Parameters, modifiers and resources

Pinned by [tests/testthat/test-jar-native-parameters.R](../tests/testthat/test-jar-native-parameters.R). Same scope as above: sequence-only, one JAR, Windows.

### 7.1 What `parameter.cfg` controls

| Setting | IDL run | Project run |
|---|---|---|
| `decimalNumbers` | **used** (`-1` = raw doubles) | ignored; options field 1 is used |
| `geometricMeanOption` | **used** (`G` only) | ignored; options field **2** |
| `armonicMeanOption` | **used** (`M` only) | ignored; options field **3** |
| `intervals` | only for a bare `MI`/`SI`/`TI` (refused by the package) | ignored; the project's `bins` value |
| `k`, `subGraphNumber`, `windexID` | ignored: the tag carries them | ignored; the project's `K`, `SubG`, `windexID` |
| `outputOrder` | ignored | ignored; options field 6 |
| `t_cont`, `s_cont`, `n`, `percentArea`, `dHSG` | no effect on sequence tags (3D use untested, section 10) | `parameter.cfg` ignored; effect of the project values untested |

- The project header calls options fields 2 and 3 `harmonicMeanType,geometricMeanType`, but the engine applies field 2 to the **geometric** and field 3 to the **harmonic** mean. The engine does not read the names; the package writes the header in the corrected order (`geometricMeanType,harmonicMeanType`) and reads either (D002).
- Zero policies: `0` skips zeros but still counts them; `1` gives `G = 0` and leaves `M` as in option 0 (the help says `-9999`); `2` removes zeros. An all-zero group gives `G = 0`, `M = -9999`. Out-of-range options are accepted silently and give 0.
- The file is **positional**: key names are ignored. An extra line shifts all later values **without any message**. A missing line or missing `[Parameter]` line discards the whole file, and a malformed value resets that key; both print an `ERROR` on stderr and exit 0. The engine's built-in default precision is raw doubles, not 3 decimals.

### 7.2 Bin suffixes

`MI<k>`, `SI<k>`, `TI<k>` really set the binning. With width `w = (max - min) / k`, values fall into left-closed bins `[min + i*w, min + (i+1)*w)`, so the **maximum occupies an extra bin (k + 1 bins)**, unlike the published k-bin formula. `TI = N * MI`, `SI = MI / log2(N)`.

**Bin edges:** the lower and upper edges both advance by repeated addition of `w` until the lower edge exceeds the maximum, so accumulated rounding decides edge cases. This rule was read in the class file and reproduces 11 built-in properties x 15 bin counts x 4 sequences ([test-jar-native-formulas.R](../tests/testthat/test-jar-native-formulas.R)).

Large counts: `MI1000000` works, `MI3000000000` becomes `MI300000000050` with zeros; the package accepts 1 to 10,000. Malformed counts: `MI050` becomes `MI50`; `MIx` becomes `MIx50` with zeros; `MI0` is accepted; **`MI-5` never terminates**. The package rejects all of them.

### 7.3 Modifiers

| Project `windexID` | IDL tag | Modified value of residue i (verified) |
|---|---|---|
| -1 | `NO` | x_i |
| 0 | `AC<k>` (k = project `K`) | x_i * (x_{i-k} + x_{i+k}); **only at distance exactly k**; x_i if neither exists |
| 1 | `GR<k>` | as `AC<k>`, divided by k*N; x_i (undivided) if neither neighbour exists |
| 2 | `KH<m>` (m = project `SubG`) | sum over all segments of 1..m residues containing i of (product of x)^(1/(2 * length)) |
| 3 | `IB` | (N-1)/2 * sum over adjacent j of (S_i S_j)^(-1/2), with S_i = x_i + adjacent values |
| 4 | `ES` | x_i + sum over j of (x_i - x_j) / (\|i-j\| + 1)^2; no parameter |

The models were checked against `Mw` (all values positive). How `KH` and `IB` treat zero or negative values was **not** established (section 10).

- `AC`, `GR`, `KH` without a parameter and `GV2` are dropped. `ES2`, `IB2`, `NO3`, `AC05`, `KH0` keep their label and return **zeros**; `GR0` returns `-9999`.
- **Modifier overwrite.** An *undefined index* gives its modifier to the tag before it, whatever that tag was: `Mw_AC2_ALA_N1` then `Vm_NO_...` returns `Mw_NO_ALA_N1`; `Mw_NO_ALA_N1` then `Vm_ES_...` returns `Mw_ES_ALA_N1`. This generalizes the ES to NO case of section 3. Unknown groups, invariants and modifiers do not cause it. Why the engine does this is unknown.
- Residue-type groups are limited to `N1`-`N3` only for built-in indices other than `W(U)` with `NO`; `W(U)`, custom properties and `ES` accept every invariant. `Mw_NO_ALA_Ar` is dropped from an IDL **with no message at all**.

### 7.4 Short proteins

| Case | IDL | Project |
|---|---|---|
| `KH<m>`, protein shorter than m | `0.000` plus `ERROR` | the **unmodified** value under the `KH<m>` label |
| same, with an `MI`/`SI`/`TI` column (length > 1) | the cell is **omitted**: the row is short and later values shift left | not tested |
| `IB`, two-residue protein | exception; the **protein is missing** from the table | not tested |

### 7.5 Custom properties and groups

- `PropertyIndices.idx`: first line skipped as a heading; the 20 values are **positional** (`ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL`), whatever the heading says. A trailing blank line or non-numeric value aborts the run, including built-in descriptors; missing values become 0 with `ERROR` lines. Built-in names win over a custom property of the same name, and the first duplicate wins, both silently.
- `groups.gdm`: `RangeGroup <name>`, a description line (may be blank), `from chain to chain` lines, `END Group`, and a final `FINISH` line. Groups are **sequence positions**, not residue types; out of range gives `-9999`. Without `FINISH`, project runs produce nothing.
- IDL tags use custom names directly; projects need the property under `user-defined:`. Names containing `_` cannot be used in tags.

## 8. What a reproducible inference context must contain

For the sequence descriptors tested, a project's column labels (`outputOrder=true`) used as an IDL reproduced the project's table **exactly** for all six modifier settings (5 indices, 3 groups, all 23 invariants, 2 proteins, custom bins) and for a custom property and group. That holds only with all of:

1. the ordered tags, index-first, with explicit modifier parameters and bin counts;
2. precision and both zero policies, written as a complete 13-key `parameter.cfg` in the original order (project field 2 to `geometricMeanOption`, field 3 to `armonicMeanOption`);
3. the exact bytes of `PropertyIndices.idx` and `groups.gdm`: the same label with other content gives other numbers and no warning;
4. the JAR SHA-256 (and recorded Java version and platform);
5. input type and the input rules of section 6.

**Replay blockers** (refuse, do not approximate):

- `KH<m>` when any protein is shorter than m: project and IDL disagree.
- `IB` on two-residue proteins, and any modifier parameter of 0 or with leading zeros.
- Labels from `outputOrder=false`, which are not IDL tags.
- Any engine, Java or platform other than the recorded one, until compared.
- All 3D descriptors: `t_cont`, `s_cont`, `n`, `percentArea` and `dHSG` do not appear in tags and are uncharacterized there (section 10).

### Additional runner requirements from the parameters and resources

Enforce a hard timeout; generate `parameter.cfg`, `PropertyIndices.idx` and `groups.gdm` rather than copying user text; reject custom names that contain `_`, duplicate each other or match a built-in; check that every protein and every cell is present; and reject engine-undefined indices **before** launch, because they corrupt their neighbour.

## 9. How the package's readers follow the contract

Projects and IDL files are read and written for both engines by `pdc_project_read()`, `pdc_idl_read()` and their writers. The wrapper never hands a user's file to the engine: the plan writes its own files (generated from typed fields, LF, no BOM, index-first tags with explicit bin suffixes), so the engine's sensitivity to a BOM, blank lines or leading spaces (sections 1 and 4) cannot affect a run. The plan refuses group-first tags and bare `MI`/`SI`/`TI` (`protdcal_unsupported_tag_form`), which the engine drops or renames; the IDL writer and reader refuse them too. The wrapper's internal tag classifier (`pdc_parse_tag()`) parses those forms in order to name the reason for refusing them; it accepts engine-undefined indices such as `Vm`, which the plan refuses (section 11). The public parser, `pdc_parse_descriptors()`, says in its column `jar` whether the JAR engine calculates a tag, by the same rule as the plan. `pdc_doctor(timeout = )` is in milliseconds. `pdc_project_read()` maps options fields 2 and 3 to the geometric and harmonic settings the engine actually uses. The JAR runner accepts the modifiers `NO` and `ES`; the others (`AC<k>`, `GR<k>`, `KH<m>`, `IB`) are characterized in section 7.3 but not yet allowed.

## 10. Open questions about the JAR

- **Sequence indices:** `KH`/`IB` with zero or negative values; independent formulas for `Gw(U)`, `Gs(U)`, `W(U)`, `Ap`, `L1-9`, `DHf`, `Xi`; `X/U/B` residues (refused for now); `PropertyIndices.idx` and `groups.gdm` edge cases, including chains.
- **Projects:** project behavior for short proteins with `KH` plus information content and with `IB`.
- **Scale and platforms:** large inputs; whether the engine ever emits `NaN/Infinity`; non-Windows identifier encoding and file-listing order; `-v`.
- **Structures:** meaning of boolean `datasetType` for PDB, structural input rules, 3D tags (all still blocked).

## 11. Internal plan and workspace

Implemented in [R/jar-plan.R](../R/jar-plan.R) and [R/jar-workspace.R](../R/jar-workspace.R); internal, not exported. Tested by [test-jar-plan.R](../tests/testthat/test-jar-plan.R) (no engine needed) and [test-jar-native-plan.R](../tests/testthat/test-jar-native-plan.R).

- **Plan.** Named sequences, one request (exact tags, or indices x groups x invariants with one modifier and one bin count), the exact ordered columns, precision and zero policies, custom properties and range groups, engine and Java fingerprints, time and memory limits. Only the characterized JAR is accepted.
- **Allowlist.** Sequence indices defined in this JAR, `NO` and `ES`, FASTA-compatible groups, and the invariants each combination really returns. All 26,496 combinations were checked: 6,873 are refused because the engine drops them, and the other 19,623 are returned exactly, in order.
- **Revalidation.** At execution the plan is rebuilt from its own fields and must be identical. Edited, extended or re-typed plans are refused before anything is written.
- **Workspace.** A new private directory with generated files only and relative paths, so that its location (including accents and spaces) does not matter. The engine is copied and the *copies* are hashed. Immediately before launch the directory must hold exactly the planned files and bytes and an empty output directory.
- **Launch.** Fixed argument list without extra-argument option, enforced time limit, `-Xmx`, the serial garbage collector (`-XX:+UseSerialGC`: the same output with a quarter of the CPU time), and an environment without `JAVA_TOOL_OPTIONS`, `_JAVA_OPTIONS`, `JDK_JAVA_OPTIONS` and `CLASSPATH`.
- **Cleanup.** After success, error, timeout and interrupt. The interrupt is tested with a simulated signal, not a real Ctrl+C; a forced kill of R itself leaves the directory in the session's temporary folder.
- **Result.** Raw files, status and messages with `verified = FALSE`; section 12 describes the checks that follow.

Further engine facts used: a header-only `PropertyIndices.idx` and a `groups.gdm` with only `FINISH` are valid; projects list built-in indices first, then custom ones, and keep the given order of indices, groups and invariants; custom values may use exponents; up to 15 decimals are accepted by the package.

## 12. Output reconciliation

Implemented in [R/jar-run.R](../R/jar-run.R) (`pdc_run_plan()`), run for each chunk by `pdc_calculate(..., engine = pdc_engine_jar())`. Tested by [test-jar-run.R](../tests/testthat/test-jar-run.R) (no engine needed) and [test-jar-native-run.R](../tests/testthat/test-jar-native-run.R).

New engine facts:

- **Out of memory:** exit status 1, `OutOfMemoryError` on stderr, no success banner, empty run log. With a 64 MB heap one protein of 100,000 residues is enough.
- **Killed from outside (Windows):** exit status 1, no message at all, no banner.
- **In both cases the table keeps a clean beginning.** Rows are written one at a time, so the table alone looks valid.
- **JVM that cannot start:** nonzero status, no output files.
- **A successful run** writes exactly `<name>.log` (0 bytes) and `<name>_Prot.txt` (4.5: and `<name>_AA.txt`, section 13), nothing on stderr, and on stdout the configuration line, `N proteins will be processed....` and the banner. The table ends with `\r\n`.
- Custom property names starting with a lowercase `w` abort IDL runs, and `-9999` as a property value is left out of the sums (D025, D026 in tables/legacy.Rmd). The plan refuses both.
- A calculated result of exactly -9999 cannot be told from an undefined value.

Checks, in order; the first failure raises an error that carries the raw run and never a table:

1. status 0, blank stderr and run log, and the three stdout lines with the submitted number of proteins;
2. exactly the expected files: the table, the log and (4.5) the residue table, which must hold one row per residue in input order (section 13);
3. no NUL bytes and a final `\r\n`, so a cut inside the last number is found;
4. the strict reader: `FASTA_NAME`, exact columns, exact identifiers and order, a complete row for every protein, a valid finite number in every cell.

A verified table that contains `K` columns is returned unchanged with one warning of class `protdcal_kurtosis_warning`, because the engine's `K` is not a kurtosis (D017, D027 in tables/legacy.Rmd). A refused run gives the error only.

*Any* text on stderr is a refusal. Java 8 printed none; newer Java versions may print harmless warnings, which would then have to be examined.

## 13. ProtDCal 4.5 (re-characterization, 2026-12-22)

The package's characterized JAR is now ProtDCal 4.5 (`ProtDCal_v4.5/ProtDCal.jar`, git-ignored like 4.0). Its libraries, `parameter.cfg`, `PropertyIndices.idx`, `groups.gdm`, help pages and example projects are byte-identical to those of 4.0; 18 of its 399 classes differ (the command-line runner, tasks, workers, output writers, `BasicProperties`, `IndexTools`, some GUI classes). Release notes: the residue output can now be obtained from the command line; "small updates to improve the performance".

**Same numbers.** Every test of sections 1-12 passes unchanged on 4.5 (`bash .local/suite.sh` with `PROTDCAL_TEST_JAR` set to 4.5). The 172,152 values of `benchmarks/parity-r-engine.R` (8 sequences, every sequence index, modifier, group and invariant; 6 structures, every structure index and weight) are identical, bit for bit, in 4.0 and 4.5; so are the residue tables read by `data-raw/residue-tables.R`. The errors listed in tables/legacy.Rmd are all still present. A compiled development build of ProtDCal (`.local/old_java_code/protdcal_code1`, git-ignored; same 399 class names, different bytes from both releases, no residue output) gives the same 172,152 values as well.

**Speed.** No measurable change: 60 sequences x 900 descriptors 25.0-27.0 s (4.0) and 28.7-30.3 s (4.5); six structures 5.8-6.0 s in both.

**New: the residue table.** Every run, in IDL and project mode, also writes `<name>_AA.txt` (4.0 wrote only the log and the protein table from the command line):

- Line 1 `****...PARAMETERS...****`, line 2 the parameters (`t_cont`, `n`, `a`, `dHSG`, `s_cont`, `Windex`), line 3 the header `AA` and one column per index; these three lines end in `\n`, the residue rows in `\r\n`.
- One row per residue, in input order, named `<protein>_<chain>_<residue>_<number>`; FASTA residues get chain `A` and numbers 1..n. Values use the requested decimals and, like the protein table, group thousands with commas (`-1,642.718`).
- One column per index. In IDL runs the columns hold the **unmodified** residue values, labelled `<index>_NO` whatever the modifier (`HP_AC2`, `HP_GR1`, `HP_KH3`, `HP_IB` and `HP_ES` each give a column `HP_NO`), and consecutive tags of the same index share one column, so `Mw_NO, HP_NO, Mw_AC2` gives the columns `Mw_NO, HP_NO, Mw_NO`. A project gives one column per index with the project's modifier, labelled accordingly: with `ES`, `HP_ES` holds the ES values, whose sum is the protein's `HP_ES_PRT_N1`. (D054.)
- Structures whose chain is not `A` list every residue twice (2CI2: 130 rows for 65 residues), as in D032.
- An IDL with `Gc(F)` throws `NullPointerException` in `OutputWriterSpecific.printAALine` after the header: the residue table stops there, the log and stderr hold the stack traces, the protein table is complete and the status is 0 (D055). The JAR's own name for the index is `DGc(F)` (`cfg/indices.cfg`); the wrapper calculates sequences only and offers neither.

**Package changes.** `pdc_characterized_jars`, the evidence fingerprint of the catalog and the test pin are the 4.5 fingerprint (4.0 is no longer accepted by the wrapper, which never guesses about uncharacterized builds). The runner requires the three files and checks the residue table: no NUL bytes, a final `\r\n`, the banner and header, and exactly one row per residue with the expected name, in order, with as many fields as the header. The residue table is fingerprinted in the provenance (`residue_sha256`) and returned: the runner reads it into `$residues` (protein, position, residue type and one column per index, each index once; -9999 follows `sentinel`), after checking that its columns are exactly those the request gives (IDL: one `<index>_NO` per run of consecutive tags of one index; project: one `<index>_<modifier>` per index). `pdc_calculate(..., engine = pdc_engine_jar(), residues = TRUE)` returns the same columns through `pdc_residues()`. ProtDCal 4.5 is the characterized JAR of the package.

## 14. Distribution (companion package protdcaljar, 2026-12-24)

ProtDCal 4.5 is available from no other source, so it is distributed with the package, in the companion package protdcaljar (`inst/java/`): `ProtDCal.jar`, `lib/cdk-1-5-10.jar`, `lib/Jama-1.0.2.jar`, `parameter.cfg`, `groups.gdm`, `PropertyIndices.idx` (28.6 MB). Command-line runs load no other library: the eight other entries of the manifest class path (JavaHelp `jh`, `jhall`, `jhbasic`, `jsearch`; `jfreechart`, `jcommon`, `liquidlnf`, `AbsoluteLayout`) serve the graphical interface, and the JVM ignores absent class-path entries. With only the six files, 108 sequence tags (six modifiers), 100 structure tags of 1UBQ, a sequence project and a structure project gave byte-identical tables; only the time stamps of the log differ. `pdc_doctor()` accepts those eight libraries as absent (`pdc_jar_gui_libraries`) and fingerprints them when present; every other class-path entry is still required. `pdc_engine()`, `pdc_engine_jar()` and `engine = "jar"` use the JAR of protdcaljar when no path is given. Tested in `test-jar-engine.R` (the slim layout gives the same printed numbers and residue table as the full distribution; a missing CDK is refused).
