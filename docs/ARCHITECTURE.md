# Architecture

For maintainers and contributors. The package has two engines behind one
front end: the R engine (`pdc_engine_r()`, the default), written in R, and
the JAR engine (`pdc_engine_jar()`), which runs ProtDCal 4.5 from the
companion package protdcaljar. Both are plugins of `pdc_calculate()`, so
input, requests, chunking, parallel workers, result assembly and frozen
feature sets are written once.

## Layout

Files are grouped by role; tests carry the same prefix.

| Prefix | Role | R files | Tests |
|---|---|---|---|
| `core-` | shared: conditions, residue data, input (FASTA, PDB), descriptor grammar and catalog, projects and IDL files, the request and its checks, the engine interface, the front end, frozen feature sets and the memory check | 10 | `test-core-*` |
| `jar-` | the JAR engine: registry of characterized identifiers, IDL-form rules, diagnostics (`pdc_doctor()`), plan, workspace, run, output reader, and the plugin adapter | 8 | `test-jar-*` |
| `r-` | the R engine: indices, modifiers, groups, invariants, structures, surface, energies, contacts, constants, plugin | 10 | `test-r-*` |

The constants of the R engine's indices and functions are not in the code:
`inst/constants/r-engine.yml` holds the value, unit and source of each;
`R/r-constants.R` reads and checks it when the package loads, and the code
reads constants with `pdc_constant()`. Every result records the file's
version and SHA-256. The residue property scales are in `R/core-data.R`.

## The plugin interface

`R/core-engine.R` defines four required generics and `R/core-features.R` two
optional ones with defaults. An engine is an object of class
`c("pdc_engine_<name>", "pdc_engine")` with methods for them.

| Generic | Runs | Does |
|---|---|---|
| `pdc_plugin_prepare(engine, request, proteins)` | once, in the calling process | refuses what the engine cannot calculate and returns the job: everything the chunks need, serializable |
| `pdc_plugin_run(engine, job, proteins)` | once per chunk, possibly on a worker | returns a numeric matrix, one row per protein and one column per tag (then per project function), `NA` for undefined values; with `residues = TRUE` also the attribute `residues`, one row per residue |
| `pdc_plugin_chunks(engine, workers, proteins)` | once | the number of chunks: R engine four per worker (no start-up cost, better balance), JAR one per worker (each chunk starts Java) |
| `pdc_plugin_describe(engine, job, runs)` | once, after all chunks | provenance: R engine the package version and the version and SHA-256 of its constants file; JAR the fingerprints of the JAR and of Java, settings, custom resources, limits and each run's files |
| `pdc_plugin_identity(engine, job)` (optional) | once, before the chunks | what makes two runs give the same values (R engine: its constants file; JAR: the JAR, its two libraries, its decimals); recorded by `pdc_freeze()` and compared at replay |
| `pdc_plugin_memory(engine, job)` (optional) | once, before the chunks | megabytes of one run (JAR: its heap; R engine: 0), multiplied by the runs at once and checked against the machine's memory |

## The front end

`R/core-calculate.R` resolves the request (`R/core-request.R`: tags or
project, custom properties, also from files, and groups, settings; validated
once), reads the proteins, splits them into contiguous chunks of similar
total length, runs the chunks serially or on a PSOCK cluster, checks the
shape of each chunk's table, converts non-finite values to `NA`, restores the
input order and returns a data frame with the attributes `engine` and
`request` (and `tokens` when the JAR engine gives printed numbers).

Workers are R processes that load the installed package (they prepend the
calling session's library paths). Starting them costs about 1.2 s, so they
pay off for large requests; `cluster =` reuses a cluster across calls.

## The JAR plugin

`R/jar-backend.R` translates the shared request into a plan of the JAR
wrapper and runs it:

- `prepare` refuses structures and project functions, fingerprints the JAR
  and Java once, converts custom properties to the wrapper's three-letter
  form and builds one plan for all proteins (`pdc_build_plan()`), so every
  rule of the wrapper (the allowlist of characterized tags, resource checks,
  names the JAR would misread) is applied before any work;
- `run` builds the plan of its chunk and runs it with `pdc_run_plan()`:
  staging in a disposable workspace, a fixed Java command
  (`-XX:+UseSerialGC`, `JAVA_TOOL_OPTIONS` removed), time limits, output
  verification and cleanup;
- `describe` gives the kurtosis warning once per calculation and collects the
  provenance of every run.

The result is the front end's data frame (`NA` for the JAR's -9999). The
numbers as the JAR printed them come with `pdc_engine_jar(tokens = TRUE)`;
the default precision is unrounded (`decimals = -1`). A refusal on a worker
is raised in the calling process with its classes and fields.
`docs/NATIVE_CONTRACT.md` describes the JAR behaviour the wrapper relies on.

## Design rules

1. **A result says which engine made it.** The same tag can have different
   values in the two engines (the JAR engine's deviations are listed on the
   [JAR engine page](../vignettes/articles/jar-engine.Rmd)). `pdc_calculate()` attaches
   `attr(, "engine")`; a frozen feature set records the engine's identity,
   and its replay is refused before any calculation with another engine or
   identity, with a warning when the package version differs.
2. **The JAR allowlist stays inside the JAR plugin.** A tag runs on the JAR
   only if its output has been characterized; the shared grammar accepting a
   tag never means the JAR may run it (`Mw_AC2_PRT_N1`, for example, is
   refused before Java starts).
3. **Engine options belong in the engine constructor** (`pdc_engine_r()`,
   `pdc_engine_jar(jar, java, decimals, timeout, memory_mb, tokens)`), never
   in `pdc_calculate()`.
4. **Memory is checked before parallel JAR runs.** Each JAR run reserves its
   heap (`memory_mb`, 1,024 MB by default): the runs at once times
   `memory_mb` are refused above the machine's total memory and warned about
   above the memory available. A cluster given by the caller is not checked.

`tests/testthat/helper-oracle.R` runs the JAR without the wrapper's
allowlist, for the tests that compare the R engine with the JAR on tags the
wrapper refuses. It is test-only.
