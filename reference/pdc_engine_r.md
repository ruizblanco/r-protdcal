# Calculation engines

[`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
sends the same request to either of two engines. `pdc_engine_r()`, the
default, is the package's own engine, written in R: it needs no Java,
calculates sequences and structures (with weighted contact indices and
the project functions), runs proteins in parallel, and gives
reproducible values whose definitions are documented formula by formula.
`pdc_engine_jar()` runs the original ProtDCal 4.5 program (the JAR)
through the package's JAR wrapper; it is kept as the JAR engine, to
reproduce feature sets computed with ProtDCal 4.

## Usage

``` r
pdc_engine_r()

pdc_engine_jar(jar = NULL, java = NULL, decimals = -1L, timeout = 600L,
               memory_mb = 1024L, tokens = FALSE)

pdc_constants(section = NULL)
```

## Arguments

- jar:

  Path of `ProtDCal.jar`, or an engine from
  [`pdc_engine`](https://ruizblanco.github.io/r-protdcal/reference/protdcal-api.md).
  By default the JAR of the companion package protdcaljar, which
  distributes ProtDCal 4.5; install it with
  `install.packages("protdcaljar", repos = c("https://ruizblanco.r-universe.dev", "https://cloud.r-project.org"))`
  or `remotes::install_github("ruizblanco/protdcaljar")`.
  `engine = "jar"` in
  [`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
  is the same as `pdc_engine_jar()`.

- java:

  Java executable; by default the one found by
  [`pdc_doctor`](https://ruizblanco.github.io/r-protdcal/reference/protdcal-api.md).

- decimals:

  Decimals written by the JAR; -1 for unrounded values.

- timeout:

  Limit in seconds for each Java run.

- memory_mb:

  Java heap of each run, in megabytes. With parallel workers, each
  worker runs its own Java.

- tokens:

  `TRUE` also returns the numbers as the JAR printed them, in the
  attribute `tokens` of the result.

- section:

  Name of one section of the constants file (for example `"water"` or
  `"functions"`); `NULL` for all.

## Details

**The R engine.** Its definitions follow the published ProtDCal
descriptors. Where the original program computes something else than its
documentation, or something that is not physically meaningful (for
example a kurtosis that depends on the order of the residues, or
accessible areas that depend on where the structure lies in space), the
R engine computes the documented or physically consistent quantity.
Values can therefore differ from those of the JAR engine for some
descriptors; the descriptor reference of the package website
(<https://ruizblanco.github.io/r-protdcal/articles/descriptors.html>)
explains each definition and lists these differences. Undefined values
are `NA`.

**Constants.** Every fixed constant of the R engine (atomic radii,
hydrogen-bond geometry and energies, the unfolded areas of the residue
types, energy constants, the weights of the project functions, ...) is
set in one file of the package, `constants/r-engine.yml`
(`inst/constants/r-engine.yml` in the sources), with its unit and
source. `pdc_constants()` lists them, and every result records the
file's version and SHA-256 (`attr(result, "engine")$constants`), so a
feature set can always be traced to the constants it was computed with.
Constants fitted to the R engine's own terms are marked `fitted`: the
energy factors are fitted to all-atom force-field energies, the weights
of the functions to the experimental data of the original models. A
refit only needs a new version of the file. Composite descriptors (for
example `DGw`, `DGs`, `DA`, `DGwat`, `DGpack`, `DGscr`, `DGfold`,
`ln(kf)`) are built from other descriptors: their values change when a
constant of one of their base descriptors changes, and their own fitted
constants must then be refitted as well (base constants first). The
residue property scales (HP, ECI, ...) are data, not constants, and are
not in the file.

**The JAR engine.** It runs ProtDCal 4.5 through the package's JAR
wrapper, which returns the JAR's values unchanged and only after
verifying them. The JAR and Java are fingerprinted once before any work
(other JAR files, 4.0 included, are refused). Every tag must be on the
wrapper's list of descriptors whose JAR output has been characterized:
sequence indices, the modifiers `NO` and `ES`, and the combinations
ProtDCal 4 writes; anything else, including structures, project
functions and weighted contact indices, is refused before Java starts.
Custom resources pass the checks of both engines and those of the JAR:
property values cannot be -9999, property names cannot start with a
lowercase w, group ranges cannot overlap, and names must differ from
every name the JAR knows, in any case. Each chunk runs one Java process
in its own temporary folder. Tested on Windows with OpenJDK 8.

ProtDCal can report success after it dropped, renamed or truncated
results. A chunk's values are therefore used only if the JAR ended
normally without any message on its error stream or in its log (harmless
Java warnings included), wrote exactly the expected files (the protein
table, the log and the residue table, with one row per residue), and the
table has exactly the requested columns, proteins and order, with a
valid number in every cell.

The values are the JAR's own: known defects are reproduced, not
corrected. The kurtosis `K` is not a kurtosis: it grows with about the
square of the group size, changes with the order of residue types, and
is further corrupted by integer overflow in groups of more than 1292
residues. The skewness `S` is (n - 1)/n times the standard sample
skewness. Glutamine and glutamate values are exchanged in seven
properties (`IP`, `Pa`, `Pb`, `Z1`, `Z2`, `Z3`, `ECI`; `DGel` uses
`ECI`), and `Pt` matches none of the turn scales of its cited source;
corrected values can be supplied as custom `properties`. The JAR prints
a calculated result of exactly -9999 in the same way as an undefined
value; both become `NA`. The JAR engine page of the package website
(<https://ruizblanco.github.io/r-protdcal/articles/jar-engine.html>)
lists these and all other known differences.

Engines are plugins of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md):
an engine is an object with methods for four internal generics (prepare,
run a chunk, number of chunks, provenance), described in
`R/core-engine.R` and `docs/ARCHITECTURE.md` of the package sources.

## Warnings and errors of the JAR engine

A result with at least one `K` column comes with one warning of class
`protdcal_kurtosis_warning` (also `protdcal_warning`); its field
`descriptors` names the columns. The values are not changed. To silence
it, use
`suppressWarnings(pdc_calculate(...), classes = "protdcal_kurtosis_warning")`.

All errors inherit from `protdcal_error`, also when they arise on a
parallel worker. Requests the JAR cannot calculate are refused before
Java starts (`protdcal_engine_unsupported`, `protdcal_invalid_plan` and
more specific classes). Exceeding the time limit gives
`protdcal_timeout`. Every refusal of a finished run has the class
`protdcal_run_error` and the unverified files and messages in its field
`run`, together with one of:

- `protdcal_engine_failure`:

  the JAR failed or was stopped; also `protdcal_out_of_memory` if the
  memory limit was the cause

- `protdcal_output_files`:

  missing or additional output files

- `protdcal_output_error`:

  the table is not the requested one; also `protdcal_incomplete_output`
  if proteins, columns or cells are missing. The field `differences`
  names them.

## Value

`pdc_engine_r()` and `pdc_engine_jar()`: engine objects for the `engine`
argument of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
`pdc_constants()`: a data frame with one row per constant (`constant` as
`section/name`, `value` a list column, `unit`, `fitted`: `"factor"` or
`"intercept"` for fitted constants, empty otherwise, `source`), with the
file's path, version and SHA-256 as attributes `file`, `version` and
`sha256`.

## Examples

``` r
pdc_engine_r()
#> <ProtDCal R engine>
#> Pure R; constants from r-engine.yml version 7 
pdc_constants("functions")
#>               constant                         value         unit
#> 1        functions/knp                       0.04648 kJ/(mol A^2)
#> 2 functions/dgscr_pack                      0.004162             
#> 3  functions/dgfold_w1                      0.004162             
#> 4  functions/dgfold_w2                      -0.05242             
#> 5  functions/dgfold_w3                        -7.565       kJ/mol
#> 6       functions/lnkf 11.19, -439.70, 421.50, 25.45             
#>                              fitted
#> 1                            factor
#> 2                            factor
#> 3                            factor
#> 4                            factor
#> 5                         intercept
#> 6 factor, factor, factor, intercept
#>                                                                                                                                                                                                                                                                                                                                                                                   source
#> 1                                                                                                                                                     DGwat = knp sum DAnp + sum DGw, the area summed over every residue (D074). Fitted with kw so that DGwat = -DGconf in 1151 native proteins, r 0.997, SE 0.00012. ProtDCal: 0.078953, over the non-polar and aromatic residues only.
#> 2                                                                                                                                                                                                      DGscr = DGwat + dgscr_pack DGpack. Equal to dgfold_w1, which selects better models than w1 / w2 among the decoys of 118 proteins (Rosetta and I-TASSER sets). ProtDCal: 0.010238.
#> 3                                                                                                                                                                    DGfold = w1 DGpack + w2 (DGconf + DGwat) + w3. Fitted to the experimental folding free energies of 30 proteins, r 0.77, leave-one-out r 0.72, external r 0.73 on 57 other proteins; SE 0.00068. ProtDCal: 0.010238.
#> 4                                                                                                                                                                                                                                         Fitted with dgfold_w1: SE 0.079, not significant (p 0.51), since knp and kw make DGconf + DGwat small in native proteins. ProtDCal: -0.080165.
#> 5                                                                                                                                                                                                                                                                                                   Fitted with dgfold_w1: SE 3.3, significant (p 0.029). ProtDCal has no constant term.
#> 6 ln kf = a1 ln(DGconf + dgfold_w1 DGpack) + a2 ln N + a3 ln sum FD + a4 (the folding-rate model of Ruiz-Blanco et al. 2015, J. Theor. Biol. 364, 407-417, with the packing term scaled as in DGfold). Fitted to the experimental folding rates of 67 proteins, r 0.854, leave-one-out r 0.837, external r 0.760 on 16 other proteins; SE 7.9, 70, 70, 8.0. ProtDCal uses another model.
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ")
if (FALSE) { # \dontrun{
jar <- pdc_engine_jar()   # ProtDCal 4.5 from the package protdcaljar
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_NO_NPR_Ar"), engine = jar)

# The numbers as printed, with three decimals
x <- pdc_calculate(seqs, "Mw_NO_PRT_V",
                   engine = pdc_engine_jar(decimals = 3, tokens = TRUE))
attr(x, "tokens")

# Inspect a refused run
failure <- tryCatch(
  pdc_calculate(seqs, "Mw_NO_PRT_N1", engine = pdc_engine_jar(memory_mb = 64)),
  protdcal_run_error = identity)
} # }
```
