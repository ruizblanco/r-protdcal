# Freeze the descriptors of a result for exact replay

A model trained on descriptors needs the same descriptors, calculated in
the same way, for every new protein. `pdc_freeze()` records the columns
of a result of
[`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
together with everything that determines their values: the custom
properties and groups, the settings, and the identity of the engine.
`pdc_calculate(x, features)` then calculates exactly those columns for
the proteins `x`, and refuses to do so if the values could differ.

## Usage

``` r
pdc_freeze(x, columns = NULL)
```

## Arguments

- x:

  A result of
  [`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md),
  for example after `drop_trivial = TRUE`.

- columns:

  Names of the columns to freeze, among the descriptors and project
  functions of the calculation; by default every column of `x` but `id`.
  They are kept in the order of the calculation.

## Details

The same tag can mean different values in the two engines: the R engine
corrects what ProtDCal 4 computes differently from its documentation
(JAR engine page of the package website,
<https://ruizblanco.github.io/r-protdcal/articles/jar-engine.html>). A
feature set therefore records its engine, and its replay is refused
(`protdcal_feature_set_error`), before any calculation, when

- another engine is given;

- for the R engine, its constants file differs in version or SHA-256
  ([`pdc_constants`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md));

- for the JAR engine, the JAR or one of the two libraries it loads
  differs (the libraries of the graphical interface do not matter), or
  it prints another number of decimals.

A feature set frozen with another version of the package is replayed
with a warning of class `protdcal_feature_set_warning`: values differ
only where a definition changed between the versions.

The replay takes no `project`, `properties`, `groups`, `settings` or
`drop_trivial`: they come from the feature set. It may use any number of
workers and return residue values. A feature set is a plain list; keep
it with [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) beside the
model.

## Value

An object of class `pdc_feature_set`: a list with the package version,
the engine identity (`engine`), the descriptor tags (`descriptors`) and
project functions (`functions`) to calculate, and the custom
`properties`, `groups` and `settings`.

## See also

[`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md),
[`pdc_trivial_columns`](https://ruizblanco.github.io/r-protdcal/reference/pdc_trivial_columns.md)

## Examples

``` r
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "ACDEFGHIKLMNPQRSTVWY",
          p3 = "GSHMLEDPV")
train <- pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_NO_NPR_Ar", "Mw_NO_TRP_N1"),
                       drop_trivial = TRUE)
features <- pdc_freeze(train)
features
#> <ProtDCal feature set: 2 columns, frozen with the R engine, protdcal 0.0.0.9000>
#> Constants: version 7, SHA-256 2706ee0fc194ef5b182183cfd7e2f2b33bddc008b49e87b54c51386339ce52e7
pdc_calculate(c(q1 = "WWYKACDE"), features)
#>   id Mw_NO_PRT_N1 HP_NO_NPR_Ar
#> 1 q1         1081            0
```
