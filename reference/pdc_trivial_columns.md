# Trivial descriptor columns

Finds the descriptor columns of a result table that carry no information
about the proteins of that table: columns without any defined value, and
columns whose defined values are all equal (variance 0). The R engine
calculates every combination of index, modifier, group and invariant,
including those that are constant by construction (for example the mean
of an unmodified property over a residue-type group, which is the
residue's own value); this function, or `drop_trivial = TRUE` in
[`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md),
removes them afterwards.

## Usage

``` r
pdc_trivial_columns(x, tolerance = 1e-10)
```

## Arguments

- x:

  A result of
  [`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
  (column `id`, then descriptors; undefined values `NA`), from either
  engine.

- tolerance:

  Relative tolerance: a column whose defined values span at most
  `tolerance` times their largest absolute value is constant. The
  default absorbs rounding, for example a mean of identical values
  summed in floating point.

## Details

A column is trivial when it has no defined value, or when it has at
least one and its defined values are all equal within `tolerance`; a
column with a single defined value among several proteins is therefore
trivial too. Undefined values do not count as a value: a column with the
same value wherever it is defined is trivial even if it is undefined for
some proteins. With fewer than two proteins only columns without any
defined value are trivial (with a warning of class
`protdcal_trivial_warning`).

Triviality is a property of the data set, not of the descriptor: a
column can vary in one set of proteins and be constant in another (for
example the maximum of an index over a protein, when every protein
contains the residue with the largest value). Decide which columns to
drop on the whole data set, or on the training set, and drop the same
columns from any other data set, for example with
`x[, setdiff(names(x), trivial)]`. Results calculated in several parts
should be combined before the trivial columns are determined.

ProtDCal itself (the JAR engine) instead leaves a fixed list of
combinations out of its output, whatever the data (the residue-type
groups with unmodified property indices accept only `N1`, `N2`, `N3`).

## Value

A character vector with the names of the trivial columns, in table
order.

## See also

[`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
(argument `drop_trivial`).

## Examples

``` r
seqs <- c(a = "AAC", b = "AACC", c = "ACCC")
x <- pdc_calculate(seqs, c("Mw_NO_ALA_N1", "Mw_NO_ALA_Ar", "Mw_NO_TRP_N1"))
pdc_trivial_columns(x)
#> [1] "Mw_NO_ALA_Ar" "Mw_NO_TRP_N1"
pdc_calculate(seqs, c("Mw_NO_ALA_N1", "Mw_NO_ALA_Ar", "Mw_NO_TRP_N1"),
              drop_trivial = TRUE)
#>   id Mw_NO_ALA_N1
#> 1  a          142
#> 2  b          142
#> 3  c           71
```
