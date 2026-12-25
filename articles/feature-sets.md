# Feature sets for inference

Once a model is trained, new proteins must be described by exactly the
same columns, computed in exactly the same way. A *feature set* records
the selected columns with everything that defines their values: custom
properties and groups, settings, the engine and the version of its
constants. With it,
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
computes the same features for new proteins, or refuses to when
something would change their values.

``` r

library(protdcal)
fasta <- system.file("extdata", "proteins.fasta", package = "protdcal")
seqs <- pdc_read_fasta(fasta)
```

## From a broad calculation to a selection

Take the first 15 proteins as the training set and compute a broad set
of descriptors (see [Protein-level features at
scale](https://ruizblanco.github.io/r-protdcal/articles/protein-features.md)):

``` r

train_seqs <- seqs[1:15]
new_seqs <- seqs[16:20]
proj <- pdc_project(indices = c("HP", "Mw", "IP", "ECI", "Z1", "Z2", "Z3"),
                    groups = c("PRT", "NPR", "PLR", "PCR", "NCR", "ARM"),
                    invariants = c("N1", "Ar", "V", "MX", "MN", "MI50"),
                    modifier = "AC1")
train <- pdc_calculate(train_seqs, project = proj, drop_trivial = TRUE)
dim(train)
#> [1]  15 253
```

Select the columns with any method. Here, as an example, a simple
filter: columns without undefined values, then one column of each group
of highly correlated columns:

``` r

m <- as.matrix(train[, -1])
m <- m[, colSums(is.na(m)) == 0]
keep <- character()
for (j in colnames(m)) {
  if (!length(keep) || all(abs(stats::cor(m[, j], m[, keep, drop = FALSE])) < 0.9)) keep <- c(keep, j)
}
length(keep)
#> [1] 177
```

## Freezing the selection

[`pdc_freeze()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_freeze.md)
turns a result and its selected columns into a feature set:

``` r

features <- pdc_freeze(train, keep)
features
#> <ProtDCal feature set: 177 columns, frozen with the R engine, protdcal 0.0.0.9000>
#> Constants: version 7, SHA-256 2706ee0fc194ef5b182183cfd7e2f2b33bddc008b49e87b54c51386339ce52e7
```

Keep it beside the model:

``` r

path <- file.path(tempdir(), "features.rds")
saveRDS(features, path)
```

## New proteins

Pass the feature set instead of descriptors; the result has the same
columns in the same order:

``` r

features <- readRDS(path)
new <- pdc_calculate(new_seqs, features)
identical(names(new), c("id", keep))
#> [1] TRUE
new[, 1:4]
#>       id HP_AC1_PRT_N1 HP_AC1_PRT_V HP_AC1_PRT_MX
#> 1 1C9O_A       -176.50     175.6832          25.9
#> 2 1G6P_A       -184.36     183.4566          25.9
#> 3 1MJC_A        -21.58     103.4505          24.5
#> 4 1PSE_A        -63.42     192.0947          37.8
#> 5 1UZC_A        205.86     161.3543          31.2
```

The values for a protein do not depend on the other proteins calculated
with it, so the training proteins get their original values back:

``` r

again <- pdc_calculate(train_seqs, features)
all.equal(again[, keep], train[, keep], check.attributes = FALSE)
#> [1] TRUE
```

## What a feature set guarantees

A feature set records:

- the tags of the selected columns, and the project functions among
  them;
- the custom properties and groups the tags use, with their values;
- the settings of the calculation;
- the engine; for the R engine the version and the SHA-256 of its
  constants file, for the JAR engine the fingerprints of the program.

The replay takes no project, custom properties, groups or settings of
its own: they come from the feature set. It is refused, before any
calculation, with another engine or other constants; a feature set made
with another version of protdcal is replayed with a warning. Every
result also records its engine and constants in
`attr(result, "engine")`.

## Sharing the list of descriptors

To share the list of descriptors as text, write the tags as a descriptor
list (`.idl`);
[`pdc_idl_read()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
reads it back:

``` r

pdc_idl_write(features$descriptors, file.path(tempdir(), "model.idl"))
```

A descriptor list holds only tags: give the same custom properties,
groups and settings when calculating from it.
