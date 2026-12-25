# Protein-level features at scale

At the start of a new task it is rarely known which descriptors matter.
The usual first step is to compute as many as possible, remove those
that carry no information, and leave the selection to the modelling.
This article generates every protein-level descriptor of the example
data, first from sequences, then from structures.

``` r

library(protdcal)
fasta <- system.file("extdata", "proteins.fasta", package = "protdcal")
structures <- system.file("extdata", "structures", package = "protdcal")
```

## Every descriptor of a set of sequences

The template project selects every index, group and invariant available
for the input type:

``` r

seq_proj <- file.path(tempdir(), "sequences.proj")
pdc_project_template(seq_proj, input = "fasta")
pdc_project_summary(pdc_project_read(seq_proj))
#> ProtDCal project: 13248 descriptors (18 indices x 32 groups x 23 invariants, modifier NO)
#> Needs structures (PDB): no
#> Index families: property 15, sequence_thermo 3
```

`drop_trivial = TRUE` removes the columns that carry no information
about these proteins: those without any defined value (for example a
residue-type group absent from every protein) and those with the same
value for every protein.

``` r

x <- pdc_calculate(fasta, project = seq_proj, drop_trivial = TRUE)
dim(x)
#> [1]   20 6877
length(attr(x, "trivial"))
#> [1] 6372
head(attr(x, "trivial"))
#> [1] "Mw_NO_ALA_Ar" "Mw_NO_ALA_P2" "Mw_NO_ALA_P3" "Mw_NO_ALA_M"  "Mw_NO_ALA_G" 
#> [6] "Mw_NO_ALA_V"
```

`Mw_NO_ALA_Ar`, for example, is the mean molar weight of the alanines:
the same in every protein that has one. Which columns are trivial
depends on the proteins calculated together: a group of tryptophans is
empty for a set without tryptophan, and informative for another set.
Decide on the columns with the training proteins, and calculate exactly
those for new proteins (see [Feature sets for
inference](https://ruizblanco.github.io/r-protdcal/articles/feature-sets.md)).

## Several modifiers

A project has one modifier. The modifiers mix each residue’s value with
its neighbours along the chain, so they capture sequence order; to
include several, calculate the project once per modifier and join the
tables. The tags carry the modifier, so the column names do not collide:

``` r

base <- pdc_project_read(seq_proj)
with_modifier <- function(m) {
  p <- pdc_project(indices = base$indices, groups = c("PRT", "NPR", "PLR", "ARM"),
                   invariants = c("N1", "Ar", "V", "MX", "MN"), modifier = m)
  pdc_calculate(fasta, project = p, drop_trivial = TRUE)
}
parts <- lapply(c("NO", "AC1", "AC2", "AC3"), with_modifier)
features <- Reduce(function(a, b) merge(a, b, by = "id", sort = FALSE), parts)
dim(features)
#> [1]   20 1416
```

## Every descriptor of a set of structures

With structures, the template adds the structural and thermodynamic
indices, the contact indices, the structure groups (helices, sheets,
turns, coil, surface and core) and the energy functions:

``` r

pdb_proj <- file.path(tempdir(), "structures.proj")
pdc_project_template(pdb_proj, input = "pdb")
pdc_project_summary(pdc_project_read(pdb_proj))
#> ProtDCal project: 44581 descriptors (51 indices, 17 weighted x 38 groups x 23 invariants, modifier NO, plus 7 functions)
#> Needs structures (PDB): yes
#> Index families: contact 17, property 15, sequence_thermo 3, structure_thermo 10, topographic 6
```

``` r

y <- pdc_calculate(structures, project = pdb_proj, drop_trivial = TRUE)
dim(y)
#> [1]     5 31633
y[, c("id", "DGfold", "ln(kf)")]
#>         id    DGfold   ln(kf)
#> 1 1CSP.pdb -17.93380 5.067673
#> 2 1ENH.pdb -17.85844 9.981640
#> 3 1SHG.pdb -16.20329 5.354867
#> 4 1UBQ.pdb -19.55868 5.227779
#> 5 2CI2.pdb -17.28720 5.884710
```

The template uses each contact index once, unweighted (`wNc(None)`).
Each added weight, a residue property such as `wNc(HP)`, multiplies the
descriptors of that index again; add the weights that make sense for the
task (see [Structures and energy
functions](https://ruizblanco.github.io/r-protdcal/articles/structures.md)).

## Large data sets

- **Parallel workers.** `workers` calculates the proteins in parallel R
  processes on the same machine; the result is the same as with one
  worker.

  ``` r

  x <- pdc_calculate("my_proteins.fasta", project = seq_proj, workers = 8)
  ```

- **Time.** Sequence descriptors take milliseconds per protein.
  Structures take longer, dominated by the surface areas and the contact
  indices; the cliquishness `wCLQ` is the slowest index, and its time
  grows with the number of contacts per residue (set by `s_cont`).
  Comment it out of the project if it is not needed.

- **Size.** Ten thousand proteins times forty thousand descriptors is a
  table of 400 million numbers (3.2 GB). Reduce the groups and
  invariants before the proteins, calculate in batches of files, and
  keep each batch with
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) or as CSV:

  ``` r

  files <- list.files("pdb", full.names = TRUE)
  batches <- split(files, ceiling(seq_along(files) / 500))
  for (i in seq_along(batches)) {
    b <- pdc_calculate(batches[[i]], project = pdb_proj, workers = 8)
    saveRDS(b, sprintf("features-%03d.rds", i))
  }
  ```

  Remove trivial columns after joining the batches, with
  [`pdc_trivial_columns()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_trivial_columns.md),
  so that the decision uses every protein.

- **Undefined values.** A descriptor that cannot be computed for a
  protein (an empty group, a variance of one value) is `NA`.

## Next steps

Filter and model the table with the tools of your choice, then freeze
the selected columns to calculate them for new proteins: [Feature sets
for
inference](https://ruizblanco.github.io/r-protdcal/articles/feature-sets.md).
