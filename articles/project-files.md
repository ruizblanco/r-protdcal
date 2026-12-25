# Project files

A project describes a whole family of descriptors at once: every
combination of a list of indices, a list of groups and a list of
invariants, with one modifier, plus the energy functions of structures.
It is the convenient way to ask for hundreds or thousands of
descriptors, and it can be kept as a text file (`.proj`) next to the
data.

``` r

library(protdcal)
fasta <- system.file("extdata", "proteins.fasta", package = "protdcal")
```

## Start from the template

[`pdc_project_template()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
writes a project with every option available for the input type
(`"fasta"` or `"pdb"`), each line commented with its meaning:

``` r

path <- file.path(tempdir(), "my.proj")
pdc_project_template(path, input = "fasta")
template <- readLines(path)
cat(template[grep("^indices:", template) + 0:6], sep = "\n")
#> indices:
#>   Mw           # Molar weight
#>   HP           # Kyte-Doolittle hydrophobicity
#>   IP           # Isoelectric point
#>   ECI          # Electronic charge index
#>   Z1           # z-scale 1 (hydrophilicity)
#>   Z2           # z-scale 2 (steric features)
```

Open the file in any text editor and delete the lines you do not want,
or comment them out with `#`. Then check what the file asks for before
running it:

``` r

project <- pdc_project_read(path)
pdc_project_summary(project)
#> ProtDCal project: 13248 descriptors (18 indices x 32 groups x 23 invariants, modifier NO)
#> Needs structures (PDB): no
#> Index families: property 15, sequence_thermo 3
```

and calculate:

``` r

x <- pdc_calculate(fasta, project = path)
dim(x)
#> [1]    20 13249
```

## Anatomy of a project file

A project file is a list of sections. Each section starts with a header
that ends in a colon; items follow one per line or separated by commas;
`#` starts a comment.

| Section | Content |
|----|----|
| `indices:` | residue indices; contact indices (names starting with `w`) take a weight in parentheses: `wNc(None)`, `wNc(HP)` |
| `groups:` | groups of residues (`PRT`, `NPR`, `ALA`, `HEX`, `SUP5`, …) |
| `invariants:` | aggregations (`N1`, `Ar`, `V`, `MI50`, …) |
| `modifier:` | one modifier for the whole project (`NO`, `AC2`, …) |
| `functions:` | energy functions of structures (`DGfold`, `ln(kf)`, …) |
| `parameters:` | numerical settings, `name = value` |
| `options:` | output options, `name = value` |
| `property NAME:` | a custom residue property: 20 values `A = ..., R = ...`; list `NAME` under `indices:` |
| `group NAME:` | a custom group: ranges of positions such as `1-20`; list `NAME` under `groups:` |
| `directory:` | input folder, used only by ProtDCal 4 itself |

The number of descriptors is the product of the three lists (each weight
of a contact index counts as an index), plus the functions. This product
grows fast: the full template for sequences asks for 13,248 descriptors.
The groups and invariants are the main levers to keep a project to a
useful size.

The parameters:

| Parameter | Meaning | Default |
|----|----|----|
| `t_cont` | smallest separation along the chain of two residues in contact | 4 |
| `s_cont` | largest distance of the Cα atoms of two residues in contact (Å) | 8 |
| `percent_area` | surface percentage that makes a residue superficial, for `wSp` | 5 |
| `dHSG` | distance (Å) of the residues whose waters are counted by the water indices | 9.4 |
| `bins` | bins of the information invariants `MI`, `SI`, `TI` | 50 |
| `n` | kept for ProtDCal 4 projects; no descriptor uses it | 3 |

and the options: `decimals` (-1 keeps every digit), `geometric_zero` and
`harmonic_zero` (how zeros enter the geometric and harmonic means),
`input` (`fasta` or `pdb`) and `output_order` (`true`: columns ordered
by index; `false`: by group). The groups `INT` and `SUP` carry their own
surface percentage in the tag (`SUP5`, `INT25`).

## A project written by hand

A small project with a custom property and a custom group, written as a
file:

``` r

writeLines(c(
  "indices:",
  "  HP, Mw",
  "  charge          # custom property, defined below",
  "groups:",
  "  PRT",
  "  nterm           # custom group, defined below",
  "invariants:",
  "  N1, Ar",
  "modifier:",
  "  AC2",
  "property charge:",
  "  A = 0, R = 1, N = 0, D = -1, C = 0, Q = 0, E = -1, G = 0, H = 0, I = 0,",
  "  L = 0, K = 1, M = 0, F = 0, P = 0, S = 0, T = 0, W = 0, Y = 0, V = 0",
  "group nterm:",
  "  1-20"), path)
project <- pdc_project_read(path)
pdc_project_summary(project)
#> ProtDCal project: 12 descriptors (3 indices x 2 groups x 2 invariants, modifier AC2)
#> Needs structures (PDB): no
#> Index families: custom 1, property 2
pdc_project_descriptors(project)
#>  [1] "HP_AC2_PRT_N1"       "HP_AC2_PRT_Ar"       "HP_AC2_nterm_N1"    
#>  [4] "HP_AC2_nterm_Ar"     "Mw_AC2_PRT_N1"       "Mw_AC2_PRT_Ar"      
#>  [7] "Mw_AC2_nterm_N1"     "Mw_AC2_nterm_Ar"     "charge_AC2_PRT_N1"  
#> [10] "charge_AC2_PRT_Ar"   "charge_AC2_nterm_N1" "charge_AC2_nterm_Ar"
```

## The same in R

[`pdc_project()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
builds the same object directly, which is convenient for generating
projects in code:

``` r

project <- pdc_project(indices = c("HP", "Mw", "Z1", "Z2", "Z3"),
                       groups = c("PRT", "NPR", "PLR"),
                       invariants = c("N1", "Ar", "V", "MX", "MN"),
                       modifier = "AC1")
pdc_project_summary(project)
#> ProtDCal project: 75 descriptors (5 indices x 3 groups x 5 invariants, modifier AC1)
#> Needs structures (PDB): no
#> Index families: property 5
```

A project has one modifier. To explore several, build one project per
modifier and join the results by `id`:

``` r

modifiers <- c("NO", "AC1", "AC2", "GR1")
parts <- lapply(modifiers, function(m) {
  p <- pdc_project(indices = c("HP", "Mw"), groups = "PRT", invariants = c("N1", "Ar"), modifier = m)
  pdc_calculate(fasta, project = p)
})
features <- Reduce(function(a, b) merge(a, b, by = "id", sort = FALSE), parts)
dim(features)
#> [1] 20 17
```

## Saving and exchanging projects

[`pdc_project_write()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
saves a project, either in the annotated dialect shown above or in the
strict format that ProtDCal 4 reads:

``` r

pdc_project_write(project, file.path(tempdir(), "annotated.proj"), dialect = "annotated")
pdc_project_write(project, file.path(tempdir(), "protdcal4.proj"), dialect = "protdcal4")
cat(readLines(file.path(tempdir(), "protdcal4.proj")), sep = "\n")
#> directory:
#> input
#> indices:
#> HP,Mw,Z1,Z2,Z3,
#> groups:
#> PRT,NPR,PLR,
#> invariants:
#> N1,Ar,V,MX,MN,
#> parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):
#> 4.0,8.0,5.0,9.4,3.0,50,1,3
#> options(decimals,geometricMeanType,harmonicMeanType,windexID,datasetType,outputOrder):
#> -1,0,0,0,fasta,true
```

[`pdc_project_read()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
reads both, including the `.proj` files written by ProtDCal 4.

A descriptor list (`.idl`) is the other kind of file: an exact list of
tags, one per line, with no combinatorial expansion.
[`pdc_project_to_idl()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
writes the tags of a project;
[`pdc_idl_write()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
and
[`pdc_idl_read()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
write and read any list of tags:

``` r

idl <- file.path(tempdir(), "selected.idl")
pdc_idl_write(c("HP_AC1_PRT_N1", "Mw_AC1_NPR_Ar"), idl)
tags <- pdc_idl_read(idl)
pdc_calculate(fasta, tags)[1:3, ]
#>       id HP_AC1_PRT_N1 Mw_AC1_NPR_Ar
#> 1 1UBQ_A       -143.18      22580.29
#> 2 2CI2_I       -115.16      23497.11
#> 3 1CSP_A       -158.88      22031.50
```

For a model, prefer a feature set
([`pdc_freeze()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_freeze.md),
see [Feature sets for
inference](https://ruizblanco.github.io/r-protdcal/articles/feature-sets.md)):
it records the tags together with their custom properties, groups,
settings and engine.
