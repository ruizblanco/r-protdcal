# Custom properties and groups

The built-in indices and groups cover the common residue properties and
residue classes. Any other residue scale can be added as an index, and
any region of the chain as a group; they then combine with every
modifier, group, invariant and contact index like the built-in ones.

``` r

library(protdcal)
fasta <- system.file("extdata", "proteins.fasta", package = "protdcal")
structures <- system.file("extdata", "structures", package = "protdcal")
```

## Custom properties

A custom property is a named vector of 20 values, named by one- or
three-letter residue codes. Its name is used as an index in tags. As a
check, the Kyte-Doolittle scale given as a custom property reproduces
the built-in `HP`:

``` r

kd <- c(A = 1.8, R = -4.5, N = -3.5, D = -3.5, C = 2.5, Q = -3.5, E = -3.5, G = -0.4,
        H = -3.2, I = 4.5, L = 3.8, K = -3.9, M = 1.9, F = 2.8, P = -1.6, S = -0.8,
        T = -0.7, W = -0.9, Y = -1.3, V = 4.2)
charge <- c(A = 0, R = 1, N = 0, D = -1, C = 0, Q = 0, E = -1, G = 0, H = 0, I = 0,
            L = 0, K = 1, M = 0, F = 0, P = 0, S = 0, T = 0, W = 0, Y = 0, V = 0)
x <- pdc_calculate(fasta, c("HP_NO_PRT_Ar", "KD_NO_PRT_Ar", "charge_NO_PRT_N1", "charge_AC1_PRT_N1"),
                   properties = list(KD = kd, charge = charge))
head(x)
#>       id HP_NO_PRT_Ar KD_NO_PRT_Ar charge_NO_PRT_N1 charge_AC1_PRT_N1
#> 1 1UBQ_A  -0.48947368  -0.48947368                0                -4
#> 2 2CI2_I  -0.07230769  -0.07230769               -1                -2
#> 3 1CSP_A  -0.33731343  -0.33731343               -6                 0
#> 4 1SHG_A  -0.63508772  -0.63508772                1                -6
#> 5 1ENH_A  -1.21296296  -1.21296296                7                 4
#> 6 1K9Q_A  -0.94500000  -0.94500000               -2                 4
```

`charge_NO_PRT_N1` is the net charge of the side chains at neutral pH;
`charge_AC1_PRT_N1` sums the products of the charges of neighbouring
residues, negative when opposite charges alternate along the chain.

Property names start with a letter, contain only letters and digits, and
differ from the names of the built-in indices; the same rule holds for
the names of custom groups.

### Property files

Scales kept in a spreadsheet are read with
[`pdc_read_properties()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_read_properties.md),
either with one residue per line or with one property per line; the path
can also be given directly to `properties`:

``` r

path <- file.path(tempdir(), "scales.csv")
writeLines(c("residue,KD,charge",
             paste(names(kd), kd, charge, sep = ",")), path)
props <- pdc_read_properties(path)
names(props)
#> [1] "KD"     "charge"
pdc_calculate(fasta, "charge_NO_PRT_N1", properties = path)[1:3, ]
#>       id charge_NO_PRT_N1
#> 1 1UBQ_A                0
#> 2 2CI2_I               -1
#> 3 1CSP_A               -6
```

### Custom properties as contact weights

A custom property can weight the contact indices of structures:
`wNc(charge)` sums the products of the charges of the residues in
contact, negative when salt bridges dominate:

``` r

pdc_calculate(structures, c("wNc(None)_NO_PRT_N1", "wNc(charge)_NO_PRT_N1"),
              properties = list(charge = charge))
#>         id wNc(None)_NO_PRT_N1 wNc(charge)_NO_PRT_N1
#> 1 1CSP.pdb                 165                    -3
#> 2 1ENH.pdb                  63                    -4
#> 3 1SHG.pdb                 140                    -3
#> 4 1UBQ.pdb                 151                     3
#> 5 2CI2.pdb                 124                    -1
```

## Custom groups

A custom group is a set of ranges of sequence positions, given as
`c(from, to)` or as a two-column matrix for several ranges. The same
positions are used for every protein, so custom groups suit aligned
sets: the variants of one protein, or a family whose domains start at
the same position.

``` r

groups <- list(nterm = c(1, 20), cterm = c(31, 40), ends = rbind(c(1, 10), c(31, 40)))
pdc_calculate(fasta, c("HP_NO_nterm_Ar", "HP_NO_cterm_Ar", "HP_NO_ends_Ar"), groups = groups)[1:5, ]
#>       id HP_NO_nterm_Ar HP_NO_cterm_Ar HP_NO_ends_Ar
#> 1 1UBQ_A          0.290          -2.05        -0.625
#> 2 2CI2_I         -0.775           2.20         0.810
#> 3 1CSP_A         -0.080          -0.41        -0.375
#> 4 1SHG_A         -0.600          -1.74        -0.675
#> 5 1ENH_A         -1.325          -0.46        -0.995
```

Positions beyond the last residue of a protein are left out; a group
with no residue in a protein gives `NA`. For structures, positions count
the residues of the file in order.

## In projects and project files

[`pdc_project()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
takes custom properties and groups like
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md);
list their names among the indices and groups:

``` r

proj <- pdc_project(indices = c("HP", "charge"), groups = c("PRT", "nterm"),
                    invariants = c("N1", "Ar"), properties = list(charge = charge),
                    custom_groups = list(nterm = c(1, 20)))
pdc_project_descriptors(proj)
#> [1] "HP_NO_PRT_N1"       "HP_NO_PRT_Ar"       "HP_NO_nterm_N1"    
#> [4] "HP_NO_nterm_Ar"     "charge_NO_PRT_N1"   "charge_NO_PRT_Ar"  
#> [7] "charge_NO_nterm_N1" "charge_NO_nterm_Ar"
```

A project file defines them in sections `property NAME:` and
`group NAME:` (see [Project
files](https://ruizblanco.github.io/r-protdcal/articles/project-files.md));
written with
[`pdc_project_write()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md),
the project keeps them:

``` r

path <- file.path(tempdir(), "custom.proj")
pdc_project_write(proj, path, dialect = "annotated")
cat(tail(readLines(path), 8), sep = "\n")
#>   S = 0
#>   T = 0
#>   W = 0
#>   Y = 0
#>   V = 0
#> 
#> group nterm:
#>   1-20
```

Custom properties and groups travel with a feature set (see [Feature
sets for
inference](https://ruizblanco.github.io/r-protdcal/articles/feature-sets.md)),
so new proteins are calculated with the same values.
