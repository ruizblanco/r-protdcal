# Residue-level features

Some tasks describe residues rather than proteins: predicting binding,
catalytic or post-translationally modified sites, disorder, or the
effect of a mutation. For these, protdcal returns the value of every
index at every residue, after the modifier: one row per residue, one
column per index.

``` r

library(protdcal)
fasta <- system.file("extdata", "proteins.fasta", package = "protdcal")
structures <- system.file("extdata", "structures", package = "protdcal")
```

## Residue values

`residues = TRUE` keeps the residue values behind the descriptors;
[`pdc_residues()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
returns them as a table:

``` r

x <- pdc_calculate(fasta, c("HP_NO_PRT_N1", "HP_AC2_PRT_N1"), residues = TRUE)
r <- pdc_residues(x)
head(r)
#>       id chain position number icode residue HP_NO HP_AC2
#> 1 1UBQ_A              1     NA             M   1.9   8.55
#> 2 1UBQ_A              2     NA             Q  -3.5  -9.80
#> 3 1UBQ_A              3     NA             I   4.5  27.45
#> 4 1UBQ_A              4     NA             F   2.8 -20.72
#> 5 1UBQ_A              5     NA             V   4.2  15.96
#> 6 1UBQ_A              6     NA             K  -3.9 -25.74
```

The columns `id`, `chain`, `position` (the order in the chain), `number`
and `icode` (the residue number and insertion code of a PDB file) and
`residue` identify each residue; the other columns are named
`INDEX_MODIFIER`. Groups and invariants do not apply: they only
aggregate these values into protein descriptors. `HP_AC2` is the
hydrophobicity autocorrelated with the residues at distance 2, so it
describes the residue’s local environment along the chain.

## Every index at every residue

To generate residue features broadly, take every index of the template,
the smallest aggregation (`PRT`, `N1`), and the modifiers wanted; then
join the residue tables:

``` r

template <- file.path(tempdir(), "sequences.proj")
pdc_project_template(template, input = "fasta")
indices <- pdc_project_read(template)$indices

residue_values <- function(proteins, modifier, input = "fasta") {
  p <- pdc_project(indices = indices, groups = "PRT", invariants = "N1",
                   modifier = modifier, input = input)
  pdc_residues(pdc_calculate(proteins, project = p, residues = TRUE))
}
keys <- c("id", "chain", "position", "number", "icode", "residue")
parts <- lapply(c("NO", "AC1", "AC2", "GR1"), function(m) residue_values(fasta, m))
res <- Reduce(function(a, b) merge(a, b, by = keys, sort = FALSE), parts)
dim(res)
#> [1] 1207   78
names(res)[1:12]
#>  [1] "id"       "chain"    "position" "number"   "icode"    "residue" 
#>  [7] "Mw_NO"    "HP_NO"    "IP_NO"    "ECI_NO"   "Z1_NO"    "Z2_NO"
```

## Residues of structures

For structures, the structural indices add the residue’s surface area,
energies, contacts and backbone angles:

``` r

p <- pdc_project(indices = c("HP", "A", "DA", "DGel", "DGLJ", "HBd", "wNc(None)", "wNc(HP)", "lnFD", "Phi", "Psi"),
                 input = "pdb")
ubq <- pdc_residues(pdc_calculate(file.path(structures, "1UBQ.pdb"), project = p, residues = TRUE))
head(ubq[, -(4:5)])
#>         id chain position residue HP_NO      A_NO     DA_NO    DGel_NO
#> 1 1UBQ.pdb     A        1       M   1.9  54.19103 -237.0236 -11.896508
#> 2 1UBQ.pdb     A        2       Q  -3.5  78.10170 -192.5374 -43.061583
#> 3 1UBQ.pdb     A        3       I   4.5   0.00000 -240.0662  -2.363795
#> 4 1UBQ.pdb     A        4       F   2.8  57.41192 -220.1956  -3.450566
#> 5 1UBQ.pdb     A        5       V   4.2   0.00000 -211.9720  -1.213221
#> 6 1UBQ.pdb     A        6       K  -3.9 102.78211 -189.2685 -11.889921
#>     DGLJ_NO HBd_NO wNc(None)_NO wNc(HP)_NO     lnFD_NO     Phi_NO   Psi_NO
#> 1 -15.47977    0.5          3.0    -11.210 -0.02248386    0.00000 149.6288
#> 2 -18.77055    0.5          3.5      7.700 -0.02545405  -91.02019 138.2641
#> 3 -25.37631    1.0          4.5     -2.925 -0.03948305 -131.09892 163.0465
#> 4 -25.79941    1.0          4.0      7.980 -0.03492569 -115.99120 140.2260
#> 5 -25.86991    1.0          4.0     22.260 -0.03774577 -118.03026 114.2244
#> 6 -23.28892    1.0          4.0     -6.240 -0.03000969  -95.22612 127.5415
```

## Adding residue labels

The residue table joins with any residue annotation by protein, chain
and residue number. A label table usually comes from a database or from
an alignment; here a small one marks the hydrophobic patch of ubiquitin
(Leu8, Ile44, Val70), the surface by which it binds most of its
partners:

``` r

labels <- data.frame(id = "1UBQ.pdb", chain = "A", number = c(8, 44, 70),
                     site = TRUE)
train <- merge(ubq, labels, by = c("id", "chain", "number"), all.x = TRUE)
train$site <- !is.na(train$site)
table(train$site)
#> 
#> FALSE  TRUE 
#>    73     3
```

## Things to keep in mind

- `position` counts the residues of a chain in the order of the file;
  `number` is the residue number of the PDB file, which may start
  anywhere and have gaps. Join structure annotations by `number`,
  sequence annotations by `position` (for sequences, `chain` is empty
  and `number` is `NA`).
- Modifiers that look along the chain (`AC`, `GR`, `KH`) find fewer
  neighbours near the ends of a chain: the values of the first and last
  residues are built from fewer terms.
- The protein descriptors of a project and its residue values come from
  the same calculation, so a model can combine both: join the protein
  table to the residue table by `id`.
