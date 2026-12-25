# Getting started with protdcal

protdcal turns protein sequences and 3D structures into tables of
numerical descriptors: one row per protein, one column per descriptor,
ready to be used as features in machine learning, QSAR or statistical
models.

``` r

library(protdcal)
```

## How a descriptor is built

Every descriptor is computed in four steps, and its name, the *tag*
`INDEX_MODIFIER_GROUP_INVARIANT`, lists them:

1.  **Index.** One value per residue: a residue property such as the
    hydrophobicity `HP` or the molar weight `Mw`, a thermodynamic
    quantity such as the electrostatic energy `DGel`, or a structural
    quantity such as the contact number `wNc`.
2.  **Modifier.** Optionally mixes each residue’s value with those of
    its neighbours along the chain: `NO` (none), `AC2` (autocorrelation
    at distance 2), `GR1`, `KH3`, `IB`, `ES`.
3.  **Group.** The residues the descriptor looks at: the whole protein
    (`PRT`), the non-polar residues (`NPR`), the residues of helices
    (`HEX`), the alanines (`ALA`), a range of positions you define, …
4.  **Invariant.** Turns the values of the group into one number: the
    sum (`N1`), the mean (`Ar`), the variance (`V`), the maximum (`MX`),
    the information content in 50 bins (`MI50`), …

`HP_AC2_NPR_Ar` is therefore the mean, over the non-polar residues, of
the hydrophobicity autocorrelated at distance 2.
[`pdc_parse_descriptors()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
reads a tag the same way:

``` r

pdc_parse_descriptors("HP_AC2_NPR_Ar")[, c("index", "modifier", "modifier_parameter", "group", "invariant")]
#>   index modifier modifier_parameter group invariant
#> 1    HP       AC                  2   NPR        Ar
```

## Example data

The package ships a small data set, used throughout these articles:

- `proteins.fasta`: 20 sequences of small single-domain proteins (40 to
  76 residues), the chains of PDB entries with measured folding rates,
  named by PDB identifier and chain (`1UBQ_A`, …);
- `structures/`: five PDB entries of well-studied folding models:
  ubiquitin (1UBQ), chymotrypsin inhibitor 2 (2CI2), the cold shock
  protein CspB (1CSP), the α-spectrin SH3 domain (1SHG) and the
  engrailed homeodomain (1ENH).

``` r

fasta <- system.file("extdata", "proteins.fasta", package = "protdcal")
structures <- system.file("extdata", "structures", package = "protdcal")
seqs <- pdc_read_fasta(fasta)
head(nchar(seqs))
#> 1UBQ_A 2CI2_I 1CSP_A 1SHG_A 1ENH_A 1K9Q_A 
#>     76     65     67     57     54     40
```

## A first calculation

[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
takes the proteins and the descriptors. Proteins can be a named
character vector of sequences, FASTA or PDB files, or directories that
contain them.

``` r

pdc_calculate(fasta, c("Mw_NO_PRT_N1", "HP_NO_PRT_Ar", "HP_AC2_NPR_Ar"))[1:5, ]
#>       id Mw_NO_PRT_N1 HP_NO_PRT_Ar HP_AC2_NPR_Ar
#> 1 1UBQ_A         8537  -0.48947368    -0.7794118
#> 2 2CI2_I         7374  -0.07230769    -3.1928571
#> 3 1CSP_A         7339  -0.33731343    -0.9413889
#> 4 1SHG_A         6660  -0.63508772     0.5764000
#> 5 1ENH_A         6581  -1.21296296    -1.3105263
```

The same call works for structures. Structural descriptors, such as the
number of contacts `wNc` or the buried area `DA`, need coordinates:

``` r

pdc_calculate(structures, c("HP_NO_PRT_Ar", "wNc(None)_NO_PRT_Ar", "DA_NO_PRT_N1"))
#>         id HP_NO_PRT_Ar wNc(None)_NO_PRT_Ar DA_NO_PRT_N1
#> 1 1CSP.pdb  -0.33731343            2.462687   -10722.883
#> 2 1ENH.pdb  -1.21296296            1.166667    -9837.246
#> 3 1SHG.pdb  -0.63508772            2.456140    -9830.689
#> 4 1UBQ.pdb  -0.48947368            1.986842   -13029.847
#> 5 2CI2.pdb  -0.07230769            1.907692   -10796.195
```

Structures are named by their file. Only the `ATOM` records of the first
model are read; waters and ligands are ignored.

## Finding the building blocks

[`pdc_catalog()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
lists the indices, modifiers, groups, invariants and contact weights
with their meaning; `structure` tells which ones need a structure.

``` r

idx <- pdc_catalog("index")
head(idx[, c("id", "family", "structure", "description")], 12)
#>     id   family structure                     description
#> 1   Mw property     FALSE                    Molar weight
#> 2   HP property     FALSE   Kyte-Doolittle hydrophobicity
#> 3   IP property     FALSE               Isoelectric point
#> 4  ECI property     FALSE         Electronic charge index
#> 5   Z1 property     FALSE      z-scale 1 (hydrophilicity)
#> 6   Z2 property     FALSE     z-scale 2 (steric features)
#> 7   Z3 property     FALSE z-scale 3 (electronic features)
#> 8  ISA property     FALSE          Isotropic surface area
#> 9   Ap property     FALSE     Ap (undocumented in the SI)
#> 10  Pa property     FALSE   Levitt alpha-helix propensity
#> 11  Pb property     FALSE    Levitt beta-sheet propensity
#> 12  Pt property     FALSE     Levitt beta-turn propensity
table(idx$family)
#> 
#>          contact         property  sequence_thermo structure_thermo 
#>               17               15                3               10 
#>      topographic 
#>                6
```

## Where to go next

The first use of protdcal in a new project is usually a broad one:
compute many descriptors, then let the data and the model decide which
ones matter. The articles below follow that path.

| I want to | Article |
|----|----|
| understand and edit a project file, the list of what to compute | [Project files](https://ruizblanco.github.io/r-protdcal/articles/project-files.md) |
| compute every protein-level descriptor of a data set | [Protein-level features at scale](https://ruizblanco.github.io/r-protdcal/articles/protein-features.md) |
| compute descriptors of each residue, for residue-level models | [Residue-level features](https://ruizblanco.github.io/r-protdcal/articles/residue-features.md) |
| use 3D structures: contacts, areas, energies, folding free energy | [Structures and energy functions](https://ruizblanco.github.io/r-protdcal/articles/structures.md) |
| compute exactly the selected features for new proteins | [Feature sets for inference](https://ruizblanco.github.io/r-protdcal/articles/feature-sets.md) |
| add my own residue scales and regions | [Custom properties and groups](https://ruizblanco.github.io/r-protdcal/articles/custom-properties-groups.md) |

The formula and meaning of every descriptor are in the [descriptor
reference](https://ruizblanco.github.io/r-protdcal/articles/descriptors.html)
of the package website. The values of ProtDCal 4 itself can be
reproduced with the JAR engine,
[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md),
from the companion package protdcaljar; see
[`?pdc_engine_r`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
for what distinguishes the two engines.

## Citation

`citation("protdcal")` lists the papers to cite: the ProtDCal paper, and
the papers of the energy functions when you use them.
