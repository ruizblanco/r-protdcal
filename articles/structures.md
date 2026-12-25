# Structures and energy functions

A 3D structure gives protdcal much more to describe than a sequence: the
surface of each residue, its contacts, its backbone angles, its
energies, and the secondary structure. This article shows the structural
descriptors and the free-energy functions computed from them.

``` r

library(protdcal)
structures <- system.file("extdata", "structures", package = "protdcal")
list.files(structures)
#> [1] "1CSP.pdb" "1ENH.pdb" "1SHG.pdb" "1UBQ.pdb" "2CI2.pdb"
```

## What is read from a PDB file

The `ATOM` records of the first model; waters, ligands and other
`HETATM` records are ignored; of alternate locations, the first one
listed. Every chain is part of the protein. The `HELIX`, `SHEET` and
`TURN` records define the structure groups `HEX`, `SHT` and `TRN`; the
residues in none of them form `RCL` (coil). The protein is named by its
file.

## Structural indices

``` r

idx <- pdc_catalog("index")
idx[idx$structure, c("id", "family", "description")]
#>        id           family
#> 19 DGc(F) structure_thermo
#> 20  Gw(F) structure_thermo
#> 21  Gs(F) structure_thermo
#> 22   W(F) structure_thermo
#> 23    DGs structure_thermo
#> 24    HBd structure_thermo
#> 25   DGel structure_thermo
#> 26    DGw structure_thermo
#> 27   DGLJ structure_thermo
#> 28  DGtor structure_thermo
#> 29      A      topographic
#> 30     DA      topographic
#> 31   DAnp      topographic
#> 32   lnFD      topographic
#> 33    Phi      topographic
#> 34    Psi      topographic
#> 35    wSp          contact
#> 36    wR2          contact
#> 37  wDHBd          contact
#> 38    wNc          contact
#> 39   wFLC          contact
#> 40   wNLC          contact
#> 41    wCO          contact
#> 42   wLCO          contact
#> 43  wRWCO          contact
#> 44   wCTP          contact
#> 45   wCLQ          contact
#> 46  wPsiH          contact
#> 47  wPsiS          contact
#> 48  wPsiI          contact
#> 49  wPhiH          contact
#> 50  wPhiS          contact
#> 51  wPhiI          contact
#> 55    wRG             <NA>
#>                                                         description
#> 19 Configurational free energy of folding (residue share of DGconf)
#> 20               Free energy of the first water shell, folded state
#> 21                            Interfacial free energy, folded state
#> 22         Number of water molecules near the residue, folded state
#> 23                     Interfacial free energy change Gs(F) - Gs(U)
#> 24                                Number of backbone hydrogen bonds
#> 25                           Electrostatic free energy contribution
#> 26                                   Water-shell free energy change
#> 27                                       Lennard-Jones contribution
#> 28                                       Backbone torsion potential
#> 29                                  Solvent accessible surface area
#> 30                                          Buried area A(F) - A(U)
#> 31                                            Buried non-polar area
#> 32                                  Logarithm of the folding degree
#> 33                                               Dihedral angle phi
#> 34                                               Dihedral angle psi
#> 35                          Solvent accessibility (surface residue)
#> 36                          Squared radius from the weighted centre
#> 37                               Deficit of backbone hydrogen bonds
#> 38                                               Number of contacts
#> 39                                       Fraction of local contacts
#> 40                                         Number of local contacts
#> 41                                           Relative contact order
#> 42                                              Local contact order
#> 43                                       Residue-wise contact order
#> 44                                         Chain topology parameter
#> 45                                                     Cliquishness
#> 46                                             Helix-like psi angle
#> 47                                             Sheet-like psi angle
#> 48                                              Irregular psi angle
#> 49                                             Helix-like phi angle
#> 50                                             Sheet-like phi angle
#> 51                                              Irregular phi angle
#> 55      Listed in the ProtDCal 4 help; calculated by neither engine
```

Three families:

- **Thermodynamic indices** (`structure_thermo`): residue shares of the
  folding free energy: electrostatics `DGel`, Lennard-Jones contacts
  `DGLJ`, backbone torsions `DGtor`, the water shell `Gw(F)` and `DGw`,
  the surface `Gs(F)` and `DGs`, the configurational entropy `DGc(F)`,
  and the backbone hydrogen bonds `HBd`.
- **Topographic indices** (`topographic`): accessible area `A`, buried
  area `DA` and buried non-polar area `DAnp`, the folding degree `lnFD`,
  and the backbone angles `Phi` and `Psi`.
- **Contact indices** (`contact`, names starting with `w`): number of
  contacts `wNc`, contact order `wCO`, local contacts `wNLC`,
  cliquishness `wCLQ`, the secondary-structure classes of the backbone
  angles (`wPhiH`, `wPsiS`, …) and others.

## Weighted contact indices

A contact index counts or sums over the residues in contact with each
residue: two residues are in contact when they are at least `t_cont`
positions apart in the chain and their Cα atoms at most `s_cont` Å apart
(4 and 8 by default). A weight multiplies each contact by a property of
the two residues: `wNc(None)` counts contacts, `wNc(HP)` sums the
products of the hydrophobicities of the residues in contact, which is
large for a hydrophobic core.

``` r

pdc_calculate(structures, c("wNc(None)_NO_PRT_Ar", "wNc(HP)_NO_PRT_Ar", "wNc(HP)_NO_SHT_Ar", "wCO(None)_NO_PRT_N1"))
#>         id wNc(None)_NO_PRT_Ar wNc(HP)_NO_PRT_Ar wNc(HP)_NO_SHT_Ar
#> 1 1CSP.pdb            2.462687         0.9046269          1.879091
#> 2 1ENH.pdb            1.166667         1.7155556                NA
#> 3 1SHG.pdb            2.456140        -0.7505263          2.060192
#> 4 1UBQ.pdb            1.986842         0.7792105          1.845606
#> 5 2CI2.pdb            1.907692         0.3672308          1.062045
#>   wCO(None)_NO_PRT_N1
#> 1          0.01492537
#> 2          0.01851852
#> 3          0.01754386
#> 4          0.01315789
#> 5          0.01538462
```

The weights are the residue properties (`HP`, `Mw`, `ECI`, the z-scales,
…), the topological distance `TopDist`, and any custom property
(`pdc_catalog("weight")`).

## Structure groups

`HEX`, `SHT`, `TRN` and `RCL` follow the secondary structure of the
file. `SUP<p>` and `INT<p>` hold the surface and the core residues: a
residue is on the surface when its accessible area exceeds `p` % of its
area in the unfolded state.

``` r

pdc_calculate(structures, c("HP_NO_SUP25_Ar", "HP_NO_INT25_Ar", "DGel_NO_HEX_N1", "DGel_NO_SHT_N1"))
#>         id HP_NO_SUP25_Ar HP_NO_INT25_Ar DGel_NO_HEX_N1 DGel_NO_SHT_N1
#> 1 1CSP.pdb     -1.7102564      1.5750000       -16.4751      -316.4312
#> 2 1ENH.pdb     -2.2548387      0.1913043      -976.0789             NA
#> 3 1SHG.pdb     -2.1862069      0.9714286             NA      -252.3721
#> 4 1UBQ.pdb     -1.9613636      1.5343750      -296.6091      -475.0861
#> 5 2CI2.pdb     -0.9170732      1.3708333      -181.6603      -247.2455
```

## Energy functions

The functions of a project give one value per protein, in kJ/mol except
`ln(kf)`:

| Function | Meaning |
|----|----|
| `DGconf` | configurational free energy: the entropy lost by the chain on folding |
| `DGwat` | solvent free energy: hydrophobic effect of the buried non-polar area and the water shell |
| `DGHBd` | cost of the buried backbone N-H and O left without a hydrogen bond |
| `DGpack` | packing: Lennard-Jones contacts, electrostatics, torsions and `DGHBd` |
| `DGfold` | folding free energy, from `DGpack`, `DGconf` and `DGwat` (Ruiz-Blanco et al. 2013) |
| `DGscr` | score of structural models of the same protein: the lowest is the most native-like (Ruiz-Blanco et al. 2014) |
| `ln(kf)` | natural logarithm of the folding rate constant (Ruiz-Blanco et al. 2015) |

``` r

proj <- pdc_project(indices = "HP", functions = c("DGconf", "DGwat", "DGHBd", "DGpack", "DGfold", "DGscr", "ln(kf)"),
                    input = "pdb")
energies <- pdc_calculate(structures, project = proj)
energies[, -2]
#>         id   DGconf     DGwat  DGHBd    DGpack    DGfold     DGscr   ln(kf)
#> 1 1CSP.pdb 303.4933 -313.3682 84.939 -2615.676 -17.93380 -324.2546 5.067673
#> 2 1ENH.pdb 252.8639 -275.1645 38.075 -2754.068 -17.85844 -286.6269 9.981640
#> 3 1SHG.pdb 253.5269 -282.7143 79.080 -2443.127 -16.20329 -292.8826 5.354867
#> 4 1UBQ.pdb 356.0315 -384.0143 64.436 -3234.151 -19.55868 -397.4748 5.227779
#> 5 2CI2.pdb 297.7236 -307.7135 73.223 -2461.766 -17.28720 -317.9593 5.884710
```

The weights of these functions are fitted to the R engine’s own energy
terms: the energy factors to all-atom force-field energies, the weights
of `DGfold` and `ln(kf)` to measured folding free energies and folding
rates. They are listed, with every other constant of the R engine, by
[`pdc_constants()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md);
each result records the version of the constants it was computed with.

``` r

k <- pdc_constants()
k[startsWith(k$constant, "functions/"), c("constant", "value", "unit")]
#>                constant                         value         unit
#> 48        functions/knp                       0.04648 kJ/(mol A^2)
#> 49 functions/dgscr_pack                      0.004162             
#> 50  functions/dgfold_w1                      0.004162             
#> 51  functions/dgfold_w2                      -0.05242             
#> 52  functions/dgfold_w3                        -7.565       kJ/mol
#> 53       functions/lnkf 11.19, -439.70, 421.50, 25.45
```

## Settings

The settings of a project or of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
change the definitions of the structural descriptors:

``` r

pdc_calculate(structures, "wNc(None)_NO_PRT_Ar", settings = list(s_cont = 6))
#>         id wNc(None)_NO_PRT_Ar
#> 1 1CSP.pdb           1.1940299
#> 2 1ENH.pdb           0.1666667
#> 3 1SHG.pdb           1.1228070
#> 4 1UBQ.pdb           0.7763158
#> 5 2CI2.pdb           0.8153846
```

| Setting | Effect |
|----|----|
| `t_cont`, `s_cont` | the contact definition of the contact indices |
| `percent_area` | the surface threshold of `wSp` |
| `dHSG` | the distance of the residues whose waters count in `W(F)`, `Gw(F)` and `DGw` |

## Scoring structural models

`DGscr` ranks alternative models of one protein, such as the outputs of
a structure predictor or the frames of a simulation: compute it for
every model and keep the lowest.

``` r

models <- list.files("models_of_my_protein", pattern = "pdb$", full.names = TRUE)
s <- pdc_calculate(models, project = pdc_project("HP", functions = "DGscr", input = "pdb"), workers = 4)
s[order(s$DGscr), c("id", "DGscr")]
```
