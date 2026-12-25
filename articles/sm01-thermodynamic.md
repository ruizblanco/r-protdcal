# Thermodynamic indices of structures

The thermodynamic indices of structures estimate, residue by residue,
the contributions to the free energy of the folded protein: packing
(Lennard-Jones and electrostatic energies, torsions, hydrogen bonds),
hydration (water molecules near the surface) and the hydrophobic effect
(solvent-exposed area weighted by hydrophobicity). They need a structure
(PDB input). Like every index, they combine with modifiers, groups and
invariants: `DGel_NO_PRT_N1` is the electrostatic energy of the protein,
`DGs_NO_SUP25_Ar` the mean hydrophobic term of its exposed residues. The
project functions of [Table
SM-5](https://ruizblanco.github.io/r-protdcal/articles/sm05-functions.md)
add them up into free-energy models of the protein.

The definitions are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
The JAR engine (the original ProtDCal 4 program) does not calculate
structures through this package; where it computes something else, an
orange note says so, and the [JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes. All constants are in the constants file of the
package
([`pdc_constants()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)).

## Overview

\\i, j\\ are residues, \\d\_{ij}\\ the distance of their C\\\alpha\\
atoms, \\N\\ the number of residues.

| Index | Residue value | Meaning |
|----|----|----|
| `HBd` | \\\tfrac{1}{2}\\ (bonds donated by the N-H of \\i\\ + bonds accepted by the O of \\i\\) | Backbone hydrogen bonds, each shared by its two residues (geometry below). |
| `DGel` | \\-\dfrac{k\_{el}}{2 \langle r^2 \rangle} \sum\_{j:\\ d\_{ij} \ge 4\\Å} \dfrac{q_i q_j r_i r_j}{d\_{ij}}\\ | Electrostatic energy: \\q\\ the electronic charge index `ECI` (Table SM-4), \\r_i\\ the distance of the C\\\alpha\\ of \\i\\ from the centroid of the C\\\alpha\\ atoms, \\\langle r^2 \rangle\\ the mean of \\r_i^2\\, so that \\r_i r_j / \langle r^2 \rangle\\ is dimensionless. |
| `DGLJ` | \\\dfrac{k\_{LJ}}{2} \sum\_{j:\\ \|j-i\| \ge 2,\\ d\_{ij} \le 10\\Å} \left\[ \left(\dfrac{\sigma}{d\_{ij}}\right)^{12} - \left(\dfrac{\sigma}{d\_{ij}}\right)^{6} \right\]\\ | Lennard-Jones (van der Waals) energy of the C\\\alpha\\ atoms, \\\sigma\\ = 3.965 Å. |
| `DGtor` | \\k\_{tor} \left\[ (\cos^2 2\varphi_i - 1) + 0.256 \\ (\cos^2 2\psi_i - 1) \right\]\\ | Torsion potential of the backbone angles; the \\\psi\\ term has a smaller weight to account for the larger variability of \\\psi\\ (Thukral et al. 2007). A residue without \\\varphi\\ or \\\psi\\ (chain ends) takes the angle as 0. |
| `W(F)`, `Gw(F)`, `DGw` | see below | Water molecules near the surface and their free energy. |
| `Gs(F)` | \\HP_i \\ A_i\\ | Hydrophobic term of the folded state: Kyte-Doolittle hydrophobicity times the solvent-accessible area of the residue (Table SM-3). |
| `DGs` | \\HP_i \\ (A_i - A^U_i)\\ | `Gs(F)` − `Gs(U)`: change of the hydrophobic term on folding, with the unfolded area \\A^U_i\\ of Table SM-3. Never positive for a hydrophobic residue, since \\A_i \le A^U_i\\. |
| `DGc(F)` | \\k\_{conf}\\ \Delta N_i\\, \\\Delta N_i = \dfrac{N-i}{N-1} \dfrac{\sum\_{j \ge i+2} \delta\_{ij} \lvert j-i \rvert}{\sum\_{j \ge i+2} \lvert j-i \rvert} + \dfrac{i-1}{N-1} \dfrac{\sum\_{j \le i-2} \delta\_{ij} \lvert j-i \rvert}{\sum\_{j \le i-2} \lvert j-i \rvert}\\ | Configurational free energy of folding, the share of residue \\i\\ in `DGconf` (Table SM-5; Ruiz-Blanco et al. 2013): \\\delta\_{ij} = 1\\ when residues \\i\\ and \\j\\ are closer in space than their sequence separation allows in an extended chain, \\\lvert j-i \rvert / d\_{ij} \ge 4 / 6.4\\ Å\\^{-1}\\; \\k\_{conf}\\ = 5.15456 kJ/mol. The sum over the protein is `DGconf`. |
| `wDHBd` | see below | Unpaired buried backbone groups. |

\\k\_{el}\\, \\k\_{LJ}\\ and \\k\_{tor}\\ are fitted constants: they
scale the coarse-grained terms to the energies of an all-atom force
field (Amber ff14SB, computed with OpenMM on 152 proteins): the
electrostatic interaction in water of the residues that are not chain
neighbours (Coulomb energy screened by a generalized Born solvent), the
van der Waals energy and the backbone torsion energy; \\k\_{el}\\ =
18.71, \\k\_{LJ}\\ = 52.56 and \\k\_{tor}\\ = 16.92 kJ/mol. ProtDCal
fitted them to its own versions of the terms; the R engine fits them to
its own (see [the
functions](https://ruizblanco.github.io/r-protdcal/articles/sm05-functions.html#fitted-constants)).
\\k_w\\ (below) is fitted with the functions. In a feature set the
constant factor makes no difference to models that scale their inputs.

**JAR engine.** ProtDCal 4 multiplies `DGLJ`, `DGel`, `DGtor` and `DGw`
by its own fitted constants 63.9809, 7.607573, 1.219202 and 0.295857;
its values are the R engine’s times the ratio of the two constants,
apart from the other differences of this page. Its `DGel` uses the `ECI`
values of GLN and GLU exchanged (Table SM-4); its surface, and hence
`Gs(F)`, `DGs` and `wDHBd`, differ (Table SM-3); and its `DGc(F)` is 0
for the first residue of each chain, so that its sum falls short of
`DGconf`.

## Water molecules of the folded state: `W(F)`, `Gw(F)`, `DGw`

These indices count the water molecules that the polar residues near the
surface organize, and the free energy of releasing them. A residue
counts as superficial for the water indices when its solvent-accessible
area is above a fixed 5 % of its unfolded area; the project parameter
`area` does not apply. Neighbours are the residues within `dHSG`
(default 9.4 Å). The unfolded areas are those of maximum exposure (Table
SM-3).

\\N^w_j\\ is the number of water molecules associated with a residue of
type \\j\\ (zero for non-polar residues):

| ALA | ARG | ASN | ASP | CYS | GLN | GLU | GLY | HIS | ILE | LEU | LYS | MET | PHE | PRO | SER | THR | TRP | TYR | VAL |
|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|
|   0 |   5 |   4 |   4 |   0 |   4 |   4 |   0 |   2 |   0 |   0 |   3 |   0 |   0 |   0 |   3 |   3 |   1 |   2 |   0 |

The waters near residue \\i\\ in the folded state sum \\N^w_j\\ over the
superficial residues \\j\\ whose C\\\alpha\\ atom lies within `dHSG` of
the C\\\alpha\\ of \\i\\, residue \\i\\ included:

\\ W(F)\_i = \delta^s_i \sum\_{j=1}^{N} \delta^{ng}\_{ij} \\ \delta^s_j
\\ N^w_j, \qquad G_w(F)\_i = -RT \ln \frac{W(F)\_i!}{\left(W(F)\_i -
N^w_i\right)!}, \qquad \Delta G\_{w,i} = k_w \left(G_w(F)\_i -
G_w(U)\_i\right), \\

with \\\delta^{ng}\_{ij} = 1\\ if the C\\\alpha\\ atoms of \\i\\ and
\\j\\ are at most `dHSG` apart, and \\\delta^s_j = 1\\ if residue \\j\\
is superficial: its area, truncated to two decimals, is above 5 % of its
unfolded area (the areas of maximum exposure of Table SM-3). An internal
residue has \\W(F)\_i = 0\\ and \\G_w(F)\_i = 0\\. \\RT\\ = 2.4788191
kJ/mol and \\k_w\\ = 0.08248: \\k_w\\ is a fitted constant (JAR engine
0.295857), fitted for the R engine with the functions ([the
functions](https://ruizblanco.github.io/r-protdcal/articles/sm05-functions.html#fitted-constants)).
These constants, \\N^w\\ and the 5 % are in the constants file (section
`water`). \\G_w(U)\\ is the unfolded-state index of Table SM-2.

**Composite descriptors.** `W(F)` depends on the residue areas and the
unfolded areas (the 5 % rule), `Gw(F)` on `W(F)`, and `DGw` on `Gw(F)`
and `Gw(U)` (Table SM-2) and on \\k_w\\; `DGs` = `Gs(F)` − `Gs(U)`
depends on the areas and the unfolded areas. Their values change
whenever a parameter of these base descriptors changes (radii, probe,
unfolded areas, \\N^w\\, \\RT\\), and \\k_w\\ must then be refitted with
them. See [composite
descriptors](https://ruizblanco.github.io/r-protdcal/articles/composites.md).

The threshold of 5 % is not the parameter `area` (`percent_area`), which
defines the groups `INT` and `SUP` and the index `wSp` (Table SM-11):
the same structure can have residues in `INT5` that are superficial for
the water indices only if `area` differs from 5.

| Settings | W(F) | Gw(F) | DGw | wSp(None) | JAR engine W(F) |
|:---|---:|:---|:---|---:|:---|
| defaults (area 5, dHSG 9.4) | 1479 | -1152.881 | -24.71587 | 61 | 1479 |
| area 25 | 1479 | -1152.881 | -24.71587 | 44 | 1479 |
| area 75 | 1479 | -1152.881 | -24.71587 | 0 | 1479 |
| dHSG 7.6 | 999 | -1003.639 | -12.40641 | 61 | 1479 |
| dHSG 10.6 | 1889 | -1243.714 | -32.20778 | 61 | 1479 |

`N1` of 1UBQ. The water indices do not follow `area` (`wSp` does); they
follow `dHSG`. The JAR engine gives 1479, −1152.881 and −88.65619 for
`W(F)`, `Gw(F)` and `DGw` in every row, and 61, 52 and 15 for `wSp` at
`area` 5, 25 and 75. With the R engine’s unfolded areas, 1UBQ has the
same 61 superficial residues at 5 % as with the JAR engine’s, so `W(F)`
and `Gw(F)` are the JAR engine’s values; `DGw` is its value times the
ratio of the two fitted \\k_w\\ (0.295857 in the JAR engine). For other
structures the two tables can select different residues at 5 %, since
the R engine’s areas are 1.2 to 1.8 times larger. `wSp` differs at the
higher thresholds through the tables and the residue areas, smaller than
the JAR engine’s.

**JAR engine.**

- *`dHSG`.* The engine compares the C\\\alpha\\ distance with the
  literal 9.4 Å and never reads the setting `dHSG`: `W(F)`, `Gw(F)` and
  `DGw` are the same for any `dHSG`. The two engines agree at the
  default 9.4 Å.
- *Unfolded areas.* The engine compares the residue areas with its own
  unfolded areas (Table SM-3, JAR engine columns), which folded residues
  can exceed. They are 57-84 % of the R engine’s, so the engine can
  count more superficial residues and more waters; for 1UBQ both count
  61 at 5 % and the same 1479 waters.
- *\\k_w\\.* The engine multiplies by its fitted 0.295857: `DGw` of 1UBQ
  −88.66 kJ/mol against -24.716 in the R engine.

## Unpaired backbone hydrogen bonds: `wDHBd` and `DGHBd`

A buried backbone group that forms no hydrogen bond inside the protein
has lost its bond to water without a replacement. For residue \\i\\:

- \\\delta^N_i = 1\\ if residue \\i\\ is not a proline, its backbone N
  is buried (accessible area below 0.01 Å\\^2\\), and its N-H donates no
  hydrogen bond; 0 otherwise;
- \\\delta^O_i = 1\\ if its backbone O is buried and accepts no hydrogen
  bond; 0 otherwise.

A hydrogen bond is the one of `HBd`: the amide hydrogen is the one of
the accessible areas (ProtDCal’s template, Table SM-3), H\\\cdots\\O is
below 2.5 Å, and the angle N-H\\\cdots\\O is at least 120°. The
accessible areas are those of Table SM-3.

\\ \mathrm{wDHBd}\_i = \tfrac{1}{2}\\\omega_i \left(\delta^N_i +
\delta^O_i\right), \qquad \Delta G\_{Hbd} = \sum\_{i=1}^{N}
\left(c_N\\\delta^N_i + c_O\\\delta^O_i\right), \\

with \\\omega_i\\ the weight of residue \\i\\ and the energies \\c_N\\ =
2.929 kJ/mol for an N-H and \\c_O\\ = 11.715 kJ/mol for an O (0.7 and
2.8 kcal/mol). The nitrogen of proline carries no hydrogen and is never
counted. `wDHBd` is a topographic index (Table SM-3); `DGHBd` is a
project function (one value per protein, Table SM-5).

### Where the energies come from

Two models have been used. The first takes Harano et al.’s (2007) free
energy of one amide-amide hydrogen bond and splits it equally over the
two groups that it leaves unpaired. The second, used in Ruiz-Blanco et
al. (2014) and in ProtDCal, takes the enthalpy difference between a
water-water bond and an amide-water bond of *trans*-N-methylacetamide
(t-NMA), from Dixon et al. (1994): a buried unpaired group has lost its
bond to water, and the water forms a water-water bond instead.

| Model | Derivation | \\c_N\\ | \\c_O\\ |
|:---|:---|:---|:---|
| Harano et al. (2007) | \\\Delta G\_{Hbd}\\ (amide-amide) / 2 = 35.16 / 2 | 17.58 | 17.58 |
| Ruiz-Blanco et al. (2014) | \\\Delta H\_{H_2O\cdots H_2O} - \Delta H\_{t\text{-}NMA\cdots H_2O}\\, 0.7 and 2.8 kcal/mol at 4.187 kJ/kcal | 2.931 | 11.724 |
| ProtDCal and the R engine | 0.7 and 2.8 kcal/mol at 4.184 kJ/kcal | 2.929 | 11.715 |

Energies in kJ/mol. In Harano’s model the factor 1/2 shares one broken
bond between its two groups. Here each unpaired atom carries its own
cost, so the pair rule of the residue-level formulas (one half per
residue) does not apply.

### Example: 1UBQ

| Quantity                       | R engine | JAR engine |
|:-------------------------------|:---------|:-----------|
| unpaired buried N-H            | 14       |            |
| unpaired buried O              | 2        |            |
| buried proline N (not counted) | 3        |            |
| `wDHBd(None)` `N1`             | 8        | 19.5       |
| `DGHBd` (kJ/mol)               | 64.436   | 298.737    |

The JAR engine’s values are larger because its bond search stops at the
first bond of either kind and its surface and hydrogens differ; the
energies, the burial threshold and the treatment of proline are the same
in both engines.

**JAR engine.** The engine stops the search of a residue at its first
bond of either kind, so a residue whose N-H bond is found first is never
tested at its O (and the reverse); the untested atom counts as unpaired
when it is buried. Its burial uses its own surface, which leaves out the
first atom of every grid box.

## References

Dixon, D.A., Dobbs, K.D. and Valentini, J.J. (1994) Amide-water and
amide-amide hydrogen bond strengths. *The Journal of Physical
Chemistry*, 98, 13435-13439.

Harano, Y. et al. (2007) Physical basis for characterizing native
structures of proteins. *Chemical Physics Letters*, 437, 112-116.

Ruiz-Blanco, Y.B., Marrero-Ponce, Y., Paz, W., García, Y. and Salgado,
J. (2013) Global Stability of Protein Folding from an Empirical Free
Energy Function. *Journal of Theoretical Biology*, 321, 44-53.

Ruiz-Blanco, Y.B. et al. (2014) A physics-based scoring function for
protein structural decoys: dynamic testing on targets of CASP-ROLL.
*Chemical Physics Letters*, 610-611, 135-140.

Thukral, L., et al. (2007) ProRegIn: a regularity index for the
selection of native-like tertiary structures of proteins. *J. Biosci.*,
32, 71-81.

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.
