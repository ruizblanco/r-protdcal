# Thermodynamic indices of sequences

The thermodynamic indices of sequences estimate, residue by residue, the
hydration and hydrophobic contributions to the free energy of the
unfolded protein, pictured as a fully extended chain in which every
residue is open to the solvent. They are the unfolded-state counterparts
of `W(F)`, `Gw(F)` and `Gs(F)` (Table SM-1) and need only the sequence,
so they are calculated for FASTA and PDB input alike. Like every index,
they combine with modifiers, groups and invariants: `W(U)_NO_PRT_N1` is
the number of water molecules around the unfolded protein,
`Gs(U)_NO_NPR_Ar` the mean hydrophobic term of its non-polar residues.
Subtracted from their folded counterparts, they give the changes on
folding, `DGw` and `DGs` (Table SM-1).

The definitions are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
Where the JAR engine (the original ProtDCal 4 program) computes
something else, an orange note says so, and the [JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes. All constants are in the constants file of the
package
([`pdc_constants()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)).

## Overview

\\i, j\\ are residues of the same chain, numbered along the sequence.

| Index | Residue value | Meaning |
|----|----|----|
| `W(U)` | \\\sum\_{j=i-2}^{i+2} N^w_j\\ | Water molecules near residue \\i\\ in the unfolded chain: those organized by \\i\\ and by its neighbours up to 2 positions away. |
| `Gw(U)` | \\-RT \ln \dfrac{W(U)\_i!}{\left(W(U)\_i - N^w_i\right)!}\\ | Free energy of the first water shell: \\-T\\ times the entropy of the ways in which residue \\i\\ can take its own \\N^w_i\\ molecules from the \\W(U)\_i\\ around it. |
| `Gs(U)` | \\H_i \\ A^U_i\\ | Hydrophobic term: Kyte-Doolittle hydrophobicity `HP` (Table SM-4) times the unfolded area of the residue (Table SM-3). |

## Water molecules of the unfolded state: `W(U)`, `Gw(U)`

\\N^w_j\\ is the number of water molecules associated with the side
chain of a residue of type \\j\\, the same numbers as for the folded
state (zero for non-polar residues):

| ALA | ARG | ASN | ASP | CYS | GLN | GLU | GLY | HIS | ILE | LEU | LYS | MET | PHE | PRO | SER | THR | TRP | TYR | VAL |
|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|----:|
|   0 |   5 |   4 |   4 |   0 |   4 |   4 |   0 |   2 |   0 |   0 |   3 |   0 |   0 |   0 |   3 |   3 |   1 |   2 |   0 |

In the extended chain every polar side chain is in contact with water,
and the waters near a residue are those of the residue itself and of its
sequence neighbours. `W(U)` counts them over a window of 5 residues
centred on \\i\\, the unfolded analogue of the sphere of radius `dHSG`
used for `W(F)`:

\\ W(U)\_i = \sum\_{j=\max(1,\\ i-2)}^{\min(n,\\ i+2)} N^w_j, \qquad
G_w(U)\_i = -RT \ln \frac{W(U)\_i!}{\left(W(U)\_i - N^w_i\right)!}, \\

with \\n\\ the length of the chain: the window is shorter at the two
ends of a chain and never crosses into another chain. The ratio of
factorials is the number of ordered ways in which residue \\i\\ can take
its \\N^w_i\\ molecules from the \\W(U)\_i\\ available; \\R\\ times its
logarithm is the entropy of these arrangements, and `Gw(U)` = \\-T S\\
is negative for every residue that binds water and zero for the others
(\\N^w_i = 0\\). More water around the residue gives a more negative
`Gw(U)`, since more arrangements are possible. \\RT\\ = 2.4788191
kJ/mol; `Gw(U)` is in kJ/mol. \\N^w\\, \\RT\\ and the half-width of the
window are in the constants file (sections `water` and
`thermodynamics`).

## Hydrophobic term of the unfolded state: `Gs(U)`

`Gs(U)` weighs the area that a residue exposes to the solvent in the
extended chain by its hydrophobicity: positive for hydrophobic residues,
which pay for their exposure, negative for polar ones. The unfolded
areas \\A^U_i\\ are the areas of maximum exposure of Table SM-3: they
depend on the residue type and on its position, since the first and the
last residue of a chain lack one flanking peptide unit and expose more.
In a structure, a residue next to a gap in the backbone counts as a
chain end. `Gs(U)` is in units of `HP` times Å².

| Residue | HP   | \\A^U\\  | Gs(U)     | Gs(U) first | Gs(U) last | Gs(U) alone | Legacy Gs(U) |
|:--------|:-----|:---------|:----------|:------------|:-----------|:------------|:-------------|
| ALA     | 1.8  | 151.428  | 272.5704  | 340.1213    | 350.1158   | 424.919     | 185.7401     |
| ARG     | -4.5 | 339.7246 | -1528.761 | -1687.088   | -1700.638  | -1885.801   | -1015.709    |
| ASN     | -3.5 | 229.4259 | -802.9907 | -934.2732   | -940.4588  | -1077.603   | -507.0469    |
| ASP     | -3.5 | 217.7549 | -762.1422 | -890.6023   | -900.131   | -1032.775   | -475.4021    |
| CYS     | 2.5  | 184.9838 | 462.4595  | 555.5065    | 566.1805   | 668.4192    | 322.4795     |
| GLN     | -3.5 | 270.6391 | -947.2368 | -1080.227   | -1091.477  | -1240.183   | -643.9037    |
| GLU     | -3.5 | 257.0622 | -899.7177 | -1034.476   | -1036.743  | -1184.643   | -605.2389    |
| GLY     | -0.4 | 120.5274 | -48.21096 | -64.20996   | -66.22948  | -83.66252   | -27.64933    |
| HIS     | -3.2 | 275.5463 | -881.7482 | -1002.64    | -1012.12   | -1143.648   | -583.4844    |
| ILE     | 4.5  | 240.0662 | 1080.298  | 1269.04     | 1254.273   | 1455.059    | 777.5294     |
| LEU     | 3.8  | 238.4415 | 906.0777  | 1057.839    | 1056.908   | 1222.833    | 679.9182     |
| LYS     | -3.9 | 292.0506 | -1138.997 | -1313.908   | -1280.204  | -1490.912   | -818.6492    |
| MET     | 1.9  | 251.3438 | 477.5532  | 553.3077    | 558.0078   | 639.8679    | 401.7687     |
| PHE     | 2.8  | 277.6075 | 777.301   | 890.5492    | 892.1158   | 1005.274    | 560.542      |
| PRO     | -1.6 | 172.5661 | -276.1058 | -345.5704   | -342.1851  | -418.6146   | -195.9962    |
| SER     | -0.8 | 177.9476 | -142.3581 | -170.1695   | -174.188   | -204.4086   | -90.05952    |
| THR     | -0.7 | 206.2923 | -144.4046 | -172.699    | -171.3256  | -201.7191   | -90.97384    |
| TRP     | -0.9 | 321.4037 | -289.2633 | -325.7917   | -324.5311  | -364.873    | -203.4999    |
| TYR     | -1.3 | 286.2821 | -372.1667 | -425.3192   | -424.8462  | -482.4622   | -274.939     |
| VAL     | 4.2  | 211.972  | 890.2824  | 1049.084    | 1056.434   | 1229.873    | 613.1955     |

`Gs(U)` of a residue inside the chain, at its first and last position
and alone, with \\A^U\\ the internal unfolded area.

**Composite descriptors.** `Gw(U)` depends on `W(U)`, on \\N^w\\ and on
\\RT\\; `Gs(U)` on the property `HP` and on the unfolded areas. Their
values change whenever one of these parameters changes, and with them
`DGw` and `DGs` (Table SM-1) and the project functions built on those
(Table SM-5). See [composite
descriptors](https://ruizblanco.github.io/r-protdcal/articles/composites.md).

## Example

| Position | Residue | \\N^w\\ | W(U) | Gw(U)   | Gs(U)    |
|---------:|:--------|:--------|:-----|:--------|:---------|
|        1 | GLY     | 0       | 6    | 0       | -64.21   |
|        2 | SER     | 3       | 10   | -16.309 | -142.36  |
|        3 | LYS     | 3       | 14   | -19.059 | -1139    |
|        4 | ASP     | 4       | 15   | -25.772 | -762.14  |
|        5 | GLU     | 4       | 17   | -27.15  | -899.72  |
|        6 | TRP     | 1       | 17   | -7.023  | -289.26  |
|        7 | ARG     | 5       | 13   | -29.616 | -1528.76 |
|        8 | THR     | 3       | 9    | -15.425 | -144.4   |
|        9 | ALA     | 0       | 8    | 0       | 272.57   |
|       10 | LEU     | 0       | 3    | 0       | 1056.91  |

Residue values for the peptide GSKDEWRTAL. The glycine at position 1 has
no water of its own, and its window covers only positions 1-3: \\W(U)\_1
= 0 + 3 + 3 = 6\\, and \\G_w(U)\_1 = 0\\. The sums over the peptide are
the descriptors of the protein: `W(U)_NO_PRT_N1` = 112,
`Gw(U)_NO_PRT_N1` = -140.354 kJ/mol and `Gs(U)_NO_PRT_N1` = -3640.38.

Using the indices. `W(U)` and `Gw(U)` over `PRT` measure how much water
the unfolded protein organizes, which the folded protein partly releases
(`DGw`); `Gs(U)` over `PRT` is the hydrophobic cost of exposing the
whole chain, the reference of the hydrophobic driving force of folding
(`DGs`). Over residue types or property groups they show which residues
carry these terms. Because they need no structure, they are available
for every sequence, also when no model of the folded protein exists.

**JAR engine.** `W(U)` and `Gw(U)` are the same in both engines. `Gs(U)`
uses the JAR engine’s own unfolded areas (Table SM-3), one per residue
type for every position in the chain (last column of the table above):
for the example peptide its `Gs(U)_NO_PRT_N1` is -2461.52 against
-3640.38.
