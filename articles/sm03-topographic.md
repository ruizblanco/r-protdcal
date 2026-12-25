# Topographic indices of structures

Topographic indices describe a residue by its place in the 3D structure:
how much of it is exposed to the solvent, how many residues surround it
and how far apart they are in the sequence, how far it lies from the
centre of the protein, and the conformation of its backbone. They need a
structure (PDB input) and, like every index, combine with modifiers,
groups and invariants: `wNc(None)_NO_PRT_N1` is the number of contacts
of the protein, `DA_NO_HEX_Ar` the mean buried area of its helix
residues.

The definitions are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
The JAR engine (the original ProtDCal 4 program) does not calculate
structures through this package; where it computes something else, an
orange note says so, and the [JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes.

## Overview

\\i, j\\ are residues, \\d\_{ij}\\ the distance of their C\\\alpha\\
atoms, \\s\_{ij}\\ their topological (sequence) distance (see Contacts),
\\N\\ the number of residues and \\N_c\\ the number of contacts of the
protein. \\\delta\_{ij} = 1\\ when \\i\\ and \\j\\ are in contact:
\\s\_{ij} \ge\\ `t_cont` (default 4) and \\d\_{ij} \le\\ `s_cont`
(default 8 Å). The weight of a pair is \\w\_{ij} = p_i p_j\\ for a
residue property \\p\\, 1 for `None` and \\s\_{ij}\\ for `TopDist`;
\\w_i\\ is the weight of one residue.

| Index | Residue value | Meaning |
|----|----|----|
| `A` | accessible area of the atoms of \\i\\ | Solvent-accessible surface area (below). |
| `DA`, `DAnp` | \\A_i - A^U_i\\, \\A^{np}\_i - A^{U,np}\_i\\ | Area buried on folding, total and non-polar (below); never positive. |
| `wSp` | \\\delta^s_i \\ w_i\\ | Superficial residues: area at least `percent_area` % (default 5) of the unfolded area. |
| `wNc` | \\\tfrac{1}{2} \sum_j \delta\_{ij} w\_{ij}\\ | Number of contacts, each shared by its two residues. |
| `wCO` | \\\dfrac{1}{2 N N_c} \sum_j \delta\_{ij} w\_{ij}\\ | Contact order (below); with `TopDist`, Plaxco’s relative contact order. |
| `wLCO` | \\\dfrac{1}{N n_i} \sum_j \delta\_{ij} w\_{ij}\\, \\n_i\\ the contacts of \\i\\ (0 without contacts) | Local contact order: the mean weight of the contacts of \\i\\, divided by \\N\\. |
| `wRWCO` | \\\dfrac{1}{N} \sum_j \delta\_{ij} w\_{ij}\\ | Residue-wise contact order: `wCO` times \\2N_c\\ (below). |
| `wCTP` | \\\dfrac{1}{2 N N_c} \sum_j \delta\_{ij} w\_{ij}^2\\ | Contact-order second moment: like `wCO` with squared weights. |
| `wCLQ` | \\\dfrac{\sum\_{j \lt l} \delta\_{ij}\delta\_{il}\delta\_{jl}\\ w\_{ij} w\_{il} w\_{jl}}{\sum\_{j \lt l} \delta\_{ij}\delta\_{il}\\ w\_{ij} w\_{il}}\\ | Cliquishness (clustering coefficient): how many of the contacts of \\i\\ are in contact with each other; 0 with fewer than two contacts. The slowest contact index (below). |
| `wNLC` | \\\tfrac{1}{2} \sum\_{j:\\ 2 \le s\_{ij} \le 4,\\ d\_{ij} \le s\_{cont}} w\_{ij}\\ | Number of local contacts (close in sequence and in space). |
| `wFLC` | \\\dfrac{\sum\_{j:\\ 2 \le s\_{ij} \le 4,\\ d\_{ij} \le s\_{cont}} w\_{ij}}{\sum\_{k,l:\\ s\_{kl} \ge 2,\\ d\_{kl} \le s\_{cont}} w\_{kl}}\\ | Fraction of local contacts. |
| `wR2` | \\\dfrac{w_i \\ \lvert \mathbf{r}\_i - \bar{\mathbf{r}}\_w \rvert^2}{\sum_k w_k}\\, \\\bar{\mathbf{r}}\_w\\ the weighted centroid of the C\\\alpha\\ atoms | Contribution to the squared radius of gyration: the sum over the protein is the (weighted) \\R_g^2\\. |
| `lnFD` | \\-\dfrac{1}{N - 1 - x_i} \sum\_{j:\\ \|j-i\| \> 1} \dfrac{\|j-i\|}{d\_{ij}^3}\\, \\x_i = 1\\ at the chain ends, 2 otherwise | Fold density: how compactly the chain folds around \\i\\, residues far apart in sequence but close in space counting most; the denominator is the number of terms of the sum. Its sum enters `ln(kf)` (Table SM-5). |
| `Phi`, `Psi` | backbone dihedral angles (below) | Backbone conformation. |
| `wPhiH` … `wPsiI` | \\\delta^{\phi X}\_i w\_{i-1} w_i\\, \\\delta^{\psi X}\_i w_i w\_{i+1}\\ | Torsion-angle classes: helix-like, sheet-like, irregular (below). |
| `wDHBd` | see Table SM-1 | Unpaired buried backbone groups. |

Weights. Every residue property of Table SM-4 and every custom property
can weight the contact indices, `wSp`, `wR2`, `wDHBd` and the torsion
classes; `None` gives the unweighted index, and `TopDist` weights the
pair indices by the sequence separation. A property weight emphasizes
the contacts between residues of a given kind: `wNc(HP)` is large when
hydrophobic residues contact each other, negative when hydrophobic
residues contact polar ones. The JAR’s further weights `Ap`, `NumAtoms`,
`Psi` and `Phi` are not offered.

**JAR engine.** ProtDCal 4 refuses `Pa`, `Pb`, `Pt` and custom
properties as weights, fails on contact indices with a modifier, and its
per-residue weights after `Xi` are shifted to other quantities. `wCLQ`
divides by the connected pairs only, which makes the unweighted index 1
for every residue with a triangle and 0 otherwise. `wRWCO` gives no
values (a programming error stores “undefined” for every residue).

## Accessible areas and the unfolded state: `A`, `DA`, `DAnp`

The unfolded state is the state of maximum exposure of each residue, so
the folded minus the unfolded area can never be positive, for the total
area and for its non-polar and polar parts: `DA` and `DAnp` measure the
area that a residue buries on folding. The unfolded areas are those of
the model residue -NH-CHR-CO- between the two peptide units that flank
it in a chain, in its most exposed conformation, and every index that
compares an area with the unfolded state uses them: the groups `INT` and
`SUP`, `wSp`, the surface rule of the water indices, and `Gs(U)` with
`DGs`.

### Accessible area `A`

The accessible area of an atom is that of a sphere of radius \\r + 1.4\\
Å (probe 1.4 Å) not inside the sphere of any other atom, measured on
3,840 test points per atom (an icosahedron subdivided three times). The
radii are those of the JAR engine (constants file, section `surface`):

| Atom                                                 | r (Å) |
|:-----------------------------------------------------|:------|
| C (aliphatic and aromatic)                           | 1.9   |
| C (backbone, ARG CZ, ASN CG, ASP CG, GLN CD, GLU CD) | 1.7   |
| TYR CZ                                               | 1.8   |
| N                                                    | 1.7   |
| O                                                    | 1.4   |
| S                                                    | 1.8   |
| amide H                                              | 1.2   |

A residue is its heavy atoms plus one amide hydrogen. The hydrogen is
placed as in ProtDCal, by superposing a template of N, C\\\alpha\\, C
and H on the residue: on its N and C\\\alpha\\ and the C of the previous
residue, or on its own N, C\\\alpha\\ and C at the start of a chain. The
template puts H 1.01 Å from N, in the plane of the peptide bond, at 120°
from C\\\alpha\\, within 0.04 Å of the hydrogens of NMR structures.
After a gap (residues missing from the file, or a broken chain) the
previous C is unknown, and so is the plane of the peptide bond: the
hydrogen can lie anywhere on a cone about the N–C\\\alpha\\ bond. It is
placed as in a chain, on a virtual previous C at the backbone angle
\\\phi = -80\\° (`hydrogen_bond/gap_phi`), the angle that puts the
hydrogens of the residues of the example structures closest to their
place. On the NMR structures, with residues removed to make gaps, the
hydrogen points a median 30° from the real one, whatever the size of the
gap; a template fitted on the residue’s own atoms points about 60° away.
Only the residue after the gap is concerned. Proline has no N-H and gets
no hydrogen, and neither does a residue that lacks one of the three
atoms; the other residues are not affected. Hydrogens in the file are
left out, so that structures with and without hydrogens give the same
areas. The same hydrogens serve the hydrogen bonds of `HBd`, `wDHBd` and
`DGHBd` (Table SM-1). The terminal OXT buries its neighbours but is not
part of the residue’s area. \\A_i\\ is the sum over the atoms of residue
\\i\\; its non-polar part \\A^{np}\_i\\ sums the C and S atoms, its
polar part \\A^{p}\_i = A_i - A^{np}\_i\\ the N, O and the amide H.

### `DA` and `DAnp`

\\ \Delta A_i = A_i - A^U\_{t(i),e(i)}, \qquad \Delta A^{np}\_i =
A^{np}\_i - A^{U,np}\_{t(i),e(i)}, \qquad A^U\_{t,e} = A^{U,np}\_{t,e} +
A^{U,p}\_{t,e} , \\

with \\t(i)\\ the type of residue \\i\\ and \\e(i)\\ its position in the
chain: internal, first (no bonded preceding residue), last (no bonded
following residue) or alone. Two consecutive residues are bonded when C
of the first and N of the second are at most 2 Å apart, so a gap in the
structure ends the chain on both sides; a sequence has no gaps. The
polar difference \\\Delta A_i - \Delta A^{np}\_i = A^p_i -
A^{U,p}\_{t(i)}\\ is never positive either.

### The unfolded areas

The model residue of type \\t\\ is -NH-CHR-CO-: the heavy atoms without
the terminal hydroxyl, and one amide hydrogen (none for proline). In a
chain it is always flanked by two peptide units, whose atoms next to it
(CA, C and O of the preceding residue, N and CA of the following one)
bury part of it in every conformation; they are kept as neighbours, and
only the residue’s own atoms are counted. The flanking units are those
of glycine neighbours without the amide hydrogen of the following
residue, the least that a neighbour can bury. A residue at a chain end
lacks one unit and an isolated residue both, so there are four sets of
areas.

The non-polar and polar areas are maximized separately over the
rotations of the chain: \\\phi\\ (the amide hydrogen and the preceding
unit about N-CA; not for proline), \\\psi\\ (the O and the following
unit about CA-C) and every side-chain angle \\\chi\\ (the rings and the
planar end groups are rigid). The search starts from residues of the 16
example structures of the ProtDCal distribution (bond lengths and angles
as found there) and from random conformations, in steps of 30°; every
residue of those structures in its own conformation is included.
\\A^{U,np}\_{t,e}\\ and \\A^{U,p}\_{t,e}\\ are the largest areas found.
No residue of a folded protein can then exceed them, since other atoms
only bury its surface.

The flanking units matter: in isolation, the space next to N and C where
the bonded atoms of the neighbouring residues always lie (1.33 Å away)
would count as exposed, about 95 Å² for every residue type, which no
residue of a chain can ever reach.

| Residue | \\A^{U,np}\\ | \\A^{U,p}\\ | \\A^U\\ | \\A^U\\ first | \\A^U\\ last | \\A^U\\ alone | JAR engine \\A^U\\ | JAR engine \\A^{U,np}\\ |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| ALA | 92.1652 | 59.2628 | 151.428 | 188.9563 | 194.5088 | 236.0661 | 103.1889 | 78.67995 |
| ARG | 144.54 | 195.1846 | 339.7246 | 374.9084 | 377.9196 | 419.0669 | 225.7132 | 84.99787 |
| ASN | 71.8445 | 157.5814 | 229.4259 | 266.9352 | 268.7025 | 307.8866 | 144.8705 | 46.50951 |
| ASP | 75.9121 | 141.8428 | 217.7549 | 254.4578 | 257.1803 | 295.0785 | 135.8292 | 53.84705 |
| CYS | 125.4172 | 59.5666 | 184.9838 | 222.2026 | 226.4722 | 267.3677 | 128.9918 | 113.0506 |
| GLN | 111.4122 | 159.2269 | 270.6391 | 308.6362 | 311.8507 | 354.338 | 183.9725 | 70.58375 |
| GLU | 112.9765 | 144.0857 | 257.0622 | 295.5645 | 296.2122 | 338.4694 | 172.9254 | 79.03364 |
| GLY | 56.5553 | 63.9721 | 120.5274 | 160.5249 | 165.5737 | 209.1563 | 69.12333 | 44.38494 |
| HIS | 157.7949 | 117.7514 | 275.5463 | 313.3251 | 316.2875 | 357.39 | 182.3389 | 114.1378 |
| ILE | 180.8628 | 59.2034 | 240.0662 | 282.0088 | 278.7274 | 323.3464 | 172.7843 | 152.4325 |
| LEU | 177.3388 | 61.1027 | 238.4415 | 278.3788 | 278.1338 | 321.7981 | 178.9258 | 156.0263 |
| LYS | 170.84 | 121.2106 | 292.0506 | 336.8996 | 328.2574 | 382.2851 | 209.91 | 127.5068 |
| MET | 191.4948 | 59.849 | 251.3438 | 291.2146 | 293.6883 | 336.7726 | 211.4572 | 180.7581 |
| PHE | 216.5463 | 61.0612 | 277.6075 | 318.0533 | 318.6128 | 359.0265 | 200.1936 | 181.5363 |
| PRO | 137.4815 | 35.0846 | 172.5661 | 215.9815 | 213.8657 | 261.6341 | 122.4976 | 107.892 |
| SER | 75.4682 | 102.4794 | 177.9476 | 212.7119 | 217.735 | 255.5107 | 112.5744 | 57.36433 |
| THR | 109.8374 | 96.4549 | 206.2923 | 246.7129 | 244.7508 | 288.1702 | 129.9626 | 83.81898 |
| TRP | 236.2013 | 85.2024 | 321.4037 | 361.9908 | 360.5901 | 405.4144 | 226.111 | 187.2815 |
| TYR | 183.8967 | 102.3854 | 286.2821 | 327.1686 | 326.8048 | 371.1248 | 211.4915 | 157.6487 |
| VAL | 152.3318 | 59.6402 | 211.972 | 249.7818 | 251.5319 | 292.8268 | 145.9989 | 124.305 |

Areas in Å², kept in the constants file (section `unfolded_state`: the
internal non-polar and polar areas as `nonpolar` and `polar`, the others
with the suffixes `_chain_start`, `_chain_end` and `_isolated`; the JAR
engine’s areas in section `legacy`). The columns *first*, *last* and
*alone* are the totals of the chain ends and of a residue without
neighbours.

### Where the unfolded areas are used

**Composite descriptors.** `DA` and `DAnp` are differences of the folded
and unfolded areas, and every descriptor listed in this section is built
on them or on the same comparison. They change whenever the surface
parameters (radii, probe, tessellation) or the unfolded areas change,
and the unfolded areas themselves must be estimated again after a change
of the surface parameters. See [composite
descriptors](https://ruizblanco.github.io/r-protdcal/articles/composites.md).

`DA`, `DAnp`, the groups `INT<p>` and `SUP<p>` and the index `wSp` (area
at least \\p\\ % of \\A^U\\; Table SM-11), the superficial residues of
`W(F)`, `Gw(F)` and `DGw` (area above 5 % of \\A^U\\; Table SM-1), and
\\G_s(U)\_i = H_i A^U\_{t(i)}\\ (Table SM-2), hence \\\Delta G\_{s,i} =
H_i (A_i - A^U\_{t(i)})\\, with \\H\\ the property `HP`.

A threshold \\p\\ refers to the residue in a fully extended chain: the
most exposed residue of 1UBQ has 67.4 % of its unfolded area, the median
residue 28.6 %. The JAR engine’s areas are 57-84 % of the internal
areas, so with them the same residues reach up to 161 % and a threshold
selects more residues (Table SM-11).

Using the areas. `DA` and `DAnp` over `PRT` measure the buried surface
of the protein, a proxy for the hydrophobic driving force of folding;
over the residue types or property groups they show which residues are
buried. The fraction \\A_i / A^U_i\\ behind `INT`, `SUP` and `wSp` is a
relative exposure, comparable between residue types.

| Descriptor       | R engine  | R areas, JAR engine unfolded areas |
|:-----------------|:----------|:-----------------------------------|
| `DA_NO_PRT_N1`   | -13029.85 | -7391.586                          |
| `DA_NO_PRT_MX`   | -45.25615 | 42.42281                           |
| `DAnp_NO_PRT_N1` | -7730.172 | -5460.023                          |
| `DAnp_NO_PRT_MX` | -20.51901 | 7.659666                           |

1UBQ (`A_NO_PRT_N1` = 4736.477 Å²). With the JAR engine’s unfolded
areas, some residues have a positive difference (`MX` \> 0).

| Unfolded areas              | DA \> 0 | DAnp \> 0 | polar difference \> 0 |
|:----------------------------|--------:|----------:|----------------------:|
| JAR engine table            |      42 |        15 |                   157 |
| maximum exposure (R engine) |       0 |         0 |                     0 |

Residues with a positive difference among the 1,195 residues of the 16
example structures of the ProtDCal distribution, both with the surface
of the R engine. With the JAR engine’s areas the excess reaches 61.6 Å²
for `DA` (a glycine) and 70.7 Å² for the polar part.

**JAR engine.**

- *Unfolded areas.* The engine’s table (`LoadProperties`, of
  undocumented origin; alanine 103.19 Å², glycine 69.12 Å²) is exceeded
  by folded residues, so `DA` and `DAnp` can be positive, and so can the
  polar difference. The engine uses the same table for its surface
  groups, `wSp`, the water indices and `Gs(U)`: with it, the rules of
  the R engine give the engine’s values exactly, so these indices differ
  between the engines only through the table (and, for the areas
  themselves). For 1UBQ: `W(F)` 1479 in both (61 superficial residues at
  5 % with either table), `Gs(U)` −7289.56 against −12482.90, and the
  sum of `DGs` −2276.14 against +3204.54 kJ/mol.
- *Burial.* The engine’s neighbour list leaves out the first atom of
  every grid box, so that atom buries nothing: areas are 6-10 % too
  large, and they change when the structure is moved.
- *Hydrogens.* The engine places the amide hydrogens with the same
  template, but also on prolines and across gaps, on the C of the
  residue before the gap however far it is (a median 45-63° from the
  real hydrogen for 1 to 10 missing residues); it keeps the hydrogens of
  the file, and adds none at all when a backbone atom is missing
  anywhere in the structure.

## Contacts and the topological distance

Contacts between chains count, so complexes and multi-domain structures
are described as a whole. The topological distance \\d\_{ij}\\ of two
residues of one chain is the difference of their residue numbers in the
PDB file, as in the JAR engine: missing residues count, insertion codes
do not. The topological distance of two residues of different chains is
the shorter of the two concatenations of their chains: \\d\_{ij} =
\min(d\_{ij}(AB), d\_{ij}(BA))\\. For residues of different chains,
chain \\A\\ followed by chain \\B\\ gives \\d\_{ij}(AB) =
(\mathrm{last}\_A - r_i) + (r_j - \mathrm{first}\_B) + 1\\, where \\r\\
are residue numbers and each chain spans its first to its last number;
\\d\_{ij}(BA)\\ is the same with the chains exchanged.

Residues \\i\\ and \\j\\ are in contact (\\\delta\_{ij} = 1\\) when
\\d\_{ij} \ge\\ `t_cont` (default 4) and their C\\\alpha\\ atoms are at
most `s_cont` (default 8 Å) apart. The weight of a contact is \\w\_{ij}
= p_i p_j\\ for a residue property \\p\\ (any property of Table SM-4 or
a custom property), 1 for `None`, and \\w\_{ij} = d\_{ij}\\ for
`TopDist`, which describes the pair itself. Residue values are defined
so that their sum over the protein gives the published formula: a
contact counts for both of its residues, so per-residue sums over
contacts carry a factor 1/2. (The overview above writes the topological
distance \\s\_{ij}\\ to tell it apart from the spatial distance.)

| Structure | wNc(None) | wNc(TopDist) | wCO(TopDist) | JAR engine wNc(TopDist) |
|:---|---:|---:|:---|:---|
| 1UBQ (chain A, residues 1-76) | 151 | 3757 | 0.3273789 | 3757 |
| 1UBQ, residues 39-76 as chain B numbered 1-38 | 151 | 2447 | 0.2132276 | no contacts between A and B |
| 1UBQ without residues 30-34 | 137 | 3677 | 0.3780199 | 3677 |

Split into two chains, 1UBQ keeps its 151 contacts: wherever chain \\A\\
then \\B\\ is the shorter order, the distances are those of the single
chain. Pairs near the two ends (the strands 1-7 and 64-72 pair in
ubiquitin) are closer in the order \\B\\ then \\A\\, so `wNc(TopDist)`
and `wCO` decrease.

**JAR engine.** The JAR computes contact indices chain by chain: a
residue’s contacts are searched in its own chain only, and the
topological distance of residues of different chains is undefined. Every
contact between chains is lost.

## Contact order `wCO`

The topological distance enters `wCO` only when it is chosen as the
weight, so `wCO(TopDist)` is Plaxco’s relative contact order, a
well-known predictor of folding rates. The R engine calculates `wCO` in
tags and in projects alike.

\\ \mathrm{wCO}\_i = \frac{1}{2 N N_c} \sum_j \delta\_{ij} \\ w\_{ij},
\qquad \sum_i \mathrm{wCO}\_i = \frac{1}{N N_c} \sum\_{i\<j}
\delta\_{ij} \\ w\_{ij}, \\

where \\N\\ is the number of residues and \\N_c\\ the number of contacts
of the protein; the factor 1/2 is the per-residue rule (each contact
counts for both of its residues). With \\w\_{ij} = d\_{ij}\\ (`TopDist`)
the protein value (`N1`) is the relative contact order of Plaxco et
al. (1998). With `None` it is \\1/N\\ for every protein, and with a
property weight the mean weight of a contact divided by \\N\\.

| Weight  | R engine (tags and projects) | JAR engine, IDL | JAR engine, project |
|:--------|:-----------------------------|:----------------|:--------------------|
| None    | 1.315789e-02                 | 0.01315789      | no values (N1 0)    |
| HP      | 5.160335e-03                 | 0.005160335     | no values (N1 0)    |
| Mw      | 1.762358e+02                 | 176.2358        | no values (N1 0)    |
| TopDist | 3.273789e-01                 | 0.3273789       | no values (N1 0)    |

`wCO` of 1UBQ (`N1`).

**JAR engine.**

- *Project runs.* The project configuration creates `wCO` without its
  parameters (`new wCO()`, unlike every other contact index), so the
  contact test fails and every residue value is undefined: the residue
  table shows -9999, `N1` and `Ar` print 0 and the other invariants
  -9999, for every weight. IDL runs set the parameters per tag and are
  not affected.

### `wRWCO` and `wCO`

The residue-wise contact order has the numerator of `wCO` without the
division by the \\2N_c\\ contact ends of the protein:
\\\mathrm{wRWCO}\_i = 2N_c \\ \mathrm{wCO}\_i\\ for every residue and
every weight, with \\N_c\\ the number of contacts
(`wNc(None)_NO_PRT_N1`). Within a protein the two indices carry the same
information: invariants that do not depend on the scale (`CV`, `S`, `K`,
…) are equal, and the others differ by a power of \\2N_c\\. Between
proteins they differ by that factor, so either one together with the
number of contacts gives the other’s sums.

| Descriptor                | 1UBQ      |
|:--------------------------|:----------|
| wCO(TopDist)\_NO_PRT_N1   | 0.3273789 |
| wRWCO(TopDist)\_NO_PRT_N1 | 98.86842  |
| wNc(None)\_NO_PRT_N1      | 151       |
| wCO(HP)\_NO_PRT_CV        | 13.96666  |
| wRWCO(HP)\_NO_PRT_CV      | 13.96666  |

`wCO` and `wRWCO` of 1UBQ: with \\N_c\\ = 151, `wRWCO` is 302 times
`wCO`; their coefficients of variation are equal.

### Computation time of `wCLQ`

`wCLQ` is the most expensive contact index. For each residue the R
engine looks at every pair of its contacts, so its time grows with the
square of the number of contacts per residue, which the spatial cut-off
`s_cont` sets, and not faster than the other contact indices with the
length of the protein. At the default `s_cont` of 8 Å (about 4 contacts
per residue) it takes about as long as `wNc`; at 20 Å (about 60 contacts
per residue) about seven times as long.

**JAR engine.** ProtDCal checks every pair of residues of the chain for
each residue, so the time of `wCLQ` grows with the cube of the chain
length, against the square for the other contact indices: each doubling
of a chain multiplies it by about eight. For one chain of 864 residues
it takes about 67 s, against 4 s for `wNc` or `wCO` (ProtDCal 4.5,
`s_cont` 8 Å). Long chains and large data sets are much slower with
`wCLQ` in the project.

## Torsion angles and their classes

The classes follow Table SM-3 of the supporting information and the JAR
engine: the irregular class holds every angle that is neither helix-like
nor sheet-like, and the weight of a residue’s angle is the product of
the weights of the two residues that define the angle. Unlike the
secondary-structure groups, which need `HELIX` and `SHEET` records, the
classes come from the coordinates alone.

`Phi` and `Psi` are the backbone dihedral angles of residue \\i\\ in
degrees, from −180 to 180: \\\phi_i\\ is the torsion around
N–C\\\alpha\\ defined by the atoms C\\\_{i-1}\\, N\\\_i\\,
C\\\alpha_i\\, C\\\_i\\, and \\\psi_i\\ the torsion around C\\\alpha\\–C
defined by N\\\_i\\, C\\\alpha_i\\, C\\\_i\\, N\\\_{i+1}\\. The first
residue of each chain has no \\\phi\\ and the last no \\\psi\\; their
value is 0.

The six class indices give residue \\i\\ the weight of its angle when
the angle lies in the class, and 0 otherwise:

\\ \mathrm{wPhi\\X}\_i = \delta^{\phi X}\_i \\ w\_{i-1} w_i, \qquad
\mathrm{wPsi\\X}\_i = \delta^{\psi X}\_i \\ w_i w\_{i+1}, \qquad X \in
\\H, S, I\\, \\

where \\w\\ is the value of the weighting property of each residue (1
for `None`), so `wPhiH(None)` counts the residues with a helix-like
\\\phi\\. The classes are:

| Class | phi (degrees) | psi (degrees) |
|:---|:---|:---|
| H (helix-like) | \[−87, −27\] | \[−77, −17\] |
| S (sheet-like) | \[−159, −99\] | \[94, 154\] |
| I (irregular) | \[−180, −159), (−99, −87), (−27, 180\] | \[−180, −77), (−17, 94), (154, 180\] |

The bounds of H and S belong to the class. Every residue that has the
angle is in exactly one class. A residue without the angle (at a chain
end, or with a missing backbone atom) is in none and contributes 0 to
all three.

| Structure | wPhiH | wPhiS | wPhiI | wPsiH | wPsiS | wPsiI |
|:---|---:|---:|---:|---:|---:|---:|
| 1UBQ (76 residues, one chain) | 31 | 27 | 17 | 17 | 33 | 25 |
| 1UBQ without N of residue 10 and C of residue 30 | 29 | 27 | 16 | 16 | 33 | 23 |

Counts (`N1` of the unweighted classes) on 1UBQ: each angle puts 75
residues in a class, all but the first (for \\\phi\\) or the last (for
\\\psi\\). Without the two atoms, \\\phi\\ of residues 10, 30 and 31 and
\\\psi\\ of residues 9, 10 and 30 cannot be computed, so 72 residues
remain in each case. The JAR engine gives the same numbers in both rows.

**JAR engine.** The JAR computes exactly these classes and weights
(`wPhiH` … `wPsiI` in the source; on 1BNI, `wPsiS(Mw)` 519,418 and
`wPhiH(HP)` −45.27 are reproduced exactly), so its values and the R
engine’s agree, except with modifiers: the JAR engine loses the protein
when a torsion-class index has a modifier other than `NO`; the R engine
accepts every modifier.

## Reference

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.

Plaxco, K.W., Simons, K.T. and Baker, D. (1998) Contact order,
transition state placement and the refolding rates of single domain
proteins. *Journal of Molecular Biology*, 277, 985-994.
