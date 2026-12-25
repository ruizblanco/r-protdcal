# Invariants: norms

An invariant reduces the values of one index over the residues of a
group to one number. In this table, \\L_1, \dots, L_N\\ are the values
of the index (after the modifier) for the \\N\\ residues of the group.

The formulas are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md);
the JAR engine (the original ProtDCal 4 program, available as
[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md))
computes the same values.

Choosing norms. Norms grow with the number of residues: they describe
the protein (or group) as a whole, as extensive quantities do. `N1` of
an index is its total over the group (`Mw_NO_PRT_N1` is the mass of the
residues, `DGel_NO_PRT_N1` the electrostatic energy of the protein).
`N2` and `N3` weight the large values more, `N3` more than `N2`. When
proteins of very different lengths are compared and size should not
dominate, combine norms with the means of [Table
SM-7](https://ruizblanco.github.io/r-protdcal/articles/sm07-means.md),
which do not grow with size.

## Table

| Acronym | Formula | Description |
|----|----|----|
| `N1` | \\N1 = \sum\_{i=1}^{N} L_i\\ | Sum of the values: the total of the index over the group. Equals the Manhattan norm (Minkowski, \\p = 1\\) when no value is negative. |
| `N2` | \\N2 = \left( \sum\_{i=1}^{N} L_i^2 \right)^{1/2}\\ | Euclidean norm (Minkowski, \\p = 2\\). |
| `N3` | \\N3 = \operatorname{sign}(T) \\ \|T\|^{1/3}\\, with \\T = \sum\_{i=1}^{N} L_i^3\\ | Signed cube root of the sum of cubes. Equals the Minkowski norm with \\p = 3\\ when no value is negative. |

Common rules:

- An empty group has undefined norms (`NA`; the JAR engine prints
  -9999). So does a group in which any residue value is undefined.
- The norms do not depend on the order in which the residues are taken.

## Signed values in `N1` and `N3`

`N1` and `N3` use the signed values, not their absolute values. For an
index whose values are never negative (`Mw`, `ISA`, areas, counts) this
makes no difference. For an index with negative values (`HP`, `Z1`-`Z3`,
`DHf`, `Xi`, `Gw(U)`, `Gs(U)`, energies, and any index after `ES`):

- `N1` is the total of the index over the group, which is how ProtDCal
  uses it throughout: `Mw_NO_PRT_N1` is the molecular weight of the
  residues, `DGel_NO_PRT_N1` the electrostatic energy of the protein.
  Positive and negative contributions cancel, as they do in the physical
  quantity.
- `N3` keeps the sign of the sum of cubes, so that it is dominated by
  the largest values with their sign.

For signed indices `N1` and `N3` are therefore not norms in the
mathematical sense (they can be negative or 0 for a non-zero group);
`N2` is always a norm.

## Worked example

Three residue values, \\L = (-3, -1, -2)\\, given as a custom property
of the residues of the sequence `ARN` and aggregated over the whole
protein:

| Invariant | Both engines | Table SM-6 (absolute values) |
|:----------|-------------:|-----------------------------:|
| N1        |       -6.000 |                        6.000 |
| N2        |        3.742 |                        3.742 |
| N3        |       -3.302 |                        3.302 |

## Reference

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.
