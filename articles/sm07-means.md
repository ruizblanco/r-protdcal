# Invariants: means

An invariant reduces the values of one index over the residues of a
group to one number. In this table, \\L_1, \dots, L_N\\ are the values
of the index (after the modifier) for the \\N\\ residues of the group.

The formulas are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
Where the JAR engine (the original ProtDCal 4 program, available as
[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md))
gives other values, an orange note says so; [the JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes.

Choosing means. Means describe the typical residue of a group and do not
grow with the number of residues, so they compare proteins of different
lengths on an equal footing. `Ar` is the usual choice; `P2` and `P3`
weight large values more, `G` and `M` small ones more. `G` and `M` are
best suited to indices that are positive (masses, areas, counts); for
signed indices (`HP`, `Z1`-`Z3`, energies) `Ar` and `P2` are easier to
interpret.

## Table

The acronyms are those of both engines (see the note on acronyms below).

| Acronym | Formula | Description |
|----|----|----|
| `Ar` | \\Ar = \dfrac{1}{N} \sum\_{i=1}^{N} L_i\\ | Arithmetic mean (power mean with \\\alpha = 1\\). |
| `P2` | \\P2 = \left( \dfrac{1}{N} \sum\_{i=1}^{N} L_i^2 \right)^{1/2}\\ | Quadratic mean (\\\alpha = 2\\). |
| `P3` | \\P3 = \operatorname{sign}(T) \\ \|T\|^{1/3}\\, with \\T = \dfrac{1}{N} \sum\_{i=1}^{N} L_i^3\\ | Cubic mean (\\\alpha = 3\\), signed as `N3` in Table SM-6. |
| `G` | \\G = \sigma \prod\_{i:\\ L_i \ne 0} \|L_i\|^{1/N'}\\ | Geometric mean. \\\sigma = -1\\ when more of the non-zero values are negative than positive, \\\sigma = 1\\ otherwise. |
| `M` | \\M = N' \Big/ \sum\_{i:\\ L_i \ne 0} \dfrac{1}{L_i}\\ | Harmonic mean (\\\alpha = -1\\). |

In `G` and `M`, zeros are left out of the product and of the sum of
reciprocals, and \\N'\\ depends on the option chosen for zeros (see
below): \\N' = N\\ with options 0 and 1, and \\N'\\ = the number of
non-zero values with option 2.

Undefined (`NA`; the JAR engine prints -9999):

- every mean of an empty group, or of a group in which any residue value
  is undefined;
- `G` and `M` of a group whose values are all 0;
- `M` when the reciprocals sum to 0 (for example the values 2 and -2).

None of the means depends on the order in which the residues are taken.

## Acronyms of the arithmetic and harmonic means

The documentation uses the acronyms of the code: `Ar` is the arithmetic
mean and `M` the harmonic mean.

A descriptor such as `HP_NO_PRT_M` is therefore the harmonic mean, not
the arithmetic one.

## Zeros in `G` and `M`

`G` and `M` of an empty group or of a group whose values are all 0 are
undefined (`NA`). In a group with zero and non-zero values the zeros are
skipped, and with options 0 and 1 they still count in the size \\N\\ of
the group. Option 1 is kept as an alias of option 0, so that existing
projects run unchanged.

The treatment of zeros is chosen separately for each mean
(`settings = list(geometric_zero = , harmonic_zero = )` in
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md),
fields 2 and 3 of the options line of a project, see below):

| Option | R engine |
|----|----|
| 0 | Zeros skipped, \\N' = N\\. |
| 1 | Alias of option 0: the mean is undefined (`NA`) only for an empty or all-zero group, as with every option. |
| 2 | Zeros skipped, \\N'\\ = the number of non-zero values. |

With this rule, a zero in a mixed group no longer makes `M` undefined:
since zeros are skipped, the reciprocal \\1/0\\ never enters the sum.
Only a group with no non-zero value has nothing to average.

**JAR engine.** In the JAR (`Means`):

- *All-zero group:* `G` is 0 under every option, and `M` is -9999. The
  code of `G` stores the missing-value code -9999 in a local variable
  but then returns 0.
- *Option 1:* `G` is 0 as soon as one value is 0. `M` is computed as
  with option 0 (the routines of options 0 and 1 are identical); -9999
  is never printed for a zero in a mixed group.
- Options 0 and 2 on mixed groups: as in the R engine.

For values (0, 2, 4, 8), option 1 gives `G` = 0 in the JAR and
\\64^{1/4} = 2.83\\ in the R engine; `M` is 4.571 in both.

## Sign of the geometric mean

The magnitude of `G` is the geometric mean of the absolute values of the
non-zero values; its sign is that of the majority of the non-zero
values: negative when more of them are negative than positive, positive
otherwise (also for a tie).

Table SM-7 takes the \\N\\-th root of the product, which is not a real
number when the product is negative and \\N\\ is even. Taking the root
of the absolute value alone would make `G` the same for \\(-2, 3)\\ and
\\(2, 3)\\: all information about the signs would be lost. A sign is
therefore kept, and the sign of the majority says whether the group is
dominated by negative or by positive values, as the sign of `Ar` does
for the arithmetic mean.

**JAR engine.** The JAR gives `G` the sign of the product: negative when
the number of negative values is odd. That sign depends on the parity of
a count rather than on the values: \\(-1, -2, -3, -4, 5)\\ gives a
positive `G` and \\(1, 2, 3, 4, -5)\\ a negative one, and over a
residue-type group of an index that is negative for that residue, `G`
alternates in sign with the number of such residues. Both engines give
the same magnitude, so the JAR engine’s values can be converted when the
signs of the values are known.

## Order of the two mean options in projects

The project parser is kept: field 2 of the options line sets the option
of the geometric mean and field 3 that of the harmonic mean. The
documentation, and the header that the package writes, name the fields
in that order.

Both engines read field 2 for `G` and field 3 for `M`, the order of
`parameter.cfg` (`geometricMeanOption`, then `armonicMeanOption`). The
package writes project files with the header in the same order:

    options(decimals,geometricMeanType,harmonicMeanType,windexID,datasetType,outputOrder):
    3,2,0,-1,fasta,true

Here the geometric mean uses option 2 and the harmonic mean option 0.
The JAR does not read the names (it only checks that the line starts
with `option`), so it runs these files unchanged. In R the options are
named: `geometric_zero` and `harmonic_zero`.

**Project files of ProtDCal 4.** The header written by ProtDCal’s own
interface names the fields the other way round,
`decimals,harmonicMeanType,geometricMeanType,...`; field 2 is
nevertheless the geometric mean option. The package reads files with
either header, with the same meaning.

## Worked example

Six residue values, \\L = (-3, -1, 0, 2, 5, -2)\\, given as a custom
property of the residues of the sequence `ARNDCQ` and aggregated over
the whole protein, with each option for zeros:

| Invariant | Option 0 | Option 1 | Option 2 | JAR engine, where it differs |
|:----------|---------:|---------:|---------:|:-----------------------------|
| Ar        |   0.1667 |   0.1667 |   0.1667 |                              |
| P2        |   2.6770 |   2.6770 |   2.6770 |                              |
| P3        |   2.5290 |   2.5290 |   2.5290 |                              |
| G         |  -1.9790 |  -1.9790 |  -2.2680 | option 1: 0                  |
| M         |  -5.2940 |  -5.2940 |  -4.4120 |                              |

`Ar`, `P2` and `P3` do not depend on the option. `G` is negative because
three of the five non-zero values are negative (the JAR engine gives the
same sign here, from the product of three negative values).

For the all-zero group of the sequence `NN`, `G` and `M` are NA under
every option; the JAR engine gives `G` = 0 and `M` = -9999.

## Reference

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.
