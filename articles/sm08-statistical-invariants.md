# Invariants: statistics

An invariant reduces the values of one index over the residues of a
group to one number. In this table, \\L_1, \dots, L_N\\ are the values
of the index (after the modifier) for the \\N\\ residues of the group,
\\\bar{L}\\ is their arithmetic mean and \\d_i = L_i - \bar{L}\\.
\\L\_{(1)} \le \dots \le L\_{(N)}\\ are the same values in ascending
order.

The formulas are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
Where the JAR engine (the original ProtDCal 4 program, available as
[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md))
gives other values, an orange note says so; [the JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes.

Choosing statistics. These invariants describe the spread and the shape
of the distribution of an index within a group, which the norms and
means do not. `V` and `DE` measure the spread, `S` its asymmetry and `K`
the weight of its tails; the percentiles, `I50` and `RA` are robust
alternatives that outliers affect less. Shape statistics need enough
residues to be meaningful: `S` and `K` are undefined below 3 and 4
residues and imprecise in small groups (for normal data the standard
deviation of `K` is about 1.3 with 10 values), so they are most useful
over whole proteins and large groups.

## Table

| Acronym | Formula | Description | Undefined (`NA`) when |
|----|----|----|----|
| `V` | \\V = \dfrac{1}{N-1} \sum\_{i=1}^{N} d_i^2\\ | Variance (unbiased sample variance). | \\N \< 2\\ |
| `DE` | \\DE = \sqrt{V}\\ | Standard deviation. | \\N \< 2\\ |
| `CV` | \\CV = DE / \bar{L}\\ | Coefficient of variation. | \\N \< 2\\ or \\\bar{L} = 0\\ |
| `S` | \\S = \dfrac{N}{(N-1)(N-2)} \\ \dfrac{\sum\_{i=1}^{N} d_i^3}{DE^3}\\ | Skewness: the standard sample skewness \\G_1\\. | \\N \< 3\\ or \\V = 0\\ |
| `K` | \\K = \dfrac{N(N+1) \sum\_{i=1}^{N} d_i^4 \\ - \\ 3 (N-1) \left( \sum\_{i=1}^{N} d_i^2 \right)^2}{(N-1)(N-2)(N-3) \\ DE^4}\\ | Kurtosis: the standard sample **excess** kurtosis \\G_2\\ (0 for a normal distribution). | \\N \< 4\\ or \\V = 0\\ |
| `RA` | \\RA = L\_{(N)} - L\_{(1)}\\ | Range. |  |
| `Q1` | \\Q1 = L\_{(\lfloor N/4 \rfloor + 1)}\\ | Percentile 25. |  |
| `Q2` | \\Q2 = L\_{(\lfloor N/2 \rfloor + 1)}\\ | Percentile 50 (median). |  |
| `Q3` | \\Q3 = L\_{(\lfloor 3N/4 \rfloor + 1)}\\ | Percentile 75. |  |
| `I50` | \\I50 = Q3 - Q1\\; for \\N = 1\\, \\I50 = L_1\\ | Interquartile range (see below for \\N = 1\\). |  |
| `MX` | \\MX = L\_{(N)}\\ | Maximum. |  |
| `MN` | \\MN = L\_{(1)}\\ | Minimum. |  |

Common rules:

- An empty group has undefined invariants. So does a group in which any
  residue value is undefined.
- Undefined results are `NA`. The JAR engine prints -9999, which a real
  result can also take.
- None of these invariants depends on the order in which the residues of
  the group are taken.

## Skewness `S`

The R engine computes the published formula: the standard sample
skewness \\G_1 = k_3 / k_2^{3/2}\\, the ratio of the unbiased cumulant
estimators (type 2 of Joanes and Gill 1998; also the `SKEW` function of
spreadsheets). It is 0 for symmetric values, changes sign for the mirror
image and does not depend on location or scale.

**JAR engine.** The JAR divides by \\N(N-2)\\ instead of \\(N-1)(N-2)\\:

\\S\_\text{JAR} = \frac{\sum\_{i=1}^{N} d_i^3}{(N-2)\\ DE^3} =
\frac{N-1}{N} \\ S .\\

It is still a skewness with the same sign, and it ranks groups of the
same size like \\S\\, but it is 33 % lower for \\N = 3\\, 10 % for \\N =
10\\ and 1 % for \\N = 100\\. Its values can be converted: \\S =
S\_\text{JAR} \cdot N/(N-1)\\.

## Kurtosis `K`

The R engine computes the published formula: \\G_2 = k_4 / k_2^2\\, the
standard sample excess kurtosis (type 2 of Joanes and Gill 1998; the
`KURT` function of spreadsheets). It is 0 for a normal distribution,
-1.2 for a uniform, 3 for a Laplace and 6 for an exponential
distribution, and lies between \\-2(N-1)/(N-3)\\ and \\N\\. The
supporting information calls it “Kurtosis”; it is the excess over the
normal value 3.

**JAR engine: its `K` is not a kurtosis.** In the JAR
(`Statistics.K_Kurtosis`) the loop that should add \\d_i^4\\ adds the
square of the running total of \\d_i^2\\. With \\A_i = d_1^2 + \dots +
d_i^2\\, in the order in which the engine visits the residues,

\\K\_\text{JAR} = \frac{N(N+1) \sum\_{i=1}^{N} A_i^2 \\ - \\ 3 (N-1)
A_N^2}{(N-1)(N-2)(N-3) \\ DE^4} .\\

Consequences:

- The value grows roughly as \\N^2/3\\ whatever the distribution: it
  measures mainly the size of the group (2,710 for `Mw` of a 78-residue
  protein, where \\G_2\\ is -0.22).
- It depends on the visiting order, which has no scientific meaning: a
  fixed order of residue types in the built-in groups, the iteration
  order of a Java hash table for residues of the same type, sequence
  order in custom range groups. The same values in another order give
  another \\K\_\text{JAR}\\.
- Its values cannot be converted to \\G_2\\; they must be recalculated.
- [`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
  returns the JAR’s values unchanged, with a warning of class
  `protdcal_kurtosis_warning` once per call.

## Size limits

The R engine computes the size factors of `S` and `K` in double
precision, so they cannot overflow; `S` and `K` follow the formulas
above for any group size.

**JAR engine.** The JAR multiplies the sizes as 32-bit integers.
\\(N-1)(N-2)(N-3)\\ in `K` exceeds \\2^{31} - 1\\ from \\N = 1,293\\,
and \\N(N-2)\\ in `S` from \\N = 46,342\\. From these sizes on, the
value changes sign or magnitude at random (on top of the differences
above).

## Percentiles

The percentiles take the value at the position \\pN + 1/2\\ rounded half
up, without interpolation: \\\lfloor pN + 1 \rfloor\\ for \\p = 1/4,
1/2, 3/4\\. For six values the median is therefore the fourth smallest
value, not the mean of the third and fourth.

## `I50` of one residue

`I50` of a group of one residue is that residue’s value, as in the JAR
engine, which treats one element as a special case.

## Variance

The variance and the standard deviation divide by \\N - 1\\, so that
\\S\\ and \\K\\ are the standard sample statistics \\G_1\\ and \\G_2\\.

## Worked example

Six residue values, \\L = (-3, -1, 0, 2, 5, -2)\\, given as a custom
property of the residues of the sequence `ARNDCQ` and aggregated over
the whole protein by the R engine:

| Invariant | R engine | JAR engine, where it differs |
|:----------|---------:|:-----------------------------|
| V         |   8.5670 |                              |
| DE        |   2.9270 |                              |
| CV        |  17.5600 |                              |
| S         |   0.9040 | 0.7533                       |
| K         |   0.2503 | 30.65                        |
| RA        |   8.0000 |                              |
| Q1        |  -2.0000 |                              |
| Q2        |   0.0000 |                              |
| Q3        |   2.0000 |                              |
| I50       |   4.0000 |                              |
| MX        |   5.0000 |                              |
| MN        |  -3.0000 |                              |

The JAR engine’s `K` assumes that the engine visits the residues in the
order given; for the same six values in reverse order it would be 48.08,
while \\G_2\\ stays 0.2503.

## References

- Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
  ProtDCal: a program to compute general-purpose-numerical descriptors
  for sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16,
  162.
- Joanes, D.N. and Gill, C.A. (1998) Comparing measures of sample
  skewness and kurtosis. *Journal of the Royal Statistical Society D*,
  47, 183-189.
