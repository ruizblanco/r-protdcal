# Invariants: information content

An invariant reduces the values of one index over the residues of a
group to one number. In this table, \\L_1, \dots, L_N\\ are the values
of the index (after the modifier) for the \\N\\ residues of the group,
and \\K\\ is the number of bins, given in the descriptor tag (`MI5`,
`SI50`, …) or by the `bins` setting of a project.

The formulas are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
Where the JAR engine (the original ProtDCal 4 program, available as
[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md))
gives other values, an orange note says so; [the JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes.

Choosing the number of bins. The information content measures how evenly
the values of an index spread over its range, in bits: 0 when all
residues fall in one bin, \\\log_2 K\\ at most. With few residues per
bin the measure mostly reflects the group size, so choose \\K\\ well
below the number of residues of the groups (for whole proteins of
100-300 residues, 5 to 20 bins are typical). `TI` grows with the group
size, `SI` is normalized by it.

## Bins

The range of the values is divided into \\K\\ bins of equal width \\w =
(L\_\text{max} - L\_\text{min})/K\\. Bin \\b\\ holds the values in
\\\[L\_\text{min} + (b-1)w,\\ L\_\text{min} + bw)\\; the last bin is
closed and also holds the maximum. A value on an inner edge belongs to
the upper bin. Residue \\i\\ falls in bin

\\b_i = \min\left( \left\lfloor \frac{L_i - L\_\text{min}}{w}
\right\rfloor + 1,\\ K \right),\\

and \\N_k\\ is the number of residues in bin \\k\\, so that \\N_1 +
\dots + N_K = N\\.

## Table

| Acronym | Formula | Description |
|----|----|----|
| `MI<K>` | \\MI = -\sum\_{k=1}^{K} \dfrac{N_k}{N} \log_2 \dfrac{N_k}{N}\\ | Mean information content (Shannon entropy of the bin frequencies, in bits); empty bins contribute 0. |
| `TI<K>` | \\TI = N \log_2 N - \sum\_{k=1}^{K} N_k \log_2 N_k = N \cdot MI\\ | Total information content. |
| `SI<K>` | \\SI = \dfrac{TI}{N \log_2 N} = \dfrac{MI}{\log_2 N}\\ | Standardized information content, between 0 and 1. |

Special cases:

- All values equal (\\L\_\text{max} = L\_\text{min}\\): `MI`, `TI` and
  `SI` are 0.
- Fewer than two residues, an empty group, or an undefined residue
  value: undefined (`NA`; the JAR engine prints -9999).

`MI` is at most \\\log_2 K\\ and at most \\\log_2 N\\. With \\K = 1\\
every value is in the one bin and all three invariants are 0.

## The maximum in the last bin

The R engine uses exactly \\K\\ bins, with the maximum in the last bin,
as Table SM-9 defines; the note below describes the JAR engine.

**JAR engine.** The JAR (`Classics`) builds the bins by adding the width
to the edges repeatedly, \\\[L\_\text{min}, L\_\text{min} + w)\\,
\\\[L\_\text{min} + w, L\_\text{min} + 2w)\\, …, while the lower edge
does not exceed the maximum. As every bin is open above, the maximum
normally falls in a bin \\K + 1\\ of its own; occasionally the rounding
of the repeated additions leaves the last edge just above the maximum,
which then falls in bin \\K\\. Consequences:

- the sums run over \\K + 1\\ bins, and `MI` can exceed \\\log_2 K\\;
- with \\K = 1\\, `MI` is not 0: the maximum (and any value equal to it)
  forms a second bin;
- values in the last bin of the R engine are split into two groups, the
  maximum and the rest; where the last bin holds only the maximum, the
  two engines agree.

Its values cannot be converted; they must be recalculated. Where a value
lies exactly on an edge, the JAR engine’s bin depends on the last bits
of the additions.

## Worked example

Six residue values, \\L = (1, 2, 3, 4, 4.5, 5)\\, given as a custom
property of the residues of the sequence `ARNDCQ` and aggregated over
the whole protein:

| Invariant | Bin counts, R engine | R engine | Bin counts, JAR engine | JAR engine |
|:----------|:---------------------|---------:|:-----------------------|-----------:|
| MI1       | 6                    |   0.0000 | 5, 1                   |     0.6500 |
| TI1       | 6                    |   0.0000 | 5, 1                   |     3.9000 |
| SI1       | 6                    |   0.0000 | 5, 1                   |     0.2515 |
| MI4       | 1, 1, 1, 3           |   1.7920 | 1, 1, 1, 2, 1          |     2.2520 |
| TI4       | 1, 1, 1, 3           |  10.7500 | 1, 1, 1, 2, 1          |    13.5100 |
| SI4       | 1, 1, 1, 3           |   0.6934 | 1, 1, 1, 2, 1          |     0.8710 |

With \\K = 4\\ the bins have width 1 and the last, \\\[4, 5\]\\, holds
4, 4.5 and 5; the JAR engine puts 5 in a fifth bin \\\[5, 6)\\.

## Reference

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.
