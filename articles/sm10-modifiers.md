# Modifiers

A modifier replaces the value \\L_i\\ of an index for residue \\i\\ by a
value that also depends on the other residues of the chain. Modifiers
work on the residues of a chain in sequence order, before the residues
are grouped; invariants (Tables SM-6 to SM-9) then aggregate the
modified values of a group. \\N\\ is the number of residues of the chain
and \\d\_{ij} = \|i - j\|\\ the distance between residues \\i\\ and
\\j\\ along the sequence. In a structure with several chains each chain
is modified separately (see below). The modifier `NO` leaves the values
unchanged.

The formulas are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
Where the JAR engine (the original ProtDCal 4 program, available as
[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md))
gives other values, an orange note says so; [the JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes.

What modifiers add. A residue property alone ignores the order of the
residues: two sequences with the same composition give the same `N1` or
`Ar`. Modifiers bring in the sequence context. `AC<k>` and `GR<k>`
relate each residue to the residues \\k\\ positions away (periodicities:
\\k = 3, 4\\ for helices, \\k = 2\\ for strands), `KH<m>` sums over
short segments, `IB` over adjacent pairs, and `ES` lets every residue
feel all the others, weighted by their distance. A modified index can be
combined with any group and invariant; a few lags (\\k\\ from 1 to 4)
and segment lengths (\\m\\ from 2 to 4) are a common starting point.

Two general rules apply to all modifiers:

1.  *Edge cases.* An operator that cannot be applied to a residue, or
    meets an edge case such as an empty vicinity, returns the residue’s
    unmodified value \\L_i\\.
2.  *Residue-level forms.* Where a published formula describes the whole
    protein, the per-residue values are defined so that their sum over
    all residues gives the published value. A factor that seems to
    deviate from the published formula for this reason is intended.

## Table

| Acronym | Formula of the R engine | Description | Unmodified value \\L_i\\ when |
|----|----|----|----|
| `AC<k>` | \\AC^k_i = L_i \sum\_{j:\\ d\_{ij} = k} L_j = L_i \\ (L\_{i-k} + L\_{i+k})\\ | Autocorrelation at distance \\k\\; neighbours outside the chain are left out. | no residue at distance \\k\\ |
| `GR<k>` | \\GR^k_i = \dfrac{1}{kN} \\ L_i \sum\_{j:\\ d\_{ij} = k} L_j\\ | Gravitational: the autocorrelation divided by the distance \\k\\ and by \\N\\ (published as \\GV\\). | no residue at distance \\k\\ |
| `KH<m>` | \\KH^m_i = \sum\_{\sigma \ni i,\\ \|\sigma\| \le m} \Big( \prod\_{j \in \sigma,\\ L_j \ne 0} \|L_j\| \Big)^{1/(2\|\sigma\|)}\\ | Kier-Hall connectivity: \\\sigma\\ runs over the segments of \\1\\ to \\m\\ consecutive residues that contain \\i\\; a segment whose values are all 0 contributes 0. | \\N \< m\\ |
| `IB` | \\IB_i = \dfrac{N-1}{2} \sum\_{j:\\ d\_{ij} = 1} (S_i S_j)^{-1/2}\\, with \\S_i = \sum\_{j:\\ d\_{ij} \le 1} \|L_j\|\\ | Ivanciuc-Balaban; \\S_i\\ sums the absolute values of residue \\i\\ and its neighbours. | \\N = 1\\; any of the sums \\S\\ in the formula is 0 |
| `ES` | \\ES_i = L_i + \sum\_{j \ne i} \dfrac{L_i - L_j}{(d\_{ij} + 1)^2}\\ | Electrotopological state. | never: the formula is defined for any chain |

## `AC` and `GR`: residues without a neighbour

A residue with no residue at distance \\k\\ keeps its value (rule 1), as
in the JAR engine. Table SM-10’s sum would give 0.

**JAR engine.** The JAR’s `GR` decides that a residue had no neighbour
by testing whether \\L_i (L\_{i-k} + L\_{i+k}) = L_i\\. When the
neighbours sum to exactly 1 the residue does have neighbours, but the
JAR leaves \\L_i\\ undivided by \\kN\\. The R engine applies the
operator. This happens for indices with values such as 0.5, or \\-0.8\\
and \\1.8\\ (`HP`).

## `KH`: the root of each segment

Both engines let each segment contribute the square root of the
geometric mean of its non-zero values, \\\big(\prod
\|L_j\|\big)^{1/(2\|\sigma\|)}\\, which keeps segments of different
lengths on the same scale as the values themselves.

The exponent uses the full length \\\|\sigma\|\\ of the segment even
when some of its values are 0 and left out of the product.

**JAR engine.** On a chain shorter than \\m\\ the JAR does not apply
`KH<m>` (“the residues length is short”). A project then keeps the
unmodified values, as the R engine does, but an IDL run reports 0.

## `IB`: the factor \\(N-1)/2\\

Both engines use the factor \\(N-1)/2\\, which follows from rule 2.

Table SM-10 gives the index of the whole chain,

\\IB = (N-1) \sum\_{\text{adjacent pairs } (i,\\j)} (S_i S_j)^{-1/2} .\\

Each adjacent pair enters the values of both of its residues, so

\\\sum\_{i=1}^{N} IB_i = \frac{N-1}{2} \sum\_{i=1}^{N} \sum\_{j:\\
d\_{ij} = 1} (S_i S_j)^{-1/2} = (N-1) \sum\_{\text{adjacent pairs}} (S_i
S_j)^{-1/2} = IB .\\

The invariant `N1` of the modified values over the whole protein
therefore equals the published index.

## `IB`: short chains and zero sums

- A chain of one residue has no neighbours: the residue keeps \\L_i\\
  (rule 1).
- Chains of two and three residues follow the formula. For two residues,
  \\S_1 = S_2 = \|L_1\| + \|L_2\|\\ and both values are \\\tfrac{1}{2} /
  S_1\\.
- If a sum \\S\\ in the formula of residue \\i\\ is 0, the formula
  cannot be applied and the residue keeps \\L_i\\ (rule 1). That value
  is 0, because every sum in the formula of residue \\i\\ contains
  \\\|L_i\|\\.

Both engines sum absolute values, which keeps \\S \ge 0\\; Table SM-10
writes \\S_i\\ without absolute values.

**JAR engine.**

- On a chain of one, the JAR returns the value itself but then
  multiplies it by \\(N-1)/2 = 0\\.
- Chains of two and three residues are lost with an
  `IndexOutOfBoundsException`.
- A zero sum \\S\\ counts as 1 (`SumVertex2`, `SumVertex3`), so zero
  residues beside a block of non-zero values get non-zero values.
- A residue gets “undefined” (left out of the sums, which looks like 0)
  only when it and its neighbours up to distance 2 are all 0. At the
  chain ends the test checks fewer residues, which makes the result
  asymmetric.

For a custom index with \\L = 0\\ for A and 3 for R, `IB` of the
sequence `RAAAAAAA` is \\3.5\\(1/3,\\ 1/3 + 1/\sqrt{3},\\ 1/\sqrt{3} +
1,\\ 0, \dots)\\ in the JAR and \\3.5\\(1/3,\\ 0,\\ 0,\\ 0, \dots)\\ in
the R engine.

## Structures with several chains

Modifiers are applied to each chain separately: for each chain, \\N\\ is
the number of residues of that chain, and only residues of the same
chain are neighbours or enter the sums: residues of two chains are never
at distance \\k\\, never share a `KH` segment or an `IB` vicinity, and
do not enter each other’s `ES`. The modified values of all chains are
then grouped and aggregated together. A sequence is one chain. So a
structure with chains A and B gives, for any modifier and the group
`PRT` with `N1`, the sum of the values of the two chains calculated as
separate proteins.

**JAR engine.** The modifier routines of the JAR also loop over the
chains, with \\N\\ the length of each chain, and so give the same
definition in projects. In IDL runs (the JAR wrapper’s runs) they append
the modifier to the index name inside that loop (`Mw` becomes `Mw_AC1`),
so the second chain reads its values under the extended name, finds none
and fails: `AC`, `GR`, `IB` and `ES` lose the structure (“Unexpected
error procesing the protein”, no output row) and `KH` gives 0.
Independently of modifiers, the JAR’s reader counts the residues of
chains other than A twice.

## Worked example

`HP` of the sequence `MKTAYIAK` (residue values, then the modified
values computed by the R engine):

| Residue |   HP |   AC1 |       GR2 |     KH3 |      IB |      ES |
|:--------|-----:|------:|----------:|--------:|--------:|--------:|
| M       |  1.9 | -7.41 | -0.083125 |  4.3440 | 0.57003 |  3.7936 |
| K       | -3.9 | -4.68 | -0.438750 |  7.5297 | 1.11270 | -7.4402 |
| T       | -0.7 |  1.47 | -0.026250 |  6.8868 | 1.25240 | -1.0833 |
| A       |  1.8 | -3.60 |  0.067500 |  7.5080 | 1.36100 |  3.7551 |
| Y       | -1.3 | -8.19 | -0.089375 |  7.9789 | 1.11180 | -3.7391 |
| I       |  4.5 |  2.25 | -0.590620 | 10.1030 | 0.85805 |  8.5916 |
| A       |  1.8 |  1.08 | -0.146250 |  7.9149 | 0.85654 |  3.1507 |
| K       | -3.9 | -7.02 | -1.096900 |  5.3806 | 0.45902 | -6.8283 |

The `IB` values sum to 7.5815, the index of Table SM-10 for the whole
chain (with the absolute values of the R engine).

## Reference

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.
