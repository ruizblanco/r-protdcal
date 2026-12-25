# Groups of residues

A group selects the residues of a protein whose (modified) index values
an invariant aggregates (Tables SM-6 to SM-9). A descriptor is the
combination index, modifier, group and invariant, for example
`HP_AC2_NPR_Ar`.

The definitions are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
Where the JAR engine (the original ProtDCal 4 program, available as
[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md))
does something else, an orange note says so; [the JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes.

Choosing groups. Groups let a descriptor focus on the residues that
matter for a property: the charged residues for electrostatics (`PCR`,
`NCR`), the non-polar ones for hydrophobic effects (`NPR`, `ALR`,
`ARM`), the residues of helices or strands (`HEX`, `SHT`), or those on
the surface (`SUP<p>`) or in the core (`INT<p>`) of a structure. `PRT`
describes the whole protein. Custom groups select regions by position,
such as a signal peptide, a binding loop or the termini, and keep the
same meaning for every protein of a data set as long as the positions
are aligned.

## Property-based groups (Table SM-11)

| Acronym | Residues | Description |
|:---|:---|:---|
| `AHR` | ALA, CYS, GLN, GLU, HIS, LEU, LYS, MET | Common residues in alpha-helix motifs. |
| `BSR` | ILE, PHE, THR, TRP, TYR, VAL | Common residues in beta-sheet motifs. |
| `RTR` | ASN, ASP, GLY, PRO, SER | Common residues in reverse-turn motifs. |
| `PCR` | ARG, HIS, LYS | Positively charged residues. |
| `NCR` | ASP, GLU | Negatively charged residues. |
| `UCR` | ASN, CYS, GLN, SER, THR, TYR | Uncharged residues. |
| `ARM` | HIS, PHE, TRP, TYR | Aromatic residues. |
| `ALR` | ALA, GLY, ILE, LEU, MET, PRO, VAL | Aliphatic residues. |
| `UFR` | GLY, PRO | Common residues promoting unfolding or distorted regions. |
| `NPR` | ALA, GLY, ILE, LEU, MET, PHE, PRO, TRP, VAL | Non-polar residues. |
| `PLR` | ARG, ASN, ASP, CYS, GLN, GLU, HIS, LYS, SER, THR, TYR | Polar residues. |

Both engines use exactly the residues of Table SM-11 (checked when this
document is rendered).

## Other groups

| Group | Residues | Input |
|----|----|----|
| `PRT` | every residue of the protein | sequences and structures |
| `ALA`, `ARG`, …, `VAL` | the residues of one type (three-letter code) | sequences and structures |
| `HEX`, `SHT`, `TRN` | residues in helices, sheets and turns, from the `HELIX`, `SHEET` and `TURN` records of the PDB file | structures |
| `RCL` | residues in none of these records (random coil) | structures |
| `INT<p>`, `SUP<p>` | internal and superficial residues: solvent-accessible area below, or at least, \\p\\ % of the unfolded area | structures |
| custom | ranges of sequence positions (`groups = list(name = rbind(c(from, to), ...))`) | sequences and structures |

## Every combination is calculated; trivial columns can be removed

The R engine calculates every combination of index, modifier, group and
invariant, whether requested by tag or produced by the expansion of a
project. Instead of a fixed list of forbidden combinations, an option
removes the columns that turn out to be trivial for the proteins
calculated: columns without any defined value, and columns whose defined
values are all equal (variance 0).

Some combinations are constant by construction. The value of an
unmodified property is the same for every residue of one type, so over
the group `ALA` the mean, the maximum and the median of `Mw` are 71 for
any protein that contains alanine, the variance is 0, and all are
undefined for proteins without it. Such columns add nothing to a data
set. Rather than enumerate them, a list that would have to be documented
and kept up to date for every new index, modifier or invariant, the R
engine removes them by inspecting the values:

- `pdc_calculate(..., drop_trivial = TRUE)` removes the trivial columns
  from the result and names them in the attribute `trivial`;
- `pdc_trivial_columns(x)` returns their names for any result of
  [`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md),
  so that columns chosen on one data set can be dropped in another.

A column is **trivial** when it has no defined value (`NA`; -9999 in the
output of the JAR engine), or when its defined values are all equal
within a relative tolerance of \\10^{-10}\\, which absorbs the rounding
of sums of identical values. Undefined values do not count: a column
equal to 71 wherever alanine occurs and undefined elsewhere is trivial.
A column with a single defined value among several proteins is trivial
too. With only one protein, only columns without any defined value are
trivial.

**Triviality depends on the data set.** The rule looks at the values, so
it also removes columns that are constant only for the proteins at hand,
and it keeps combinations that are constant by construction when their
values vary for another reason:

- In a set where every protein contains a tryptophan, `Mw_NO_PRT_MX` is
  186 for all of them and is removed, although it can vary in another
  set.
- `I50` of a residue-type group is 0 for two or more residues of that
  type and the residue’s value for one, so it varies with the number of
  such residues and is kept.

Decide which columns to drop on the whole data set, or on the training
set of a model, and drop the same columns elsewhere; results calculated
in parts should be combined first.

**JAR engine.** The JAR leaves a fixed list of combinations out of its
output, whatever the data, without a message (`Environment` lists the
restricted indices and invariants):

- with the modifier `NO`, the 15 built-in property indices and `Gs(U)`
  give only `N1`, `N2` and `N3` over residue-type groups; every other
  invariant is missing from the output;
- `Gw(U)` with `NO` gives nothing over the residue types without water
  molecules (ALA, CYS, GLY, ILE, LEU, MET, PHE, PRO, VAL) and over `ALR`
  and `UFR`;
- `W(U)`, `Gw(U)` otherwise, custom properties and every index with a
  modifier (`AC`, `GR`, `KH`, `IB`, `ES`) give every invariant.

The list is documented nowhere and does not follow from the values: it
keeps `N1`, which varies with the number of residues, and removes `I50`,
which can vary (see above). In an IDL run a left-out tag also shifts the
labels of later information-content columns. The JAR wrapper of the
package refuses the left-out tags before running Java.

### Worked example

Twenty random sequences of 60 to 200 residues; `Mw`, `HP`, `Gw(U)` and
`W(U)` unmodified, over `PRT`, `NPR`, `UFR`, `ALA` and `TRP`, with every
invariant:

|                                                    | Columns |
|:---------------------------------------------------|--------:|
| Columns of the project                             |     420 |
| Left out by the JAR engine                         |     114 |
| Trivial in this data set (removed by drop_trivial) |     137 |
| Left out by the JAR engine and trivial             |     114 |
| Left out by the JAR engine, not trivial            |       0 |
| Trivial, not left out by the JAR engine            |      23 |

Left out by the JAR engine but kept here: none.

Removed here although the JAR engine gives them: `Mw_NO_PRT_MN`,
`Mw_NO_NPR_MN`, `Mw_NO_UFR_Q3`, `Mw_NO_UFR_RA`, `Mw_NO_UFR_MN`,
`Mw_NO_UFR_MX`, `HP_NO_PRT_RA`, `HP_NO_PRT_MN`, `HP_NO_PRT_MX`,
`HP_NO_NPR_RA`, `HP_NO_NPR_MN`, `HP_NO_NPR_MX`, `HP_NO_UFR_Q3`,
`HP_NO_UFR_RA`, `HP_NO_UFR_MN`, `HP_NO_UFR_MX`, `Gw(U)_NO_PRT_Q3`,
`Gw(U)_NO_PRT_MX`, `Gw(U)_NO_NPR_Q3`, `Gw(U)_NO_NPR_Q1`,
`Gw(U)_NO_NPR_MX`, `Gw(U)_NO_NPR_Q2`, `Gw(U)_NO_NPR_I50`.

## Custom ranges beyond the last residue

A custom group is the union of its ranges of sequence positions.
Positions after the last residue are left out, so a range that starts
inside the protein and ends after it keeps its residues up to the end,
and a range that starts after the end contributes nothing. A group
without any residue has undefined invariants (`NA`).

**JAR engine.** The JAR ignores a range whose end lies after the last
residue completely, wherever it starts; a range that ends exactly at the
last residue is used. On a 20-residue protein, `18 0 25 0` gives an
empty group (-9999) instead of positions 18-20, and `3 0 4 0` plus
`18 0 25 0` gives only positions 3-4. The same group therefore covers
different parts of proteins of different lengths.

## Structures: chains and secondary-structure records

Every residue is counted once in every group, whatever its chain
identifier; the `HELIX`, `SHEET` and `TURN` records of a chain with a
blank identifier are read like any other; and a residue listed in
several records of the same kind is a member of `HEX`, `SHT` or `TRN`
once.

The structure groups follow from the records: `HEX`, `SHT` and `TRN`
hold the residues between the first and last residue of their records,
and `RCL` the residues in no record. Both engines skip a record whose
first or last residue is not in the structure. The R engine reads the
chain identifier from its column, so a digit identifier is a chain like
any other.

**JAR engine.**

- *Chains other than `A`.* The JAR’s reader stores the residues of a
  chain whose identifier is not `A` (and not blank) a second time, so
  every residue appears twice in `PRT`, in the residue-type groups and
  in the property groups (the secondary-structure groups are not
  affected). 1UBQ relabelled as chain B gives 152 residues instead of
  76, twice the `N1` of every index, the same `Ar`, and a different `K`;
  pairwise indices (`DGel`, `DGLJ`, `HBd`, the contact indices) count
  both copies of each partner. Four of the 16 example structures of
  ProtDCal are concerned (1DIV_c, 1LMB_red, 1rlq_C, 2CI2).
- *Blank chain identifiers.* Every record is rejected as “not valid for
  the range”: `HEX`, `SHT` and `TRN` are empty (-9999) and `RCL` holds
  every residue. Three example structures are concerned (1FNF_10,
  1FNF_9, 1RFA).
- *Overlapping records.* A group is the concatenation of the ranges of
  its records, so a residue listed in two records counts twice: 1UBQ has
  36 `TRN` members for 19 residues, 1CSP 51 `SHT` members for 33
  (strands listed in two sheets). A digit chain identifier is read as
  part of the residue number in `HELIX` records, which are then
  rejected.

## Internal and superficial residues

`SUP<p>` holds the superficial residues and `INT<p>` the internal ones,
and every tag uses its own threshold \\p\\, also when several thresholds
appear in one calculation.

A residue is superficial at threshold \\p\\ when its solvent-accessible
area in the structure is at least \\p\\ % of its area in the unfolded
state (the areas of maximum exposure of Table SM-3), and internal
otherwise. `SUP<p>` holds the superficial residues, the same ones that
`wSp` counts with `percent_area = p`, and `INT<p>` the others. The two
groups of one threshold are therefore complementary. A residue exactly
at \\p\\ % is superficial, as in the JAR engine, so with \\p = 0\\ every
residue is superficial and `INT0` is empty (undefined invariants, `NA`).
In a tag, the threshold is part of the group (`INT25`, `SUP12.5`). In a
project, the groups `INT` and `SUP` take the parameter `area`
(`percent_area`, default 5). The water indices `W(F)`, `Gw(F)` and `DGw`
use a fixed rule of their own (5 %; Table SM-1).

Choosing the threshold. Small thresholds (5-10 %) separate the buried
core from everything else; larger ones (25-50 %) keep only the clearly
exposed residues in `SUP`. Since the unfolded area is that of a fully
extended chain, few residues of a folded protein exceed 60 % of it, so
thresholds above that leave `SUP` nearly empty (see the example below).

**Composite groups.** `INT<p>` and `SUP<p>` compare the residue areas
with the unfolded areas: their members change whenever the surface
parameters or the unfolded areas change. See [composite
descriptors](https://ruizblanco.github.io/r-protdcal/articles/composites.md).

| Group | R engine | JAR engine, project | JAR engine, IDL, one tag | JAR engine, IDL, four tags |
|:---|:---|:---|:---|:---|
| `INT0` | empty (NA) | empty (-9999) | 76 |  |
| `SUP0` | 76 | 76 | 76 |  |
| `INT5` | 15 | 15 | 15 | 24 |
| `SUP5` | 61 | 61 | 15 | 24 |
| `INT25` | 32 | 24 | 24 | 24 |
| `SUP25` | 44 | 52 | 24 | 24 |
| `INT95` | 76 | 65 | 65 |  |
| `SUP95` | empty (NA) | 11 | 65 |  |

Members of the groups of 1UBQ (76 residues), counted as the `N1` of a
property equal to 1 for every residue. The R engine gives the same
counts when each tag is calculated on its own. The JAR engine compares
with its own unfolded areas, 57-84 % of the R engine’s, and its residue
areas are 6-10 % larger. So even where its rule is right, as in project
runs, its groups differ above small thresholds: both give 61 superficial
residues at 5 %, but 44 at 25 % in the R engine against 52. The unfolded
area is that of the residue in a fully extended chain; the most exposed
residue of 1UBQ, the C-terminal glycine, reaches 68 % of it, so `SUP95`
is empty (Table SM-3).

**JAR engine.**

- *`SUP<p>` holds the internal residues in IDL runs.* For each `INT` or
  `SUP` tag of an IDL file, the JAR’s group builder stores the
  superficial residues under the tag’s group and then the internal ones
  under the same name, replacing them. `INT<p>` and `SUP<p>` therefore
  both hold the internal residues. If no residue is internal, both hold
  the superficial ones instead: `INT0.0` of 1UBQ gives all 76 residues.
  Project runs use another builder that files the two sets correctly
  under `INT` and `SUP`.
- *One group for all thresholds in IDL runs.* When the IDL file is read,
  the threshold is cut from the group name (`SUP25.0` becomes `SUP`).
  All `INT` tags of the file therefore share one group, and all `SUP`
  tags another; every column of a group gets the same residues, those of
  one of the thresholds. With `INT5.0`, `SUP5.0`, `INT25.0` and
  `SUP25.0` in one file, all four columns give the 24 internal residues
  at 25 %. `INT25.0` together with `INT5.0` gives 15 twice. A project
  has a single threshold and is not affected.
- *Other restrictions.* In IDL runs, `INT` and `SUP` fail (“Error
  creating the groups”, empty row) unless a tag with an area index or a
  secondary-structure group comes before them. A threshold is required
  and is written with one decimal (`INT5` becomes `INT5.0`).
- *Unfolded areas.* The engine’s threshold applies to its own table of
  unfolded areas, which folded residues can exceed (up to 164 % of it in
  1UBQ). The rule of the R engine with that table gives the engine’s
  project counts (15 internal and 61 superficial residues at 5 %); with
  the areas of maximum exposure it gives the same at 5 % and fewer
  superficial residues at higher thresholds (44 against 51 at 25 %, with
  the R engine’s residue areas).

## Reference

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.
