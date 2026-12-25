# ProtDCal descriptors in R

ProtDCal computes numerical descriptors of proteins, from sequences and
from 3D structures, for use as features in machine learning and QSAR
models. These pages explain what each descriptor measures, how it is
computed and which parameters control it, so that you can choose the
descriptors of a feature set with its mechanistic meaning in mind. They
follow the order of the tables of the supporting information (SI) of the
ProtDCal article (Ruiz-Blanco et al. 2015) and replace them for the R
engine.

## Anatomy of a descriptor

Every descriptor is named by a tag `INDEX_MODIFIER_GROUP_INVARIANT`, for
example `HP_AC2_NPR_Ar`:

1.  **Index**: a value for every residue, such as the hydrophobicity
    `HP` of its amino acid ([residue
    properties](https://ruizblanco.github.io/r-protdcal/articles/sm04-residue-properties.md)),
    or a structural quantity such as its accessible area `A`, its number
    of contacts `wNc(None)` or its electrostatic energy `DGel`
    (structures only:
    [thermodynamic](https://ruizblanco.github.io/r-protdcal/articles/sm01-thermodynamic.md)
    and
    [topographic](https://ruizblanco.github.io/r-protdcal/articles/sm03-topographic.md)
    indices).
2.  **Modifier**: optionally mixes each residue’s value with those of
    its neighbours in the sequence (`AC2`: autocorrelation at lag 2;
    `NO`: none;
    [modifiers](https://ruizblanco.github.io/r-protdcal/articles/sm10-modifiers.md)).
3.  **Group**: the residues that are aggregated (`NPR`: the non-polar
    residues; `PRT`: the whole protein;
    [groups](https://ruizblanco.github.io/r-protdcal/articles/sm11-groups.md)).
4.  **Invariant**: how the values of the group are summarized into one
    number (`Ar`: arithmetic mean;
    [norms](https://ruizblanco.github.io/r-protdcal/articles/sm06-norms.md),
    [means](https://ruizblanco.github.io/r-protdcal/articles/sm07-means.md),
    [statistics](https://ruizblanco.github.io/r-protdcal/articles/sm08-statistical-invariants.md),
    [information
    content](https://ruizblanco.github.io/r-protdcal/articles/sm09-information.md)).

`HP_AC2_NPR_Ar` is thus the mean, over the non-polar residues, of the
product of each residue’s hydrophobicity with that of the residues two
positions away.
[`pdc_catalog()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
lists every index, modifier, group, invariant and weight, with what each
engine calculates, and
[`pdc_parse_descriptors()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)
splits tags into their parts.

``` r

library(protdcal)
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "GSHMLEDPVKLLE")
pdc_calculate(seqs, c("HP_NO_PRT_Ar", "HP_AC2_NPR_Ar", "Z1_NO_PCR_N1"))

# Structures, with a project that crosses indices, groups and invariants:
project <- pdc_project(c("HP", "wNc", "DA"), groups = c("PRT", "SUP", "HEX"),
                       invariants = c("N1", "Ar", "V"),
                       settings = list(percent_area = 25), input = "pdb")
pdc_calculate("structures/", project = project, workers = 4, drop_trivial = TRUE)
```

## Building a feature set

- **Sequences or structures.** Residue properties, modifiers and the
  sequence thermodynamic indices work on sequences; everything else
  needs a structure. Structure descriptors capture packing, burial and
  contacts that no sequence descriptor sees, at the cost of needing a
  reliable model.
- **Extensive or intensive.** Norms (`N1`, `N2`, `N3`) grow with the
  size of the protein or group; means and statistics do not. Combine
  both kinds when proteins of different lengths are compared.
- **Fewer, better columns.** A project crosses every index with every
  modifier, group and invariant, which quickly gives thousands of
  columns. `drop_trivial = TRUE` removes those that are empty or
  constant for your proteins, and [composite
  descriptors](https://ruizblanco.github.io/r-protdcal/articles/composites.md)
  lists descriptors that are sums or differences of others.
- **Residue values.** `pdc_calculate(..., residues = TRUE)` also returns
  the value of every index of the request for every residue, after its
  modifier
  ([`pdc_residues()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)):
  one row per residue, one column per `INDEX_MODIFIER`. Use them to see
  which residues drive a descriptor, to colour a structure, or as
  features of residue-level models (binding sites, post-translational
  modifications, mutations).
- **Reproducibility.** Every result records the package version and the
  version and SHA-256 of the constants file it was computed with
  (`attr(result, "engine")`).

## The R engine

The R engine is the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
It goes beyond a port of the original Java program: it aims at

- **performance**: no Java, proteins calculated in parallel
  (`workers =`), every index computed once per protein;
- **consistency**: definitions that follow the published descriptors and
  physical sense, the same rules for sequences, structures and projects,
  and no silent gaps (undefined values are `NA`);
- **reproducibility**: values that do not depend on the order of the
  residues or on where a structure lies in space, and every constant in
  one versioned file
  ([`pdc_constants()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md));
- **documentation**: these pages, which give the formula behind every
  value.

Its values therefore differ from those of the original program, ProtDCal
4, for some descriptors; these differences are expected and intended.
ProtDCal 4 remains available as the JAR engine
([`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)),
to reproduce feature sets computed with it; the [JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
lists every difference and how much it matters.

**Constants.** Every fixed constant of the indices and functions (radii,
hydrogen-bond geometry and energies, unfolded areas, energy constants,
the weights of the project functions) is set in the constants file of
the package, `inst/constants/r-engine.yml`, with its unit and source;
[`pdc_constants()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
lists them. The constants of the energy terms and of the project
functions are fitted to the R engine’s own terms (see [the
functions](https://ruizblanco.github.io/r-protdcal/articles/sm05-functions.html#fitted-constants)).
Results record the version and SHA-256 of the file.

Boxes on these pages:

How the JAR engine (ProtDCal 4) differs, where it does.

A composite descriptor, built from other descriptors: its value changes
when a parameter of a base descriptor changes ([composite
descriptors](https://ruizblanco.github.io/r-protdcal/articles/composites.md)).

Values shown in the tables are computed by the R engine of the package
when the pages are built.

## Pages

| SI table | Subject | Page |
|----|----|----|
| SM-1 | Thermodynamic indices of structures: hydrogen bonds, water molecules, hydrophobic, electrostatic, Lennard-Jones and torsion energies | [sm01-thermodynamic](https://ruizblanco.github.io/r-protdcal/articles/sm01-thermodynamic.md) |
| SM-2 | Thermodynamic indices of sequences: water molecules and hydrophobic term of the unfolded chain (`W(U)`, `Gw(U)`, `Gs(U)`) | [sm02-sequence-thermodynamic](https://ruizblanco.github.io/r-protdcal/articles/sm02-sequence-thermodynamic.md) |
| SM-3 | Topographic indices of structures: accessible areas, contacts, compactness, torsion angles | [sm03-topographic](https://ruizblanco.github.io/r-protdcal/articles/sm03-topographic.md) |
| SM-4 | Residue properties, and custom properties read from a file | [sm04-residue-properties](https://ruizblanco.github.io/r-protdcal/articles/sm04-residue-properties.md) |
| SM-5 | Project functions: free-energy and folding-rate models | [sm05-functions](https://ruizblanco.github.io/r-protdcal/articles/sm05-functions.md) |
| SM-6 | Invariants: norms `N1`, `N2`, `N3` | [sm06-norms](https://ruizblanco.github.io/r-protdcal/articles/sm06-norms.md) |
| SM-7 | Invariants: means `Ar`, `P2`, `P3`, `G`, `M` | [sm07-means](https://ruizblanco.github.io/r-protdcal/articles/sm07-means.md) |
| SM-8 | Invariants: variance, skewness, kurtosis, percentiles | [sm08-statistical-invariants](https://ruizblanco.github.io/r-protdcal/articles/sm08-statistical-invariants.md) |
| SM-9 | Invariants: information content `MI`, `TI`, `SI` | [sm09-information](https://ruizblanco.github.io/r-protdcal/articles/sm09-information.md) |
| SM-10 | Modifiers `AC`, `GR`, `KH`, `IB`, `ES` | [sm10-modifiers](https://ruizblanco.github.io/r-protdcal/articles/sm10-modifiers.md) |
| SM-11 | Groups of residues | [sm11-groups](https://ruizblanco.github.io/r-protdcal/articles/sm11-groups.md) |
| — | Composite descriptors and the parameters they depend on | [composites](https://ruizblanco.github.io/r-protdcal/articles/composites.md) |
| — | The JAR engine (ProtDCal 4.5): when to use it, where its values differ | [jar-engine](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md) |

## Reference

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.
Supporting information, Tables SM-1 to SM-11.
