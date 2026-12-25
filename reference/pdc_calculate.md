# Calculate ProtDCal descriptors

`pdc_calculate()` calculates ProtDCal descriptors of protein sequences
and structures, ready to use as a feature table: one row per protein,
one column per descriptor. By default it uses the package's own R engine
(see
[`pdc_engine_r`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)),
which needs no Java; the original ProtDCal 4.5 program can be used
instead to reproduce feature sets computed with it. Both engines take
the same request and give the same kind of result. Proteins can be
calculated in parallel; each worker calculates all descriptors of its
share of the proteins. On request, the residue values behind the
descriptors are returned as well.

## Usage

``` r
pdc_calculate(x, descriptors = NULL, project = NULL, engine = pdc_engine_r(),
              properties = list(), groups = list(), settings = list(),
              workers = 1L, cluster = NULL, drop_trivial = FALSE,
              residues = FALSE)

pdc_residues(x)

pdc_catalog(type = NULL)

pdc_parse_descriptors(tags, properties = character(), groups = character())

pdc_read_fasta(paths)

pdc_read_pdb(paths)
```

## Arguments

- x:

  Proteins: a named character vector of sequences (the 20 standard
  uppercase residue letters), paths of FASTA or PDB files, or
  directories containing them. For `pdc_residues()`: a result of
  `pdc_calculate()` calculated with `residues = TRUE`.

- descriptors:

  Character vector of descriptor tags `INDEX_MODIFIER_GROUP_INVARIANT`,
  for example `"Mw_AC2_NPR_MI50"` or `"wNc(HP)_NO_PRT_Ar"`, or a feature
  set frozen with
  [`pdc_freeze`](https://ruizblanco.github.io/r-protdcal/reference/pdc_freeze.md),
  which brings its own custom resources, settings and engine. Supply
  either `descriptors` or `project`.

- project:

  A project (see
  [`pdc_project`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md))
  or the path of a `.proj` file. Its descriptors, custom properties,
  groups and settings are used; explicit arguments take precedence. Its
  functions (`DGfold`, `DGwat`, `DGconf`, `DGpack`, `ln(kf)`, `DGscr`,
  `DGHBd`), free-energy and folding-rate models built from the energy
  indices, are calculated for structures and appended as columns after
  the descriptors; they are undefined for sequences. Their weights are
  fitted to the R engine's own terms
  ([`pdc_constants`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)).

- engine:

  The calculation engine:
  [`pdc_engine_r()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
  (the default, or `"r"`) or
  [`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
  (or `"jar"`: ProtDCal 4.5 from the companion package protdcaljar); an
  engine description from
  [`pdc_engine`](https://ruizblanco.github.io/r-protdcal/reference/protdcal-api.md)
  is taken as the JAR engine. See
  [`pdc_engine_r`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md).
  With a feature set, the engine it was frozen with (the JAR of
  protdcaljar, or give
  [`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
  with another path); an engine given here must be the same.

- properties:

  Custom residue properties: a named list of 20 finite values each,
  named by one- or three-letter residue codes, or the paths of property
  files
  ([`pdc_read_properties`](https://ruizblanco.github.io/r-protdcal/reference/pdc_read_properties.md)).
  Names start with a letter and contain only letters and digits.

- groups:

  Named list of custom groups: two-column matrices (or vectors
  `c(from, to)`) of sequence positions.

- settings:

  Named list of settings: `geometric_zero` and `harmonic_zero` (0, 1 or
  2: treatment of zeros in `G` and `M`; with the R engine zeros are
  skipped and, with 0 and 1, counted in the group size, with 2 not
  counted; 1 is an alias of 0 there), and for structures `t_cont`,
  `s_cont`, `percent_area` (`wSp`; `INT` and `SUP` carry their own
  threshold in tags), `dHSG` (water indices; their surface rule is a
  fixed 5%) and `n` (kept for ProtDCal projects; no descriptor uses it).
  Settings are checked before any calculation, with the same rules as
  those of
  [`pdc_project`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md):
  `t_cont`, `s_cont`, `dHSG` and `n` are numbers of at least 0,
  `percent_area` a number from 0 to 100.

- workers:

  Number of parallel worker processes, at most one per chunk. The R
  engine splits the proteins into four chunks per worker; the JAR engine
  into one per worker, since each chunk starts Java. The JAR's heap
  (`memory_mb`) times the runs at once is checked against the memory of
  the machine: refused (`protdcal_insufficient_memory`) above its total
  memory, with a warning (`protdcal_memory_warning`) above the memory
  available now.

- cluster:

  Optional cluster from
  [`parallel::makeCluster()`](https://rdrr.io/r/parallel/makeCluster.html),
  used instead of `workers`. Its memory is not checked.

- drop_trivial:

  `TRUE` removes the columns that carry no information about these
  proteins: without any defined value, or with all defined values equal
  (see
  [`pdc_trivial_columns`](https://ruizblanco.github.io/r-protdcal/reference/pdc_trivial_columns.md),
  which also explains why this depends on the proteins calculated
  together). Their names are kept in the attribute `trivial`.

- residues:

  `TRUE` also returns the residue values, in the attribute `residues`;
  read them with `pdc_residues()`.

- type:

  Catalog part to list: `"index"`, `"modifier"`, `"group"`,
  `"invariant"`, `"weight"` or `"compatibility"`; `NULL` (the default)
  lists all parts.

- tags:

  Descriptor tags to parse.

- paths:

  File or directory paths.

## Details

**Descriptors.** A tag `INDEX_MODIFIER_GROUP_INVARIANT` names a
residue-level index (a property such as `HP`, or a structural index such
as `wNc` or `DGel`), an optional modifier that mixes each residue's
value with those of its neighbours in the sequence (`AC`, `GR`, `KH`,
`ES`, `IB`; `NO` for none), the group of residues it is aggregated over
(the whole protein `PRT`, a residue type, a property class, a
secondary-structure class, the surface or core `SUP<p>`, `INT<p>`, or a
custom group) and the invariant that aggregates it (norms, means,
statistics, information content). `pdc_catalog()` lists every part.
Every combination is calculated; a column without information for the
proteins at hand can be removed with `drop_trivial = TRUE`.

**Structures.** The R engine calculates every structure index and group,
and allows weighted contact indices such as `wNc(HP)`. From a PDB file
it reads the ATOM records of the first model (HETATM records, such as
waters, ligands and modified residues, are left out); where atoms have
alternate locations, each residue takes the first location listed in it,
so that all its atoms belong to one conformer. Accessible areas are
computed from the atoms of the file (hydrogens of the file left out, one
amide hydrogen per residue placed with ProtDCal's template). The
unfolded state used by `DA`, `DAnp`, the surface groups and the water
indices is the state of maximum exposure of each residue in an extended
chain, so the folded minus unfolded area is never positive. Modifiers
act on each chain of a structure separately. A modifier that cannot be
applied to a residue (no neighbour at the distance, a chain shorter than
the operator, a zero denominator) returns the residue's unmodified
value.

**Residue values.** Every descriptor aggregates residue values over a
group. With `residues = TRUE` the values themselves are returned, one
row per residue of every protein, in input order: the columns `id`,
`chain`, `position` (1 to the number of residues of the protein),
`number` and `icode` (residue number and insertion code of a PDB file;
`NA` and empty for sequences) and `residue` (one-letter code), then one
column per index and modifier of the request, named `INDEX_MODIFIER` as
in the tags (for example `HP_AC2` or `wNc(HP)_NO`). The R engine gives
the values after the modifier, so that the sum of `HP_AC2` over the
residues of a protein is its `HP_AC2_PRT_N1`. They serve to inspect a
descriptor residue by residue, to map it on a structure, or as features
of residue-level models. Project functions have no residue values. The
JAR engine returns the residue table of ProtDCal 4.5: unmodified values,
one column `INDEX_NO` per index.

**Relation to ProtDCal 4.** The definitions are those documented in the
descriptor reference of the package website
(<https://ruizblanco.github.io/r-protdcal/articles/descriptors.html>),
which also lists where the original program computes something else: for
example the exchanged GLN/GLU values of several property scales, the
skewness and kurtosis, the doubled residues of chains not named A, and
the accessible areas. Most descriptors agree with the JAR engine to a
relative difference of 1e-9. The JAR engine calculates sequences only,
and only the descriptors of the JAR wrapper's allowlist (see
[`pdc_engine_jar`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md));
it refuses anything else before starting Java.

## Value

`pdc_calculate()`: a data frame with column `id` and one column per
descriptor in the requested order (then one per project function), and
the attribute `engine`: a list naming the engine (`"r"` or `"jar"`) with
its provenance: for the R engine the package version and the version and
SHA-256 of its constants file, for the JAR engine the fingerprints of
the JAR and of Java, its settings, custom resources and limits, and the
SHA-256 of each run's input files, protein table and residue table.
Undefined values are `NA` with either engine. With
`pdc_engine_jar(tokens = TRUE)`, the attribute `tokens` holds the
numbers as the JAR printed them (a character matrix with the protein
identifiers as row names and the descriptors as column names; undefined
values are `"-9999"`). With `drop_trivial = TRUE`, the attribute
`trivial` names the columns removed. With `residues = TRUE`, the
attribute `residues` holds the residue values (see Details), which
`pdc_residues()` returns. The attribute `request` (the tags, project
functions, custom resources and settings) and the element `identity` of
`engine` (what makes two runs of the engine give the same values) are
what
[`pdc_freeze`](https://ruizblanco.github.io/r-protdcal/reference/pdc_freeze.md)
records. `pdc_catalog()`: a data frame with one row per identifier: its
`type` (catalog part), `id`, `family`, whether it needs a structure
(`structure`), the letter of its parameter if it takes one (`parameter`,
as `k` in `AC<k>`) and a `description`; then what each engine does with
it: `r` (the R engine calculates it) and `jar` (the JAR engine accepts
it; some combinations of accepted identifiers are still refused, as
`jar_limitations` explains), and the evidence of the JAR wrapper:
`jar_status`, `jar_source`, `jar_limitations` and `jar_evidence_sha256`
(the ProtDCal JAR the observation was made on). The part
`"compatibility"` lists index and group combinations that ProtDCal 4
leaves out of its output. A few identifiers of the ProtDCal 4 help are
calculated by neither engine (`r` and `jar` both `FALSE`). The attribute
`version` is the version of the catalog. `pdc_parse_descriptors()`: a
data frame with one row per tag and its parts (index, weight, modifier
and its parameter, group and its parameter, invariant and its bins), the
index family, whether the tag needs a structure, and `jar`: whether the
JAR engine calculates the tag (the R engine calculates every tag the
parser accepts). `pdc_read_fasta()`: a named character vector.

## Examples

``` r
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "GSHMLEDPV")
pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_AC2_NPR_Ar", "Z1_NO_PRT_K"))
#>   id Mw_NO_PRT_N1 HP_AC2_NPR_Ar Z1_NO_PRT_K
#> 1 p1         2634      -5.73375  -0.9255703
#> 2 p2          965      -8.29000  -1.7688849
# A range past the last residue keeps the residues up to the end.
pdc_calculate(seqs, "Mw_NO_tail_N1", groups = list(tail = c(18, 25)))
#>   id Mw_NO_tail_N1
#> 1 p1           655
#> 2 p2            NA
# The residue values behind the descriptors, after the modifier.
x <- pdc_calculate(seqs, c("HP_NO_PRT_N1", "HP_AC2_PRT_N1"), residues = TRUE)
head(pdc_residues(x))
#>   id chain position number icode residue HP_NO HP_AC2
#> 1 p1              1     NA             M   1.9  -1.33
#> 2 p1              2     NA             K  -3.9  -7.02
#> 3 p1              3     NA             T  -0.7  -0.42
#> 4 p1              4     NA             A   1.8   1.08
#> 5 p1              5     NA             Y  -1.3  -1.43
#> 6 p1              6     NA             I   4.5  -9.45
if (FALSE) { # \dontrun{
pdc_calculate(seqs, "Mw_NO_PRT_N1", engine = pdc_engine_jar(),
              workers = 2)
} # }
```
