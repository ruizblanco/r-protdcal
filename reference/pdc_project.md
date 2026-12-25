# ProtDCal projects and descriptor lists for the R engine

A project selects indices, groups and invariants; its descriptors are
all their combinations with one modifier. Projects can be built in code,
from a comprehensive annotated template that is trimmed by deleting
lines, or read from ProtDCal 4.0 `.proj` files. They are written back
either in the strict 4.0 format, which the ProtDCal 4.0 JAR runs
unchanged, or in an annotated dialect that keeps comments and the values
of custom properties and groups.

## Usage

``` r
pdc_project(indices, groups = "PRT", invariants = "N1", modifier = "NO",
            weights = list(), functions = character(), properties = list(),
            custom_groups = list(), settings = list(),
            input = c("fasta", "pdb"), directory = "input")

pdc_project_template(path = NULL, input = c("fasta", "pdb"))

pdc_project_read(path, properties = list(), custom_groups = list())

pdc_project_write(project, path, dialect = c("protdcal4", "annotated"))

pdc_project_descriptors(project)

pdc_project_summary(project)

pdc_project_to_idl(project, path)

pdc_idl_read(path, properties = character(), groups = character())

pdc_idl_write(tags, path, properties = character(), groups = character())
```

## Arguments

- indices:

  Index identifiers (see `pdc_catalog("index")`) and names of custom
  properties. Contact indices (names starting with `w`) take weights,
  either as `"wNc(HP)"` or through `weights`; without a weight they are
  unweighted (`None`).

- groups:

  Group identifiers: residue types (`ALA`, ...), property groups (`NPR`,
  ...), `PRT`, the structure groups `HEX`, `SHT`, `TRN`, `RCL`, `INT`,
  `SUP`, and names of custom groups.

- invariants:

  Invariant identifiers. `MI`, `SI` and `TI` use `settings$bins` bins.

- modifier:

  One of `NO`, `IB`, `ES`, `AC<k>`, `GR<k>`, `KH<m>`; a project has one
  modifier, as in ProtDCal 4.0.

- weights:

  Named list: contact index = weights (`"None"`, a residue property or a
  custom property).

- functions:

  ProtDCal functions for structures (`DGfold`, `DGwat`, `DGconf`,
  `DGpack`, `ln(kf)`, `DGscr`, `DGHBd`); one value per protein.

- properties, custom_groups:

  Custom properties (20 values named by residue, or the paths of
  property files read by
  [`pdc_read_properties`](https://ruizblanco.github.io/r-protdcal/reference/pdc_read_properties.md))
  and groups (ranges of positions), as in
  [`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
  A 4.0 file lists only their names; give the values to
  `pdc_project_read()`.

- settings:

  Named list: `t_cont`, `s_cont`, `percent_area` (surface percentage of
  `INT`/`SUP` and `wSp`), `dHSG` (distance of the water indices), `n`
  (no descriptor uses it), `bins`, `decimals` (-1 for all digits),
  `geometric_zero`, `harmonic_zero` and `output_order` (`TRUE`:
  index-major columns; `FALSE`: group-major). `t_cont`, `s_cont`, `dHSG`
  and `n` are at least 0, `percent_area` 0 to 100, `bins` 1 to 10000,
  `decimals` -1 to 15, and the two mean options 0, 1 or 2.

- input:

  Input type recorded in the project (`datasetType`).

- directory:

  Input directory written to the strict file.

- path:

  File path. For `pdc_project_template()`, `NULL` returns the lines.

- project:

  A `pdc_project`.

- dialect:

  `"protdcal4"` (strict) or `"annotated"`.

- tags:

  Descriptor tags. `pdc_idl_write()` checks every tag before writing;
  give the names of custom properties and groups in `properties` and
  `groups`, as for `pdc_idl_read()`.

## Details

**Recommended workflow.** Write the template with
`pdc_project_template("my.proj")` (or `input = "pdb"` for structures),
delete or comment out (`#`) the lines not wanted, check the number of
descriptors with `pdc_project_summary(pdc_project_read("my.proj"))` and
calculate with `pdc_calculate(x, project = "my.proj")`. In code,
`pdc_project()` builds the same object directly. To run the selection
with ProtDCal 4.0, write it with
`pdc_project_write(dialect = "protdcal4")`; to write an exact list of
descriptors, use `pdc_project_to_idl()`; to freeze the columns of a
result with their resources and engine, use
[`pdc_freeze`](https://ruizblanco.github.io/r-protdcal/reference/pdc_freeze.md).

**Annotated dialect.** Sections are headers ending in a colon. Items may
be one per line or comma-separated (a line may end with a comma; an
empty item elsewhere, as in `Mw,,HP`, is refused); `#` starts a comment;
blank lines are ignored. `parameters:` and `options:` take
`name = value` lines, `modifier:` one modifier, `property NAME:` the
values `A = 1.0`, ... and `group NAME:` ranges such as `3-10`.

**ProtDCal 4 format.** Header and value lines alternate. The reader
follows what the ProtDCal program does: options field 2 is the geometric
and field 3 the harmonic mean option (files written by the package name
them in this order, `geometricMeanType,harmonicMeanType`, and files with
ProtDCal's reversed header are read the same way), and only `pdb`
selects structures.

**Order of descriptors.** As in the 4.0 output: indices in the given
order with the weights of a contact index in place, then custom
properties; for each index the groups, for each group the invariants.
`INT` and `SUP` labels carry the surface percentage (`INT5.0`);
functions come last. ProtDCal 4 leaves some combinations out of a
project's output; the expansion here keeps every one.

## Value

`pdc_project()` and `pdc_project_read()`: a `pdc_project`.
`pdc_project_descriptors()`: the ordered descriptor tags.
`pdc_project_summary()`: counts, printed in one paragraph.
`pdc_idl_read()`: the tags of an IDL file (one per line; blank lines,
`#` comments, spaces around a tag and a leading byte order mark are
ignored). Writers return the path invisibly;
`pdc_project_template(NULL)` returns the lines.

## Examples

``` r
p <- pdc_project(c("Mw", "HP", "Gw(U)"), groups = c("PRT", "NPR"),
                 invariants = c("N1", "Ar", "MI"), modifier = "AC2")
pdc_project_descriptors(p)
#>  [1] "Mw_AC2_PRT_N1"      "Mw_AC2_PRT_Ar"      "Mw_AC2_PRT_MI50"   
#>  [4] "Mw_AC2_NPR_N1"      "Mw_AC2_NPR_Ar"      "Mw_AC2_NPR_MI50"   
#>  [7] "HP_AC2_PRT_N1"      "HP_AC2_PRT_Ar"      "HP_AC2_PRT_MI50"   
#> [10] "HP_AC2_NPR_N1"      "HP_AC2_NPR_Ar"      "HP_AC2_NPR_MI50"   
#> [13] "Gw(U)_AC2_PRT_N1"   "Gw(U)_AC2_PRT_Ar"   "Gw(U)_AC2_PRT_MI50"
#> [16] "Gw(U)_AC2_NPR_N1"   "Gw(U)_AC2_NPR_Ar"   "Gw(U)_AC2_NPR_MI50"
path <- tempfile(fileext = ".proj")
pdc_project_template(path)
pdc_project_summary(pdc_project_read(path))
#> ProtDCal project: 13248 descriptors (18 indices x 32 groups x 23 invariants, modifier NO)
#> Needs structures (PDB): no
#> Index families: property 15, sequence_thermo 3 
```
