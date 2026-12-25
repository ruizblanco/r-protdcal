# The JAR engine

The package has two engines behind one function,
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md):

- the **R engine**
  ([`pdc_engine_r()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md),
  the default): sequences and structures, every descriptor of this
  reference, the project functions, residue values, proteins in
  parallel, no Java;
- the **JAR engine**
  ([`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)):
  the original ProtDCal 4.5 program, run through the package’s JAR
  wrapper. It calculates sequence descriptors whose output has been
  characterized, and never changes a value.

**When to use the JAR engine.** To reproduce a feature set computed with
ProtDCal 4, for example to apply a model trained on ProtDCal 4
descriptors to new proteins. For new work, use the R engine: it is
faster, covers structures, and computes the documented quantity where
ProtDCal 4 does not (the tables below).

**Installing and calling it.** Install the companion package
protdcaljar, which contains ProtDCal 4.5
([installation](https://ruizblanco.github.io/r-protdcal/index.html#installation)),
and Java 8 or later. Then:

``` r

jar <- pdc_engine_jar()          # the JAR of protdcaljar; or pdc_engine_jar("path/to/ProtDCal.jar")
pdc_doctor(pdc_engine())         # checks the program, its libraries and Java
pdc_calculate(c(p1 = "MKTAYIAKQRQISFVKSHFSRQ"), "Mw_NO_PRT_N1", engine = jar)
```

Every result records the engine that made it (`attr(result, "engine")`),
and a feature set frozen with
[`pdc_freeze()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_freeze.md)
is replayed only with the same engine.

## How much changes

- **Most descriptors are the same.** Where no row below applies, the two
  engines agree to a relative \\10^{-9}\\ or better: residue properties,
  norms, means, the modifiers `AC`, `ES` and `KH`, the contact indices,
  `wCO`, the torsion classes, `HBd`, `lnFD` and `DGconf`. The only other
  differences are dispersions (`CV`, `DE`) of groups whose values are
  all equal, where ProtDCal returns rounding noise instead of 0.
- **Some descriptors change by a known factor** and can be converted:
  the skewness `S` (factor \\N/(N-1)\\), and `DGLJ`, `DGel`, `DGtor` and
  `DGw` (other fitted constants, see the table).
- **Some change in meaning** and must be recalculated: the kurtosis `K`,
  the areas and everything built on them (`A`, `DA`, `DAnp`, `INT`,
  `SUP`, `wSp`, `Gs(F)`, `DGs`, `Gs(U)`, the project functions), the
  property scales with GLN and GLU values, and structures with chains
  not named A.

To reproduce a ProtDCal 4 feature set exactly, compute it with
[`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
(sequences), or, for a property scale, pass the ProtDCal 4 column as a
custom property to the R engine. Custom properties kept in ProtDCal’s
own file, `PropertyIndices.idx`, are read as they are by
[`pdc_read_properties()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_read_properties.md)
([custom
properties](https://ruizblanco.github.io/r-protdcal/articles/sm04-residue-properties.html#custom-properties)).

## Values that differ

### Residue properties

| Descriptors | R engine | JAR engine |
|----|----|----|
| `IP`, `Pa`, `Pb`, `Z1`-`Z3`, `ECI`, and `DGel` through `ECI` | GLN and GLU values as in the original sources | GLN and GLU values exchanged (also in the SI and help) |
| `Pt` | Levitt’s scale LEVM780103 | a column of unknown source (13 residues differ by 0.01-0.02) |

### Invariants

| Descriptors | R engine | JAR engine |
|----|----|----|
| `S` | standard sample skewness \\G_1\\ | \\G_1 (N-1)/N\\; convert with \\N/(N-1)\\ |
| `K` | standard sample excess kurtosis \\G_2\\ | not a kurtosis: sums squared running totals, grows as about \\N^2/3\\ and depends on the order of the residues |
| `K`, `S` of very large groups | exact | 32-bit overflow from 1,293 (`K`) and 46,342 (`S`) residues |
| `MI`, `TI`, `SI` | exactly \\K\\ bins, maximum in the last | the maximum gets a bin \\K + 1\\ of its own |
| `G`, `M` with zeros | undefined (`NA`) only for an empty or all-zero group; option 1 is an alias of option 0 | `G` = 0 for an all-zero group, and with option 1 for any group with a zero |
| `G` of signed values | sign of the majority of the non-zero values | sign of the product (parity of the number of negative values) |
| every invariant | undefined results are `NA` | -9999, which a real result can also take |

### Modifiers

| Descriptors | R engine | JAR engine |
|----|----|----|
| `GR` | applied whenever a residue has neighbours | not applied when the neighbours sum to exactly 1 |
| `IB` next to zero values | a residue with a zero sum keeps its value (0) | a zero sum counts as 1; asymmetric at the chain ends |
| `KH<m>`, `IB` on short chains | `KH` keeps the unmodified values below \\m\\ residues; `IB` follows its formula from two residues | `KH` gives 0 in IDL runs; `IB` loses proteins of two or three residues |
| every modifier on multi-chain structures | each chain modified separately | IDL runs lose the structure (`KH` gives 0) |

### Groups

| Descriptors | R engine | JAR engine |
|----|----|----|
| custom groups with a range past the last residue | the range keeps its residues up to the end | the whole range is ignored |
| `PRT`, residue-type and property groups of chains not named A | every residue counted once | every residue counted twice |
| `HEX`, `SHT`, `TRN`, `RCL` of chains with a blank identifier | records read | every record rejected; all residues in `RCL` |
| `HEX`, `SHT`, `TRN` with overlapping records | each residue once | once per record |
| `SUP<p>` in IDL runs | the superficial residues | the internal residues |
| several `INT<p>`/`SUP<p>` thresholds in one run | each tag its own threshold | all tags of a kind share one group |
| residue-type groups with unmodified properties | every invariant calculated; trivial columns removed on request | only `N1`-`N3` written |

### Surface and hydrogen bonds

| Descriptors | R engine | JAR engine |
|----|----|----|
| `A`, and everything built on areas | every atom buries its neighbours | the first atom of every 9.4 Å grid box buries nothing: areas 6-10 % too large, changing when the structure is moved |
| `DA`, `DAnp`, `INT`, `SUP`, `wSp`, `W(F)`, `Gw(F)`, `DGw`, `Gs(U)`, `DGs` and the functions | unfolded areas of maximum exposure (the residue between its flanking peptide units), never exceeded by a folded residue | a table of undocumented origin, 57-84 % of the R engine’s, exceeded by folded residues |
| areas, `HBd`, `wDHBd` | ProtDCal’s amide-hydrogen template fitted to each residue: none for proline or for a residue without the atoms of the fit, which leaves the others unchanged; after a gap, a virtual previous C at the backbone angle \\\phi = -80\\° (`hydrogen_bond/gap_phi`); hydrogens of the file left out | the same template, but for prolines too and across gaps (on the C before the gap, however far); hydrogens of the file kept; no hydrogen at all if any residue lacks a backbone atom |
| `wDHBd`, `DGHBd` | every hydrogen bond of a residue searched | the search stops at the first bond of either kind |
| `W(F)`, `Gw(F)`, `DGw` | neighbours within `dHSG` | `dHSG` ignored, always 9.4 Å |

For 1UBQ the two tables of unfolded areas select the same 61 superficial
residues at 5 %, so `W(F)` (1479) and `Gw(F)` agree; at 25 % the R
engine counts 44 superficial residues against 52.

### Contacts

| Descriptors | R engine | JAR engine |
|----|----|----|
| every contact index of multi-chain structures | contacts between chains count | contacts searched within each chain only |
| `wCO` in projects | calculated | no values |
| `wCLQ` | divides by all pairs of contacts (the published coefficient) | divides by the connected pairs: 1 for every residue with a triangle |
| `wRWCO` | calculated | no values |
| contact weights | every property and custom property; `TopDist`; `Ap`, `NumAtoms`, `Psi` and `Phi` are not weights | `Pa`, `Pb`, `Pt` and custom properties refused; `Ap`, `NumAtoms`, `Psi`, `Phi` offered with undocumented meanings |

### Energies and project functions

| Descriptors | R engine | JAR engine |
|----|----|----|
| `DGLJ`, `DGel`, `DGtor`, `DGw` | factors fitted to the R engine’s terms: \\k\_{LJ}\\ 52.56, \\k\_{el}\\ 18.71, \\k\_{tor}\\ 16.92 (Amber ff14SB energies; electrostatics in water), \\k_w\\ 0.08248 | times 63.9809, 7.607573, 1.219202, 0.295857, fitted to ProtDCal’s terms |
| `DGwat`, `DGscr`, `DGfold`, `ln(kf)` | weights fitted to the R engine’s terms (\\k\_{np}\\ on the hydrophobic effect, \\w_1\\–\\w_3\\ on experimental stabilities, \\\gamma\\ on structural decoys, \\a_1\\–\\a_4\\ on experimental folding rates) | weights fitted to ProtDCal’s terms |
| `DGpack`, `DGscr`, `DGfold` | built from the indices `DGLJ`, `DGel`, `DGtor` and `DGHBd` | torsion constant applied twice; electrostatics with \\r_i^2\\ instead of \\r_i r_j\\ |
| `DGwat` | area term over the buried non-polar area of every residue | over the non-polar and aromatic residues only (G, A, C, V, L, I, M, P, F, Y, W, H) |
| `ln(kf)` | the folding-rate model of Ruiz-Blanco et al. (2015, *J. Theor. Biol.*), with `DGpack` scaled by \\w_1\\ in its energy term, as in `DGfold` | a reduced contact model of its own |
| `DGc(F)` | the residue share of `DGconf`; the sum over the protein is `DGconf` | 0 for the first residue of each chain, so the sum falls short of `DGconf` (1UBQ: 350.97 against 356.03) |

## Behaviour of ProtDCal 4 that the JAR wrapper guards against

The JAR engine runs the original program unchanged. Its wrapper never
alters a value, but it checks every input and output so that a silent
failure of the program cannot reach a feature table:

| Behaviour of ProtDCal 4 | What the wrapper does |
|----|----|
| Every failure exits with status 0 and a success message; an invalid residue removes that protein and all later ones | checks that the output is complete and exactly the table requested |
| An undefined index changes the modifier of the tag before it | refuses undefined indices |
| A dropped tag mislabels later information-content columns | refuses tags the program drops |
| `parameter.cfg` is read by position, not by key | writes the file itself |
| Project options `datasetType`, `outputOrder`, `-v` behave other than documented | sets them itself |
| A custom property named like one of the program’s own indices silently replaces it or is silently ignored, depending on the index and on the other custom properties (a custom `HP` replaces `HP`, but not when a custom property named like another of these indices is defined too; a custom `Mw` is ignored) | refuses the names of built-in indices; with [`pdc_engine_jar()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md) also every other name the program defines for itself |
| Custom property names starting with `w` abort IDL runs | refuses such names |
| -9999 as a property value is skipped but counted | refuses -9999 as a value |
| Contact indices with a modifier lose the protein; `Gc(F)` in an IDL stops the 4.5 residue table | calculates sequences only |
| The residue table labels columns by index and modifier only | checks its columns against the request and returns each index once ([`pdc_residues()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md)) |
| `KH<m>` fails on proteins shorter than \\m\\, `IB` on two or three residues | offers the modifiers `NO` and `ES` only |
| Its `K` is not a kurtosis | returns the values with a warning |

## References

Ruiz-Blanco, Y.B., Marrero-Ponce, Y., Prieto, P.J., Salgado, J., García,
Y. and Sotomayor-Torres, C.M. (2015) A Hooke’s law-based approach to
protein folding rate. *Journal of Theoretical Biology*, 364, 407-417.

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.
