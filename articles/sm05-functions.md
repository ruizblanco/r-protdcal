# Project functions: free-energy and folding-rate models

The project functions combine thermodynamic indices of a structure into
one value per protein, following the empirical folding model of
Ruiz-Blanco et al. (2013): a packing energy, a solvation term, a
conformational entropy, and their combinations into a scoring function
(`DGscr`), a folding free energy (`DGfold`) and a folding rate
(`ln(kf)`). They are requested in the `functions:` section of a project
(`pdc_project(functions = )`) and need a structure; for sequences they
are undefined.

The definitions are those of the R engine, the default engine of
[`pdc_calculate()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md).
The JAR engine (the original ProtDCal 4 program) does not calculate them
through this package; where it computes something else, an orange note
says so, and [the JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md)
collects these notes.

**Using the functions in a feature set.** The functions are calibrated
free energies, in kJ/mol: their constants are fitted to the R engine’s
own terms (see [Fitted constants](#fitted-constants) below). A learning
algorithm can also weight the terms itself: for predictive models, the
terms (`DGpack`, `DGwat`, `DGconf`, or the indices `DGLJ`, `DGel`,
`DGtor`, `DGw`, `DAnp` over chosen groups) are often more informative
features than their fixed sums.

## Packing, scoring and folding: `DGpack`, `DGscr`, `DGfold`

`DGpack` is the full packing term: contacts (Lennard-Jones and
electrostatics), torsions and unpaired backbone hydrogen bonds. `DGscr`
and `DGfold` contain it.

**Composite descriptors.** Every function of this table is built from
other descriptors: `DGpack` from `DGLJ`, `DGel`, `DGtor` and `DGHBd`;
`DGwat` from `DAnp` and `DGw`; `DGscr` and `DGfold` from `DGpack`,
`DGwat` and `DGconf`; `ln(kf)` from `DGconf`, `DGpack` (with the weight
\\w_1\\ of `DGfold`) and `lnFD`. Their values change whenever a
parameter of a base descriptor changes (\\k\_{LJ}\\, \\k\_{el}\\,
\\k\_{tor}\\, \\k_w\\, the `DGHBd` energies, the surface parameters, the
unfolded areas), and their own fitted weights (\\k\_{np}\\, \\\gamma\\,
\\w_1\\-\\w_3\\, \\a_1\\-\\a_4\\) must then be refitted. See [composite
descriptors](https://ruizblanco.github.io/r-protdcal/articles/composites.md).

\\ \Delta G\_{pack} = \sum_i \Delta G\_{LJ,i} + \sum_i \Delta
G\_{el,i} + \sum_i \Delta G\_{tor,i} + \Delta G\_{Hbd}, \\

\\ \Delta G\_{scr} = \Delta G\_{wat} + \gamma\\\Delta G\_{pack}, \qquad
\Delta G\_{fold} = w_1\\\Delta G\_{pack} + w_2 \left(\Delta G\_{conf} +
\Delta G\_{wat}\right) + w_3, \\

with the indices `DGLJ`, `DGel` and `DGtor` of Table SM-1 and `DGHBd` of
Table SM-1, section “Unpaired backbone hydrogen bonds”. The remaining
terms:

\\ \Delta G\_{wat} = k\_{np} \sum_i \Delta A^{np}\_i + \sum_i \Delta
G\_{w,i}, \qquad \Delta G\_{conf} = k\_{conf}\\ \Delta N, \\

where \\\Delta A^{np}\_i\\ is `DAnp` (Table SM-3), summed over every
residue: the hydrophobic term follows the change of non-polar area of
the whole protein, as in the model it comes from (the non-polar groups
of polar residues, such as the methylenes of lysine, are buried as
well). \\\Delta N = \sum_i \Delta N_i\\ the change of configurational
degrees of freedom on folding. The share of each residue, \\k\_{conf}\\
\Delta N_i\\, is the index `DGc(F)` (Table SM-1): with it, `DGconf` can
be split over groups of residues and seen residue by residue
(`pdc_calculate(..., residues = TRUE)`).

| Constant | R engine | Meaning |
|:---|:---|:---|
| \\k\_{np}\\ | 0.04648 | hydrophobic effect per Å² of buried non-polar area |
| \\k\_{conf}\\ | 5.15456 | entropy per configurational degree of freedom (\\2.08\\RT\\) |
| \\\gamma\\ (`DGscr`) | 0.004162 | weight of `DGpack` in `DGscr` |
| \\w_1\\ | 0.004162 | weight of `DGpack` in `DGfold` |
| \\w_2\\ | -0.05242 | weight of `DGconf` + `DGwat` in `DGfold` |
| \\w_3\\ | -7.565 | constant term of `DGfold` |

The constants are read from the constants file of the package
(`inst/constants/r-engine.yml`, section `functions`;
`pdc_constants("functions")` lists them with their sources).
\\k\_{np}\\, \\\gamma\\, \\w_1\\, \\w_2\\ and \\w_3\\ are fitted
constants (marked `fitted` in the file), fitted to the R engine’s own
terms as described in [Fitted constants](#fitted-constants).

\\k\_{conf}\\ is not fitted: it is \\2.08\\RT\\, the entropy of the
configurational degrees of freedom. The energies of `DGHBd` were
measured (0.7 and 2.8 kcal/mol) and are kept. So is the relative weight
0.256 of the \\\psi\\ term of `DGtor`, which is not fitted: it comes
from Thukral et al. (2007) and accounts for the larger variability of
\\\psi\\.

\\k\_{np}\\ and \\k_w\\ are fitted so that `DGwat` balances `DGconf` in
native proteins: burying non-polar area and releasing water pays for the
configurational entropy lost on folding. `DGconf` + `DGwat` is then
small, and the stability `DGfold` is carried mainly by the packing term
`DGpack`.

`ln(kf)` is the folding-rate model of Ruiz-Blanco et al. (2015, *J.
Theor. Biol.*), with the packing term weighted as in `DGfold`:

\\ \ln k_f = a_1 \ln\left(\Delta G\_{conf} + w_1\\\Delta
G\_{pack}\right) + a_2 \ln N + a_3 \ln \sum_i FD_i + a_4 . \\

The energy term is the configurational cost of folding, lowered by the
packing it buys. Weighted by \\w_1\\, the packing term is on the scale
of a folding free energy, and the energy term stays positive for folded
proteins (68 to 1060 kJ/mol in the folding-rate data). `ln(kf)` is
undefined when it is not positive, which needs a structure with almost
no configurational cost, such as an unfolded chain. The coefficients
\\a_1\\–\\a_4\\ = 11.19, -439.7, 421.5, 25.45 are fitted to experimental
folding rates ([Fitted constants](#fitted-constants)).

### Example: 1UBQ

| Term       | kJ/mol    |
|:-----------|:----------|
| ΣDGLJ      | -1214.469 |
| ΣDGel      | -1285.247 |
| ΣDGtor     | -798.8709 |
| DGHBd      | 64.436    |
| **DGpack** | -3234.151 |
| DGwat      | -384.0143 |
| DGconf     | 356.0315  |
| **DGscr**  | -397.4748 |
| **DGfold** | -19.55868 |
| ln(kf)     | 5.227779  |

**JAR engine.**

- *Its constants.* `DGpack` = 0.010238 \[ΣLJ + ΣEL + ΣDGtor + DGHBd\],
  `DGscr` = `DGwat` + `DGpack` and `DGfold` = `DGpack` − 0.080165
  (`DGconf` + `DGwat`), with constants fitted to its own terms.
- *Defects of its `DGpack`.* The torsion sum carries its constant twice
  (1.219202²), and the electrostatic term uses \\r_i^2\\ instead of
  \\r_i r_j\\. The R engine builds `DGpack` from the indices, which have
  neither defect.
- *`ln(kf)`.* The engine uses a reduced contact model of its own, with
  the mean of `lnFD` in place of \\\ln \sum FD\\ and no torsion term.
- *`DGHBd`.* Same energies and proline rule as the R engine; its bond
  search stops at the first bond of either kind.

## Fitted constants

The fitted constants are fitted to the R engine’s own terms, with the
data of the models they come from (Ruiz-Blanco 2015, doctoral thesis)
and all-atom force-field energies, in the order the constants depend on
each other.

| Constant | Value | Fitted to | r |
|:---|:---|:---|:---|
| \\k\_{LJ}\\ | 52.56 | Lennard-Jones energy of an all-atom force field (Amber ff14SB, OpenMM; hydrogens added, restrained minimization), 152 proteins | 0.947 |
| \\k\_{el}\\ | 18.71 | electrostatic interaction in water of the residues that are not chain neighbours: Coulomb energy plus the response of a generalized Born solvent (GBn2), same force field and proteins | 0.930 |
| \\k\_{tor}\\ | 16.92 | energy of the backbone dihedrals \\\varphi\\, \\\psi\\ of the same force field and proteins | 0.963 |
| \\k\_{np}\\, \\k_w\\ | 0.04648, 0.08248 | `DGwat` = −`DGconf` in 1151 native proteins: the hydrophobic effect balances the configurational entropy | 0.997 |
| \\w_1\\, \\w_2\\, \\w_3\\ | 0.004162, -0.05242, -7.565 | experimental folding free energies of 30 proteins; validated by leave-one-out and on 57 other proteins | 0.77 (leave-one-out 0.72, external 0.73) |
| \\\gamma\\ | 0.004162 | the better of \\w_1\\ and \\w_1 / w_2\\ at selecting near-native models among the decoys of 118 proteins (Rosetta and I-TASSER sets) |  |
| \\a_1\\–\\a_4\\ | 11.19, -439.7, 421.5, 25.45 | experimental folding rates of 67 proteins; validated by leave-one-out and on 16 other proteins | 0.85 (leave-one-out 0.84, external 0.76) |

- *Energy factors.* The coarse-grained terms of the C\\\alpha\\ atoms
  are scaled to all-atom energies by a regression through the origin.
  `DGel` counts the residues that are not chain neighbours, so it is
  fitted to the interaction of those residues in water, where the
  solvent screens the charges.
- *Hydrophobic effect.* In a native protein the free energy of the
  solvent rearrangement compensates the configurational entropy,
  \\\Delta G\_{wat} = -\Delta G\_{conf}\\; \\k\_{np}\\ and \\k_w\\
  follow from that balance.
- *Stability.* \\w_1\\–\\w_3\\ are fitted to experimental \\\Delta G_f\\
  with the constants above in place. \\w_2\\ is small: `DGconf` +
  `DGwat` is close to zero in native proteins, so `DGfold` is carried by
  the packing term.
- *Scoring.* \\\gamma = w_1\\. The model with the lowest `DGscr` among
  the decoys deviates on average by 7.8 Å (Rosetta set) and 5.7 Å
  (I-TASSER set) from the native, against 9.2 and 6.3 Å for an average
  decoy.
- *Folding rate.* \\a_1\\–\\a_4\\ are fitted to experimental \\\ln k_f\\
  with the constants above in place. Most of the prediction comes from
  the chain length and the mean compaction of the residues, \\\ln(\sum_i
  FD_i / N)\\.

All fitted constants are in one file of the package,
`inst/constants/r-engine.yml`, marked `fitted: factor` or
`fitted: intercept`
([`pdc_constants()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
lists them in the column `fitted`). Refitted values only need a new
version of that file; every result records the version and SHA-256 of
the file it was computed with (`attr(result, "engine")$constants`).
Because the functions are built from other descriptors, the base
constants (\\k\_{LJ}\\, \\k\_{el}\\, \\k\_{tor}\\, \\k_w\\) should be
fitted first and the weights of the functions (\\k\_{np}\\, \\\gamma\\,
\\w_1\\-\\w_3\\, \\a_1\\-\\a_4\\) afterwards; see [composite
descriptors](https://ruizblanco.github.io/r-protdcal/articles/composites.md).

## References

Ruiz-Blanco, Y.B., Marrero-Ponce, Y., Paz, W., García, Y. and Salgado,
J. (2013) Global stability of protein folding from an empirical free
energy function. *Journal of Theoretical Biology*, 321, 44-53 (`DGconf`,
`DGwat`, `DGpack`, `DGfold`).

Ruiz-Blanco, Y.B., Marrero-Ponce, Y., García, Y., Puris, A., Bello, R.,
Green, J. and Sotomayor-Torres, C.M. (2014) A physics-based scoring
function for protein structural decoys: Dynamic testing on targets of
CASP-ROLL. *Chemical Physics Letters*, 610-611, 135-140 (`DGscr`).

Ruiz-Blanco, Y.B., Marrero-Ponce, Y., Prieto, P.J., Salgado, J., García,
Y. and Sotomayor-Torres, C.M. (2015) A Hooke’s law-based approach to
protein folding rate. *Journal of Theoretical Biology*, 364, 407-417
(`ln(kf)`).

Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
ProtDCal: a program to compute general-purpose-numerical descriptors for
sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16, 162.

Ruiz-Blanco, Y.B. (2015) *Desarrollo de modelos energéticos
reduccionistas aplicados al plegamiento de proteínas globulares y su
generalización en descriptores para proteínas.* Doctoral thesis,
Universidad Central “Marta Abreu” de Las Villas, Santa Clara, Cuba (the
data of the fitted constants).

Thukral, L., et al. (2007) ProRegIn: a regularity index for the
selection of native-like tertiary structures of proteins. *Journal of
Biosciences*, 32, 71-81 (the weight 0.256 of the \\\psi\\ term of
`DGtor`).
