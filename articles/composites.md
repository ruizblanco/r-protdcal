# Composite descriptors

Several descriptors are built from other descriptors: as a sum or
difference of them, as a linear combination with weights, or through a
non-linear function. They are called *composite* here, and the
descriptors they are built from their *base descriptors*. Two practical
consequences for a feature set:

- A composite descriptor and its base descriptors are correlated,
  sometimes exactly (`DGs` = `Gs(F)` − `Gs(U)`, `DGscr` = `DGwat` +
  `DGpack`). Keeping all of them adds no information; methods sensitive
  to collinearity (unregularized regression, some importance measures)
  work better with either the composite or its parts.
- A composite descriptor depends on the parameters of its base
  descriptors as well as on its own:

**The value of a composite descriptor changes whenever a parameter of
one of its base descriptors is adjusted**, even if none of its own
parameters changes. A composite descriptor with fitted parameters of its
own (for example the weights of `DGfold`) was fitted to the values its
base descriptors had at the time: after a parameter of a base descriptor
is refitted or otherwise changed, the composite’s fitted parameters no
longer match and must be refitted too. Refit the base descriptors first
and the composite descriptors afterwards, in the order of the table
below (or all together in one fit).

Every parameter named below is in the constants file of the package
(`inst/constants/r-engine.yml`;
[`pdc_constants()`](https://ruizblanco.github.io/r-protdcal/reference/pdc_engine_r.md)
lists them, with the column `fitted` marking the fitted ones). The
aggregated descriptors of an index (invariants, modifiers, groups;
Tables SM-6 to SM-11) inherit all of its parameters and are not listed
separately.

## Derived constants

The unfolded areas (section `unfolded_state`) are not free parameters:
they are estimated with the radii, probe and tessellation of the surface
(section `surface`). A change of a surface parameter therefore requires
estimating the unfolded areas again; otherwise a folded residue could
exceed its unfolded area. Everything that uses the unfolded areas below
inherits the surface parameters through them.

## Composites of the R engine

| Composite | Table | Definition | Built from | Own parameters | Inherited parameters |
|:---|:---|:---|:---|:---|:---|
| `DA`, `DAnp` | SM-3 | \\A_i - A^U_i\\; non-polar part likewise | `A` (`Anp`), unfolded areas | none | `surface/*`, `unfolded_state/*` |
| `Gs(F)` | SM-1 | \\H_i A_i\\ | `A`, property `HP` | none | `surface/*` |
| `Gs(U)` | SM-2 | \\H_i A^U_i\\ | unfolded areas, property `HP` | none | `unfolded_state/*` |
| `DGs` | SM-1 | `Gs(F)` − `Gs(U)` | `Gs(F)`, `Gs(U)` | none | `surface/*`, `unfolded_state/*` |
| `INT<p>`, `SUP<p>`, `wSp` | SM-11, SM-3 | area at least \\p\\ % of \\A^U\\ | `A`, unfolded areas | none | `surface/*`, `unfolded_state/*` |
| `W(F)` | SM-1 | waters of superficial neighbours | `A`, unfolded areas | `water/count`, `water/surface_fraction` | `surface/*`, `unfolded_state/*` |
| `Gw(F)` | SM-1 | \\-RT \ln W(F)\_i! / (W(F)\_i - N^w_i)!\\ | `W(F)` | `thermodynamics/RT` | `water/count`, `water/surface_fraction`, `surface/*`, `unfolded_state/*` |
| `Gw(U)` | SM-2 | \\-RT \ln W(U)\_i! / (W(U)\_i - N^w_i)!\\ | `W(U)` | `thermodynamics/RT` | `water/count`, `water/unfolded_window` |
| `DGw` | SM-1 | \\k_w\\ (`Gw(F)` − `Gw(U)`) | `Gw(F)`, `Gw(U)` | `water/kw` (fitted) | `thermodynamics/RT`, `water/count`, `water/unfolded_window`, `water/surface_fraction`, `surface/*`, `unfolded_state/*` |
| `wDHBd` | SM-3 | unpaired buried backbone N-H and O | `HBd` bonds, atom areas | `surface/buried_area` | `hydrogen_bond/template_internal`, `hydrogen_bond/template_chain_start`, `hydrogen_bond/gap_phi`, `hydrogen_bond/template_mass`, `hydrogen_bond/max_h_o`, `hydrogen_bond/min_angle`, `surface/*` |
| `DGHBd` | SM-5 | \\c_N n_N + c_O n_O\\ | unpaired groups of `wDHBd` | `hydrogen_bond/energy_n`, `hydrogen_bond/energy_o` | `surface/buried_area`, `hydrogen_bond/*`, `surface/*` |
| `DGconf` | SM-5 | \\\sum\\ `DGc(F)` = \\k\_{conf} \Delta N\\ | `DGc(F)` | none | `conformation/*` |
| `DGwat` | SM-5 | \\k\_{np} \sum\\ `DAnp` + \\\sum\\ `DGw` | `DAnp`, `DGw` | `functions/knp` (fitted) | `water/kw` (fitted), `water/*`, `thermodynamics/RT`, `surface/*`, `unfolded_state/*` |
| `DGpack` | SM-5 | \\\sum\\ `DGLJ` + \\\sum\\ `DGel` + \\\sum\\ `DGtor` + `DGHBd` | `DGLJ`, `DGel`, `DGtor`, `DGHBd` | none | `lennard_jones/klj` (fitted), `electrostatics/kel` (fitted), `torsion/ktor` (fitted), `torsion/psi_weight`, `lennard_jones/*`, `electrostatics/*`, `hydrogen_bond/*`, `surface/*` |
| `DGscr` | SM-5 | `DGwat` + \\\gamma\\ `DGpack` | `DGwat`, `DGpack` | `functions/dgscr_pack` (fitted) | `functions/knp` (fitted), `water/kw` (fitted), `lennard_jones/klj` (fitted), `electrostatics/kel` (fitted), `torsion/ktor` (fitted), `hydrogen_bond/*`, `surface/*`, `unfolded_state/*` |
| `DGfold` | SM-5 | \\w_1\\ `DGpack` + \\w_2\\ (`DGconf` + `DGwat`) + \\w_3\\ | `DGpack`, `DGconf`, `DGwat` | `functions/dgfold_w1` (fitted), `functions/dgfold_w2` (fitted), `functions/dgfold_w3` (fitted) | `conformation/kconf`, `functions/knp` (fitted), `water/kw` (fitted), `lennard_jones/klj` (fitted), `electrostatics/kel` (fitted), `torsion/ktor` (fitted), `hydrogen_bond/*`, `surface/*`, `unfolded_state/*` |
| `ln(kf)` | SM-5 | \\a_1 \ln(\Delta G\_{conf} + w_1 \Delta G\_{pack}) + a_2 \ln N + a_3 \ln \sum FD + a_4\\ | `DGconf`, `DGpack`, `lnFD` | `functions/lnkf` (fitted) | `functions/dgfold_w1` (fitted), `conformation/kconf`, `lennard_jones/klj` (fitted), `electrostatics/kel` (fitted), `torsion/ktor` (fitted), `torsion/psi_weight`, `hydrogen_bond/*`, `surface/*` |

`section/*` stands for every constant of a section. “Fitted” marks the
constants fitted to experimental data or force-field energies ([the
functions](https://ruizblanco.github.io/r-protdcal/articles/sm05-functions.html#fitted-constants)).

## Fitted parameters on two levels

The fitted constants sit on two levels, and the second depends on the
first:

1.  **Base indices:** \\k\_{LJ}\\ (`DGLJ`), \\k\_{el}\\ (`DGel`),
    \\k\_{tor}\\ (`DGtor`), \\k_w\\ (`DGw`).
2.  **Functions built on them:** \\k\_{np}\\ and, through `DGw`, \\k_w\\
    in `DGwat`; \\\gamma\\ in `DGscr`; \\w_1\\, \\w_2\\, \\w_3\\ in
    `DGfold`; \\a_1\\ to \\a_4\\, and \\w_1\\ again, in `ln(kf)`, which
    is therefore fitted after `DGfold`.

A weight of the second level scales a base index that already carries
its own constant: \\w_1\\ multiplies `DGpack`, which contains
\\k\_{LJ}\\, \\k\_{el}\\ and \\k\_{tor}\\. Only the products are
determined by data, so the two levels cannot be fitted independently of
each other. Refitting a constant of the first level changes `DGpack`,
`DGwat`, `DGscr`, `DGfold` and `ln(kf)` and requires refitting the
second level; fitting the second level alone keeps the first level fixed
at its current values. The R engine fits the first level to force-field
energies and then the second level with the first in place.
