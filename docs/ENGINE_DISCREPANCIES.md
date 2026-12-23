# ProtDCal engine versus its documentation

**Purpose.** Every known difference between what the ProtDCal engine does and what its paper, supplement, tutorial or help says, so that a corrected documentation can be written or the engine fixed. The JAR wrapper (`pdc_run`) reproduces the engine and never corrects values silently. The R engine (`pdc_calculate`, branch `feature/native-r-engine`) always applies the confirmed corrections and follows 4.0 where the intended behaviour is still open; each open correction can be switched on (`pdc_corrections()`). The R engine has no mode that reproduces the errors: the values of 4.0 come from the JAR wrapper, maintained as the legacy engine. A difference is not automatically a bug: the author decides what was intended.

**Engine tested:** ProtDCal 4.0, JAR SHA-256 `3a3fb574a34b646ac8f054c3403fa95aa7a75f6bcb00f8d63e3264d0e0c65446`, OpenJDK 8, Windows; FASTA input for the wrapper's characterization, structures through the R engine's comparisons. **Re-tested on ProtDCal 4.5** (JAR SHA-256 `ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c`, now the package's characterized JAR, 2026-12-22): every entry below applies unchanged to 4.5, which gives bit-identical values (see "ProtDCal 4.5" below); "4.0" in the entries means both releases. D054 and D055 are new in 4.5.

**Sources.** *Paper*: Ruiz-Blanco et al. 2015, BMC Bioinformatics 16:162. *SI*: its supplement, tables SM-1 to SM-15 (formulas read from the rendered pages). *Tutorial*: PDC_Tutorial.pdf. *Help*: HTML pages and formula images shipped with v4.0 (identical in v4.5).

**Evidence.** `[C]` = tests/testthat/test-jar-native-contract.R, `[P]` = test-jar-native-parameters.R, `[F]` = test-jar-native-formulas.R, `[X]` = test-jar-native-execution.R, `[R]` = test-jar-native-run.R, `[M]` = test-jar-moments.R (mathematics only, no engine), `[E]` = test-r-engine.R (R engine, values read from the JAR), `[Q]` = test-r-engine-parity.R (R engine against the JAR), `[S]` = test-r-structure.R and test-r-surface.R (structures), `[A]` = benchmarks/residue-parity.R (residue values of the 4.5 residue table against the R engine, five chain-A structures and 2CI2), `[D]` = the decompiled source code of ProtDCal 4.5 and of the development build (section "Causes in the source code"), with benchmarks/jar-source-repro.R where a cause was confirmed by recomputing the JAR's values. "Bytecode" means that the cause was also read in the disassembled class file.

**Status:** *confirmed* = source location and engine behavior both checked; *suspected* = one side still open. *decided* = the author has decided what is intended.

**Rules decided by the author (2026-12-22).**
- *Modifiers:* an operator that cannot be applied to a residue, or meets an edge case such as an empty vicinity, returns the residue's unmodified value.
- *Residue-level forms of published formulas:* the per-residue values are defined so that their sum over the whole protein gives the published value. A factor that seems to deviate from a published formula for this reason (D006) is intended: the R engine keeps it and the documentation explains it.

## ProtDCal 4.5 and the development code

- **4.5 against 4.0.** Same libraries, resources, help and examples; 18 of 399 classes differ (command-line runner, tasks, workers, output writers, `BasicProperties`, `IndexTools`, GUI). The complete test suite of the JAR wrapper passes unchanged on 4.5, including the tests that recover the errors D016, D017, D018 and D027 from the output; the 172,152 values of `benchmarks/parity-r-engine.R` and the residue tables read by `data-raw/residue-tables.R` are bit-identical. No error of this register is fixed in 4.5. New in 4.5: the residue table `<name>_AA.txt` from the command line (NATIVE_CONTRACT.md section 13), with D054 and D055.
- **Development code** (`.local/old_java_code`, supplied by the author, git-ignored). `protdcal_code1` is a compiled build (399 `.class` files, the class names of 4.0 and 4.5, different bytes from both; no Java sources) and `protdcal_code2` the PHP web front end of the ProtDCal server (job submission scripts, no engine code). Run as a black box, the development build gives the same 172,152 values as 4.0 and 4.5: every error measured here predates the 4.0 release.
- **Decompiled source `[D]`.** With the user's approval (2026-12-22) the development build and the 4.5 JAR were decompiled with CFR 0.152 (non-GUI classes; the sources are kept in `.local/decompiled`, git-ignored, and are not part of the package). The development build was compiled with local variable names; apart from names, its source equals 4.5 except for the command-line runner, tasks, workers and output writers, and one computational line: `ResidueUtility.checkContact` of the development build also refuses pairs of different chains (`dist != -1`), 4.5 does not. Single-chain values are therefore the same, as measured. The causes found in the source are collected in "Causes in the source code"; D038 and D048, unexplained black-box, are now reproduced residue by residue from the source algorithm.
- **The residue table as evidence `[A]`.** The 4.5 residue table exposes the unmodified residue values of each index, which settles several questions per residue instead of per group: see D032, D038, D048 and "Verified agreement". It is also what confirms the source readings of D038 and D048 exactly.

## Summary

| ID | Subject | Type | Values affected | Status |
|---|---|---|---|---|
| D017 | Kurtosis `K`: running totals instead of fourth powers | implementation bug | all `K` | confirmed, formula known |
| D027 | Integer overflow | implementation bug | `K` of more than 1,292 residues | confirmed |
| D018 | GLN/GLU property values exchanged | data error, in paper, help and engine | `IP`, `Pa`, `Pb`, `Z1`-`Z3`, `ECI` (and `DGel` through `ECI`); `Pt` of unknown source; `ISA` correct | confirmed for seven; `Pt` decided |
| D005 | `KH` exponent | documentation error (decided: the engine is intended) | all `KH`, m > 1 | confirmed, decided |
| D016 | Skewness `S` factor (n - 1)/n | implementation bug (decided) | all `S` | confirmed, decided |
| D006 | `IB` factor | documentation error (decided: per-residue form of SM-10) | all `IB` (factor 2) | confirmed, decided |
| D015 | `N1`, `N3` without absolute value | documentation error (decided: the engine is intended) | `N1`, `N3` of signed indices | confirmed, decided |
| D001 | k + 1 information bins | implementation bug (decided: k bins, maximum in the last) | most `MI`, `SI`, `TI` | confirmed, corrected in the R engine |
| D004 | `AC`/`GR` residues without a neighbour | undocumented (decided: the engine is intended) | `AC`, `GR` near the ends | confirmed, decided |
| D007 | Short proteins with `KH`, `IB` | implementation bug | proteins shorter than m; one to three residues | confirmed, R engine per the modifier rule |
| D008 | Undefined index changes its neighbour | implementation bug | wrong modifier used | confirmed |
| D010 | Dropped tag mislabels later bins | implementation bug | labels only | confirmed |
| D002 | Order of the mean options | documentation error (decided: the parser is kept) | `G`, `M` with zeros | confirmed, decided |
| D003 | Mean option 1; all-zero groups | implementation differs (decided: new rule) | `G`, `M` with zeros | confirmed, corrected in the R engine |
| D009 | Failures reported as success | implementation bug | incomplete output | confirmed |
| D011 | Labels of the means | documentation error (SI; decided: the code's labels) | none, but easy to misread | confirmed, decided |
| D012 | `parameter.cfg` is positional | undocumented | precision, options | confirmed |
| D013 | `Vm`, `Anp`, `At` undefined | documentation error or omission | missing descriptors | confirmed; `Vm`, `At` dropped (decided) |
| D014 | Project and command-line options | documentation error | labels, input type | mixed |
| D019 | Other formula errors in the sources | documentation error | none | confirmed |
| D020 | Percentile rounding | ambiguous source | `Q1`-`Q3`, `I50` | confirmed |
| D021 | `t_cont` and `s_cont` exchanged on a help page | documentation error | user settings for 3D | suspected |
| D022 | Residue groups accept few operators | undocumented (decided: R engine calculates all, trivial columns removed on request) | missing descriptors | confirmed, decided |
| D023 | Custom properties shadowed by hidden names | undocumented | custom properties | suspected |
| D024 | `G` of negative values | ambiguous source (decided: sign of the majority) | `G` of signed indices | confirmed, corrected in the R engine |
| D025 | Custom property names starting with `w` | implementation bug | IDL runs abort | confirmed |
| D026 | -9999 is both a value and a code | undocumented | custom properties; results equal to -9999 | confirmed |
| D028 | `GR` keeps x when the neighbours sum to exactly 1 | implementation bug | rare `GR` values | confirmed, corrected per the modifier rule |
| D029 | `IB` next to zero values | undocumented | `IB` of indices with zeros | confirmed, rule read in the source; decided: modifier rule |
| D030 | Custom range ending after the last residue | undocumented (decided: truncated at the last residue) | custom groups, short proteins | confirmed, corrected in the R engine |
| D031 | TAE section of projects is `cdk:`, not `cdk indices:` | documentation error | TAE in projects | confirmed |
| D032 | Chains other than `A` counted twice | implementation bug | every descriptor of `PRT`, residue and property groups of such structures | confirmed, R correction decided |
| D033 | Blank chain identifiers lose the secondary structure | implementation bug | `HEX`, `SHT`, `TRN`, `RCL` | confirmed, R correction decided |
| D034 | Residues counted once per secondary-structure record | implementation bug | `SHT`, `TRN`, `HEX` with repeated or overlapping records | confirmed, R correction decided |
| D035 | Torsion-angle classes and their weights | documentation differs (help pages; the SI agrees with the engine) | `wPhiH`...`wPsiI` | confirmed; decided: the engine is intended |
| D036 | `wCO` without sequence separation; project runs give no values | implementation bug (projects); formula decided as the engine | `wCO` | confirmed; formula kept, project runs corrected in the R engine |
| D037 | Weights and modifiers of 3D indices | undocumented restrictions, failures | weighted 3D indices | confirmed |
| D038 | Accessible areas 6-10 % too large: the neighbour list drops the first atom of every grid box | implementation bug | `A`, `DA`, `DAnp`, `INT`, `SUP`, `wSp`, `wDHBd`, `W(F)`, `Gw(F)`, `DGw` and the functions built on areas | confirmed, reproduced exactly; decided: a bug (corrected in the R engine) |
| D039 | Sign of `DA` and `DAnp`; hydrogens in the non-polar area | documentation differs | `DA`, `DAnp` | confirmed; decided: the engine is intended (folded minus unfolded, never positive; see D066) |
| D040 | `SUP<p>` holds the internal residues (IDL runs) | implementation bug | `SUP`; `INT` when no residue is internal | confirmed, corrected in the R engine |
| D041 | Several `INT`/`SUP` tags in one IDL run share one group | implementation bug | `INT`, `SUP` in IDL | confirmed, corrected in the R engine |
| D042 | `kw` of `DGw` is 0.295857, not 0.459179 | documentation differs | `DGw` | confirmed |
| D043 | `W(F)` and `Gw(F)` are 0 for internal residues; superficial = above a fixed 5 % | undocumented; documentation differs (help: area other than zero) | `W(F)`, `Gw(F)`, `DGw` | confirmed; decided: the engine is intended |
| D044 | `Gc(F)` is not calculated; the catalog's `DGc(F)` is a residue `DGconf` | implementation gap | `Gc(F)` | confirmed |
| D045 | `DGel`: kel = 7.607573 and the radius of gyration | documentation differs | `DGel` (its `ECI` values also D018) | confirmed |
| D046 | `DGLJ`: kLJ = 63.9809 | documentation differs | `DGLJ` | confirmed |
| D047 | `lnFD` divides by N - 1 - x | help page differs; the SI agrees with the engine | `lnFD` (help only) | confirmed; closed (decided: the engine and the SI) |
| D048 | `wDHBd`: the bond search stops at the first bond of either kind | implementation bug, with D038 | `wDHBd`, `DGHBd` and the functions that contain it | confirmed, reproduced exactly; decided: a bug (corrected in the R engine, burial below 0.01 A^2 as the engine) |
| D049 | Project functions: constants and formulas of 4.0 | documentation differs | `DGfold`, `DGwat`, `DGconf`, `DGpack`, `ln(kf)`, `DGscr`, `DGHBd` | formulas read in the source; decided: `DGpack` is the full packing term, contained in `DGscr` and `DGfold`; `ln(kf)` the help's model; fitted constants 1 and 0 (D067) |
| D050 | `wCLQ` divides by the connected pairs only | implementation bug | `wCLQ` | confirmed |
| D051 | Local contacts of `wFLC`, `wNLC` start at a separation of 2 | documentation differs | `wFLC`, `wNLC` | confirmed |
| D052 | `wRWCO` is not calculated | implementation bug | `wRWCO` | confirmed |
| D053 | Weights `Ap`, `NumAtoms`, `Psi`, `Phi` undocumented | undocumented | weighted 3D indices | measured |
| D054 | 4.5 residue table: unmodified values, every column labelled `_NO` | documentation differs | `<name>_AA.txt` of 4.5 | confirmed |
| D055 | 4.5: `Gc(F)` in an IDL stops the residue table | implementation bug | `<name>_AA.txt` of 4.5 | confirmed |
| D056 | Amide hydrogens: template placement, prolines included, none at all when a backbone atom is missing | undocumented; dead proline test | `A` and every index built on areas or hydrogen bonds | confirmed (placement), from the source (missing atoms) |
| D057 | `DGpack`, `DGfold`, `DGscr`: torsion constant applied twice, electrostatic term uses r_i^2 | implementation bug | `DGpack`, `DGfold`, `DGscr` | from the source; corrected in the R engine |
| D058 | Modifiers lose structures with more than one chain in IDL runs | implementation bug | `AC`, `GR`, `IB`, `ES` (lost), `KH` (0) on multi-chain structures | confirmed; decided: each chain separately |
| D059 | Per-residue weights shifted from `NumAtoms` on; pair weight `Ap` mixes two formulas | implementation bug | weighted 3D indices with `NumAtoms`, `DHf`, `Ap`, `TopDist`, `Psi`, `Phi` | confirmed |
| D060 | `I50` of a one-residue group is the value itself | documentation differs | `I50` of groups with one residue | confirmed, decided: the engine is intended |
| D061 | `dHSG` has no effect: the water indices always use 9.4 A | implementation bug | `W(F)`, `Gw(F)`, `DGw` with `dHSG` other than 9.4 | confirmed, corrected in the R engine (decided) |
| D062 | Contacts between chains are ignored | undocumented (decided: allowed) | contact indices of multi-chain structures | from the source; corrected in the R engine |
| D063 | Topological distance = difference of residue numbers | undocumented | contact indices of structures with missing residues or numbering gaps | confirmed |
| D064 | The nitrogen of proline is never an unpaired donor | undocumented (help: every buried backbone N) | `wDHBd`, `DGHBd` and the functions that contain it | from the source; decided: the engine is intended (R engine follows) |
| D065 | `DGHBd` energies: 2.929 and 11.715 kJ/mol, not 9.21 and 19.05 | documentation differs | `DGHBd`, and in the JAR `DGpack`, `DGscr`, `DGfold` | confirmed; decided: the engine is intended (R engine follows) |
| D066 | Folded residues exceed the unfolded areas of `DA` and `DAnp` | documentation differs (help: area in the fully exposed state) | `DA`, `DAnp`, `INT`, `SUP`, `wSp`, `W(F)`, `Gw(F)`, `DGw`, `Gs(U)`, `DGs`, and through them `DGwat`, `DGscr`, `DGfold` | confirmed; decided: unfolded = maximum exposure, for every index that uses the unfolded areas (corrected in the R engine); model residue between the flanking peptide units, separate values at chain ends (revised 2026-12-23) |
| D067 | Fitted constants of the energy indices and functions | implementation differs (decided: the fitted values do not apply to the R engine's terms) | `DGLJ`, `DGel`, `DGtor`, `DGw` (a constant factor each), `DGwat`, `DGscr`, `DGfold`, `ln(kf)` | decided: factors 1, intercepts 0 until refitted (R engine) |

## Causes in the source code

Read in the decompiled 4.5 source `[D]` (class names of package `uclv.camdbir.protdcal`; the development build has the same code). "As measured" means that the source does what the entry already describes. Entries not listed (D009-D014, D019, D021-D025, D030, D031, D037, D039, D054) were not looked up in the source, or concern the documentation only.

| ID | Where | Cause |
|---|---|---|
| D001 | `Classics.MeanInformation`, `TotalInformation` | bins `[from, to)` advance by `to += bin` while `from <= last`; the maximum opens bin k + 1 (as measured). |
| D002 | `controller.task.Task` (project reader) | field 2 of `options` goes to `setGeometricMeanOption`, field 3 to `setArmonicMeanOption`, the reverse of the header's names. |
| D003 | `Means`, `OutputWriterSpecific` | option 0 calls `M_Med_Armonica_2` / `G_Med_Geometrica_2`, option 1 the `_1` methods, option 2 the `_3` methods. `M_Med_Armonica_1` and `_2` have identical bodies, so options 0 and 1 give the same `M`; `G_Med_Geometrica_1` returns 0 at the first zero. For an all-zero group every `G` method assigns -9999 to a local variable and returns 0. |
| D004 | `WindexFunctions.getValue` | a neighbour outside the chain raises an exception that is caught as "no neighbour"; with none on either side the unmodified value is returned. |
| D005 | `WindexFunctions.productoriaRoot`, `getAllSubGraphs` | each segment contributes sqrt(exp(mean of ln abs(x))), with zeros and undefined values skipped in the sum but counted in the mean; segments are all runs of 1 to m consecutive residues. |
| D006 | `WindexFunctions.IvanciucBalaban` | factor `(capacity - 1) / 2`. |
| D007 | `WindexFunctions.getAllSubGraphs`, `getValueIvanciuc` | `KH` throws when m exceeds the chain length (caught, logged, no value written); `IB` reads residue `pos + 2` at positions 0 and 1 without a length check. |
| D008 | `controller.task.SpecificTask.checkWDX` (IDL reader) | the modifier is stored at key `ind - 1`. When the index of the same tag was refused, `ind` was not advanced, so the modifier overwrites that of the previous tag; the clean-up then removes key `ind`, which holds nothing. |
| D015 | `Distances.N1_Dist_Manhattan`, `N3_Dist_Minkowski` | plain sum; cube root of the sum of cubes; no absolute value. |
| D016 | `Statistics.S_Skewness` | denominator `n * (n - 2)` instead of `(n - 1) * (n - 2)`. |
| D017 | `Statistics.K_Kurtosis` | `M4 += (M2 += d*d) * M2` (as measured). |
| D018 | `IndexTools` (static arrays) | the columns are in the order ARNDCQEGHILKMFPSTWYV; in `IP`, `Pa`, `Pb`, `Z1`-`Z3` and `ECI`, GLN (position 6) holds GLU's values and GLU (position 7) GLN's. |
| D020 | `Statistics.Q1_Percentile_25`, `Q2_Percentile_50`, `Q3_Percentile_75` | element `n / 4`, `n / 2`, `3n / 4` (integer division, counted from 0) of the sorted list. Residues with -9999 are in the list (sorted first) and in n; a position that falls on one of them moves to the next defined value. |
| D026 | `Means`, `Distances`, `Statistics` | sums skip residues whose value is -9999, but every denominator is the group size, which counts them (`A`, `P2`, `P3`, `G`, `M`, `V`, `S`, `K`, percentiles). |
| D027 | `Statistics.S_Skewness`, `K_Kurtosis` | `n * (n - 2)`, `n * (n + 1)` and `(n - 1) * (n - 2) * (n - 3)` are `int` products. |
| D028 | `WindexFunctions.Gravitational` | `if (tmp != x) tmp /= chainLength`. |
| D029 | `WindexFunctions.getValueIvanciuc`, `SumVertex2`, `SumVertex3` | a residue gets -9999 (left out of the sums, hence 0) when it and the neighbours checked are all 0. The check covers i - 2 to i + 2 inside the chain, but only i and i + 1 at the first residue, i - 1 to i + 1 at the second and the second-to-last, and i - 1 and i at the last; this is the asymmetric pattern of D029. A sum S = 0 counts as 1. |
| D032 | `io.input.PDBReader` | at each `TER` the chain is stored again under a counter key `A`, `B`, ... (`prot.getStrands().put("" + chainID, chain)`), besides the key of its own identifier that CDK's `addAtom` created. A first chain whose identifier is not `A` is listed twice. |
| D033 | `PDBReader`, `GroupsManipulator.getAllResidues` | a blank chain identifier is replaced by `A` when atoms are read; HELIX, SHEET and TURN records keep the blank, and no strand " " is found. |
| D034 | `HelixRanges`, `SheetRanges`, `TurnRanges` | each record's residues are appended (`addAll`) without removing repeats. |
| D036 | `IndexTools.CO`, `denominador`, `ConfigIndices` | numerator: sum of the contact weights, without abs(i - j); denominator: number of ordered contact pairs times N. Projects: `new wCO()` leaves `parameters` null, so `denominador` catches the exception and every residue is missing. |
| D038 | `io.utils.NeighborList` | the first atom of every grid box is never registered (see D038). |
| D035 | `topographic.wPhiH` ... `wPsiI`, `HiedralAngles.torsionAngleDegree`, `WeightsFunctions.weightTwoResidues` | as measured: H and S with included bounds, I the complement (`value < -159.0 || value > -27.0 || value > -99.0 && value < -87.0` for phi); the weight is that of the pair (i - 1, i) for phi and (i, i + 1) for psi; per chain, the residue without the angle gets 0. |
| D040 | `SpecificGroupBuilder.Group_Sup` (IDL) | for each `INT`/`SUP` tag, the superficial residues are stored under the tag's group and then, under the same name, the internal ones, which replace them if there are any. Both groups therefore hold the internal residues, or the superficial ones when no residue is internal. The project builder `GroupBuilder.Group_Sup` files them under `SUP` and `INT` correctly. The rule is `ResidueUtility.SuperficialByCutoff`: area >= p % of the unfolded area. |
| D041 | `SpecificTask.checkGRP`, `SpecificGroupBuilder.Group_Sup` | the threshold is cut from the group name (`SUP25.0` becomes `SUP`), so all `SUP` tags share one group and all `INT` tags another. The threshold is looked up in the parameter table with the position of the group in the group list, whereas the table is keyed by tag number. |
| D043 | `thermodynamic.Gwf`, `Wf`, `DescriptorTools.NumberOfNearWaterMoleculesFolded`, `NumbNearSupHydroResidues`, `ResidueUtility.Superficial` | superficial = area truncated to two decimals above 0.05 times the unfolded area; the threshold is a constant, not the parameter `area`. |
| D042, D045, D046 | `IndicesParameters` | the constants are fields: WF1 = 0.078953 (knp), WF2 = 0.295857 (kw), WF3 = -0.080165, WF4 = 63.9809 (kLJ), WF5 = 7.607573 (kel), WF6 = 1.219202 (torsion), WF7 = 0.010238. Nothing changes them at run time. |
| D044 | `thermodynamic.DGcf`, `FunctionsTools.DGc_formula` | see D044. |
| D047 | `IndexTools.lnFD_formula` | divides by N - 2 for the terminal residues and N - 3 for the others. |
| D048 | `IndexTools.MissedHbond` | the search stops at the first bond of either kind (see D048). |
| D049 | `indices.functions.*`, `FunctionsTools` | see D049 and D057. |
| D050 | `IndexTools.CLQ` | the denominator is accumulated inside the test that requires the j-l contact. |
| D051 | `IndexTools.FLC`, `NLC`, `FLCden`, `ResidueUtility.checkContactByDistance` | local contacts: C-alpha within `s_cont`, sequence separation 2 to 4 (separations 0 and 1 are refused by `checkContactByDistance`); the denominator sums every ordered pair within `s_cont` with separation of at least 2 (as measured). |
| D052 | `topographic.wRWCO.execute` | passes `strand.getMonomerNames()` (a key set) where an `ArrayList` is expected. The cast throws `ClassCastException` for every residue and the handler stores -9999. The other contact indices pass `getMonomerNamesInSequentialOrder()`. |
| D053 | `WeightsFunctions.weightTwoResidues` | pair weights: `NumAtoms` is the product of the residues' atom counts from the property table, `TopDist` the sequence separation, `Psi`/`Phi` a torsion angle of the pair, `Ap` see D059. |
| D055 | `OutputWriterSpecific.printAALine` | the tag `Gc(F)` names no calculated index (D044), so its residue value is null. |
| D056 | `io.utils.StructureRepair` | see D056. |
| D057 | `functions.DGcp`, `DGf`, `DGscore`, `FunctionsTools.DGcp_formula_faster` | see D057. |
| D058 | `WindexFunctions` with `includeWindexID = true` (IDL worker) | see D058. |
| D059 | `WeightsFunctions.weightResidue`, `weightTwoResidues` | see D059. |
| D060 | `Statistics.I50` | `if (array.size() == 1) return array.get(0);` before Q3 - Q1. The percentile methods return the single value too, so Q3 - Q1 would give 0. |
| D061 | `DescriptorTools.NumbNearSupHydroResidues`, `IndicesParameters.getdHSG` | the C-alpha distance is compared with the literal 9.4; `getdHSG()` is called nowhere. |
| D062 | contact indices (`wCO`, `wNc`, ...), `IndexTools`, `ResidueUtility.topologicalDistance` | each index loops over the chains (`getStrandNames`) and searches contacts among the residues of the same chain; `topologicalDistance` returns -1 for residues of different chains, which `checkContact` refuses. |
| D063 | `ResidueUtility.topologicalDistance` | the absolute difference of the residue numbers parsed from the monomer names. |
| D064 | `IndexTools.MissedHbond`, `FunctionsTools.DGMissedHbond_aa` | `if (!act.getMonomerType().equals("PRO"))`: a proline is tested only at its O; its N never counts. |
| D065 | `FunctionsTools.DGMissedHbond_aa` | each unpaired buried N adds 2.929 and each unpaired buried O 11.715 to the result. |
| D066 | `properties.LoadProperties`, `topographic.DA`, `DAnp` | one hard-coded total and non-polar unfolded area per residue type (in every atom entry of the type); `DA` = `ResidueUtility.surface` minus the total, `DAnp` = `areaNP` (atoms other than N, O and H) minus the non-polar area. Their origin is not stated. The surface rules (`ResidueUtility.Superficial`, `SuperficialByCutoff`: water indices, `INT`, `SUP`, `wSp`) and `Gs(U)` (HP times the total) use the same total: the R engine's rules reproduce the JAR's values exactly with it. |

## Entries that change numbers

### D001 - Information content uses k + 1 bins
- **Source:** SI Table SM-9 (p. 13) and help *classics*: the sum runs over the K bins defined by the user.
- **Engine:** the width is (max - min)/k, bins are `[low, high)`, and both edges advance by repeated addition until `low` exceeds the maximum. The maximum therefore normally occupies an extra bin; accumulated rounding occasionally puts it in bin k. `[F]`, `[P]`, bytecode (`Classics`).
- **Type:** undocumented behavior. **Impact:** most `MI`, `SI`, `TI` values. With one bin the published formula gives 0; the engine gives more than 0.5 bit for nine distinct values.
- **Resolution:** document the rule, or put the maximum in the last bin. A fix changes most published `MI`/`SI`/`TI` values.
- **Decision (2026-12-22):** the maximum goes in the last bin: k bins of width (max - min)/k, closed below, the last one closed above. Documented, with a note on the legacy engine, in `docs/tables/sm09-information.Rmd`.
- **R engine:** applied correction, without a switch: bin min(floor((x - min)/w), k - 1) + 1. Where the maximum shares the last bin with other values, `MI`, `SI` and `TI` differ from the JAR; where it is alone there, they agree (91.7% of the 5,608 information-content values of `benchmarks/parity-r-engine.R`, 81% of the cells of `[Q]` with 3 to 50 bins). The same group values with the JAR's bins (a test helper) give exactly the JAR's values `[Q]`. The earlier dependence of the bins on the last bits of the additions (327 of about 21,800 cells in `[Q]`) is gone. `[E]`, `[Q]`

### D002 - The two mean options are read in the opposite order
- **Source:** help *Projects*, Tutorial pp. 22-23 and the header of every project file: `harmonicMeanType,geometricMeanType`.
- **Engine:** field 2 controls the geometric mean `G`, field 3 the harmonic mean `M`. In `parameter.cfg` the order is geometric, then harmonic, as named. `[P]`
- **Type:** documentation error or parser bug. **Impact:** only when the two options differ and the group contains zeros.
- **Resolution:** exchange the names in the header and help; swapping the parser would change old projects.
- **Decision (2026-12-22):** the parser is kept (field 2 for `G`, field 3 for `M`) and the documentation is corrected (`docs/tables/sm07-means.Rmd`). The header's names are not read by the JAR (`Task` only tests that the line starts with `option`), so the package writes the header in the parser's order, `options(decimals,geometricMeanType,harmonicMeanType,...)` (author decision, 2026-12-22), in its project files and in the JAR wrapper's runs, and reads files with either header. In R the options are named (`geometric_zero`, `harmonic_zero`).

### D003 - Mean option 1 does not print -9999
- **Source:** Tutorial p. 11 and help *means*: option "PRINT -9999" prints -9999 for an empty group (`G`) or when any element is zero (`M`).
- **Engine:** with values 0, 2, 4, 8, option 1 gives `G` = 0 and `M` = 4.571429, the same `M` as option 0. An all-zero group gives `G` = 0 and `M` = -9999 under every option. `[P]`
- **Type:** implementation differs from the documentation. **Impact:** a value is reported where a missing value is documented.
- **Resolution:** author decision.
- **Source code `[D]`:** see "Causes in the source code": the routines of options 0 and 1 for `M` are identical; option 1 of `G` returns 0 at the first zero; for an all-zero group every `G` routine assigns -9999 to a local variable and returns 0.
- **Decision (2026-12-22):** `G` and `M` of an empty or all-zero group are undefined (-9999, `NA` in R). In a mixed group the zeros are skipped and still count in the size N of the group. Documented in `docs/tables/sm07-means.Rmd`, with a note on the legacy engine.
- **R engine:** applied correction, without a switch. Options 0 and 1 give the same values (zeros skipped, N the group size; option 1 kept as an alias of option 0, author decision 2026-12-22, so that existing projects run unchanged; the JAR engine keeps its own option 1); option 2 still removes the zeros from N. Differs from the JAR for `G` of all-zero groups (0 in the JAR; 52 values in `benchmarks/parity-r-engine.R`) and for `G` with option 1 in groups with a zero (0 in the JAR). `M` agrees with the JAR in every case `[Q]` (all-zero groups -9999 there, `NA` here). `[E]`, `[Q]`

### D004 - Residues without a neighbour at distance k keep their value (`AC`, `GR`)
- **Source:** Paper Eq. 6 (p. 5) and SI Table SM-10 (p. 14): the sum contains only pairs at distance exactly k, so such a residue should get 0. Paper Table 1 has no such case.
- **Engine:** the unmodified value is kept (not divided by k*N either). `Mw_AC2_PRT_N1` of the protein `AC` is 174; the formula gives 0. `[P]`
- **Type:** undocumented behavior. **Impact:** proteins shorter than 2k + 1 residues have such residues; quantities of different dimension (x and x^2) are then mixed.
- **Resolution:** document it, or return 0.
- **Decision (2026-12-22):** the unmodified value is intended (modifier rule above). The R engine keeps it, without a switch; the documentation is corrected (`docs/tables/sm10-modifiers.Rmd`).
- **Agreement:** the exact-distance condition, and the division by both N and the distance in `GR` (published as `GV`), match SM-10.

### D005 - `KH` has an additional root
- **Source:** SI Table SM-10 and help *windex*: each segment contributes the square root of the product of its values.
- **Engine:** each segment of n residues contributes product^(1/(2n)). `[P]`
- **Type:** implementation bug or documentation error. **Impact:** all `KH<m>` with m > 1. A segment of ALA and CYS (`Mw` 71 and 103) contributes 9.25 instead of 85.5. The Paper reports that this operator "produces the top relevant descriptors" (discussion of Figure 5).
- **Resolution:** author decision. Changing the engine changes all published `KH` values; changing the documentation does not.
- **Decision (2026-12-22):** the engine is intended: each segment contributes the square root of the geometric mean of its non-zero values. The R engine keeps it, without a switch; only the documentation changes (`docs/tables/sm10-modifiers.Rmd`).

### D006 - `IB` factor
- **Source:** SI Table SM-10: (N - 1) times the sum over adjacent residues of (S_i S_j)^(-1/2). The help image shows a different formula: n^2 (n - 1)/(n + 1), with L instead of S.
- **Engine:** (N - 1)/2 times the SM-10 sum. `[P]`
- **Type:** bug or documentation error; the sources also contradict each other. **Impact:** exactly half of SM-10, for every `IB` value.
- **Resolution:** correct both documents to the engine, unless the author prefers SM-10.
- **Decision (2026-12-22):** the engine is intended. SM-10's formula is the index of the whole protein, a sum over adjacent pairs; each pair enters the values of both of its residues, so the per-residue factor (N - 1)/2 makes the sum over all residues equal SM-10 (residue-level rule above). The R engine keeps it, without a switch.

### D007 - `KH` and `IB` on short proteins
- **Source:** no restriction is documented.
- **Engine:** `KH<m>` for a protein shorter than m gives 0 plus an `ERROR` in an IDL run, but the *unmodified* value under the `KH` label in a project run (174 instead of 0 for `AC`, m = 3). With an information-content column the cell is omitted and later values shift left. `IB` loses two-residue proteins completely (`IndexOutOfBoundsException`). `[P]`
- **Also:** `IB` fails the same way for three-residue proteins (`IndexOutOfBoundsException` in `WindexFunctions.getValueIvanciuc`, index 3 of size 3, from the stack trace); four residues work. `[Q]`
- **Type:** implementation bug. **Resolution:** define the result (segments up to the protein length are well defined) and use it.
- **Source code `[D]`:** `KierHall` catches the exception of `getAllSubGraphs` and logs that the operator "dont be apply ... because the residues lenght is short": the value is not written, so a project keeps the unmodified value and an IDL run reports 0. `getValueIvanciuc` returns the value itself for a chain of one (multiplied by the factor (N - 1)/2 = 0 afterwards); chains of two and three fail only because positions 0 and 1 read residue `pos + 2`.
- **R engine (modifier rule, 2026-12-22):** `KH<m>` on a chain shorter than m keeps the unmodified values, as the engine intends in projects; `IB` keeps the unmodified value on a chain of one and follows the formula on chains of two and three. `[E]`, `[Q]`

### D008 - An undefined index changes the modifier of the tag before it
- **Source:** not documented.
- **Engine:** `Mw_AC2_ALA_N1` followed by `Vm_NO_PRT_N1` returns `Mw_NO_ALA_N1`. `[C]`, `[P]`
- **Type:** implementation bug. **Impact:** a different descriptor is calculated without a specific message.

### D015 - `N1` and `N3` do not take absolute values
- **Source:** SI Table SM-6 (p. 10): sums of |L| and |L|^3. The help images show the sums without absolute value. The sources contradict each other.
- **Engine:** plain sum; signed cube root of the sum of cubes. Values -3, -1, -2 give `N1` = -6 (SM-6: 6) and `N3` = -3.30 (SM-6: 3.30). `[F]`
- **Type:** contradictory sources. **Impact:** `N1`, `N3` (and `P3`) of every index with negative values: `HP`, `Z1`-`Z3`, `DHf`, `Xi`, `Gw(U)`, `Gs(U)`, and any index after `ES`.
- **Resolution:** correct SM-6; `N1` as a signed sum is also how the help uses it for totals.
- **Decision (2026-12-22):** signed values, as in the engine; SM-6 is corrected (`docs/tables/sm06-norms.Rmd`). **R engine:** follows 4.0, without a switch.

### D016 - Skewness factor

*n* is the group size, *d_i* = x_i - mean, *V* the variance with n - 1 (operator `V`).

| | Formula |
|---|---|
| Published (SI Table SM-8, p. 12; help *statistics*) | S = n * sum(d_i^3) / [(n - 1)(n - 2) * V^(3/2)] |
| Implemented | S = n * sum(d_i^3) / [n (n - 2) * V^(3/2)] = sum(d_i^3) / [(n - 2) * V^(3/2)] |

- **Relation:** S(engine) = S(published) * (n - 1)/n. The sign and the ranking within one group size are right; the value is 33% low for n = 3, 10% for n = 10, 1% for n = 100. For -3, -1, 0, 2, 5, -2: 0.7533 instead of 0.9040.
- **Undefined (`-9999`):** n < 3 or V = 0.
- **Is the published formula a skewness?** Yes. It is the standard sample skewness G1 = k3 / k2^(3/2), the ratio of unbiased cumulant estimators (Joanes and Gill 1998, type 2), also reported by SAS, SPSS and the spreadsheet function SKEW. It is 0 for symmetric values, changes sign for the mirror image, does not depend on location, scale or the order of the residues, and approaches the skewness of the distribution in large groups (2.00 for an exponential distribution). Its absolute value cannot exceed sqrt(n). It needs the standard deviation with n - 1, as in SM-8; with the n of the help page (D019) it would be G1 * (n/(n - 1))^(3/2). `[M]`
- **Is the implemented formula a skewness?** Yes, but not a standard estimator. It has all the properties above and the same large-group limit, and lies between G1 and b1 = m3 / s^3. Within one group size it ranks proteins exactly as G1 does; between sizes it is smaller by (n - 1)/n. `[M]`
- **How it was found:** from output alone, sum(d_i^3) / (S * V^(3/2)) equals n - 2 for 14 sizes from 3 to 150 (published: (n - 1)(n - 2)/n). Confirmed in the bytecode (`Statistics.S_Skewness`). `[F]`
- **Type:** probable implementation bug (n in place of n - 1). **Impact:** all `S`.
- **Resolution:** replace n by n - 1 in the denominator. Existing values can be corrected without the engine: multiply by n/(n - 1). See also D027 for very large sizes.
- **Decision (2026-12-22):** the missing factor is incorporated in the R engine; the documentation notes its absence in the legacy engine.
- **R engine:** the published G1 (applied correction), documented with the legacy behaviour in `docs/tables/sm08-statistical-invariants.Rmd`. `[E]`

### D017 - Kurtosis is not a kurtosis

Same symbols; residues are numbered i = 1 ... n in the order in which the engine visits them.

| | Formula |
|---|---|
| Published (SI Table SM-8; help *statistics*) | K = [n(n + 1) * X4 - 3 (n - 1) * X2^2] / [(n - 1)(n - 2)(n - 3) * V^2], with X2 = sum(d_i^2) and **X4 = sum(d_i^4)** |
| Implemented | the same expression with **X4 = sum over i of (d_1^2 + d_2^2 + ... + d_i^2)^2** |

With A_i = d_1^2 + ... + d_i^2, so that A_n = X2, the implemented value is

K(engine) = (n - 1) / [(n - 2)(n - 3)] * [ n(n + 1) * sum(A_i^2) / A_n^2 - 3 (n - 1) ]

- **Cause:** in `Statistics.K_Kurtosis` the loop does `X2 += d*d; X4 += X2*X2;`. The second statement should add `d*d*d*d`.
- **What it measures:** mostly the group size. If the deviations are of similar size, A_i / A_n is about i/n and K is about n^2/3. For `Mw` of a protein with 78 residues the engine gives 2710.4; the published formula gives -0.22. For -3, -1, 0, 2, 5, -2: 30.65 instead of 0.25.
- **It depends on the visiting order,** which has no scientific meaning:
  - *Built-in groups:* a fixed order of residue types, whatever the sequence.

    | Group | Order |
    |---|---|
    | `PRT` | A R N D C Q E G H I L K M F P S T W Y V |
    | `AHR` | A L M C Q K H E |
    | `BSR` | I V F W T Y |
    | `RTR` | P N G S D |
    | `UCR` | N C S T Y Q |
    | `ARM` | F W Y H |
    | `ALR` | P I A V L M G |
    | `NPR` | P I A V L F W M G |
    | `PLR` | N C S T Y Q K H R D E |

    `PCR`, `NCR` and `UFR` have three or two residue types and were not determined.
  - *Residues of the same type:* the iteration order of a Java `Hashtable` with the keys letter + position from 0 (`A0`, `R1`, ...). This matters only when equal residues have different values, as with `ES`.
  - *Custom range groups:* sequence order. A range group over the whole protein therefore gives another `K` than `PRT`, for the same residues.
- **Consequence:** for an unmodified property in a built-in group, `K` depends only on the residue composition; assigning the same values to other residue types changes it, which no true moment does.
- **Undefined (`-9999`):** n < 4 or V = 0.
- **Is the published formula a kurtosis?** Yes, an **excess** kurtosis: the standard sample statistic G2 = k4 / k2^2 (Joanes and Gill 1998, type 2; SAS, SPSS, spreadsheet function KURT). It is 0 for a normal distribution (not 3), -1.2 for a uniform, 3 for a Laplace and 6 for an exponential distribution, and recovers these values in large groups. Its size factors make it unbiased for normal samples, where Fisher's uncorrected g2 averages -6/(n + 1). It lies between -2(n - 1)/(n - 3) and n. The SI and help call it "Kurtosis" without "excess", and it needs the standard deviation with n - 1, as for `S`. `[M]`
- **Is the implemented formula a kurtosis?** No. A kurtosis is a property of the set of values; the engine's `K` changes when the same values are visited in another order. It does not depend on location, scale or the mirror image, but for 100,000 values from a uniform, normal, Laplace or exponential distribution (excess kurtosis -1.2 to 6) it is n^2/3 within 1% in all four cases. Typical values are far above n, the largest excess kurtosis that n values can have: 2,710 for 78 residues. `[M]`
- **Note on both published statistics:** their size factors treat the residues of a group as a random sample from a larger population. For a whole protein the residues are the population, and the uncorrected g1 and g2 would describe them; the corrections multiply g1 by sqrt(n(n - 1))/(n - 2), that is 1.49 for n = 5, 1.19 for n = 10 and 1.02 for n = 78. This is a common convention, not an error, but it ties values of small groups to their size. Small groups also give imprecise values: for normal data the standard deviation of G2 is 1.3 at n = 10.
- **How it was found:** from output alone. (1) Solving the published formula for X4 returns the sum of squared running totals for 13 sizes from 4 to 150, never the sum of fourth powers. (2) With a property that is 1 for one residue type and 0 for the others, `K` identifies the position at which that type is visited. (3) The complete model reproduces the engine for 11 sequences of 7 to 3,000 residues, 4 groups, `NO` and `ES`. Confirmed in the bytecode; the hash table was found there and then tested. `[F]`
- **Type:** implementation bug. **Impact:** all `K`. Models trained with `K` are reproducible only with this engine, and may use it as a proxy for length and composition.
- **Resolution:** correct the statement above, under a new label or version, and warn users of existing `K` features. `pdc_run()` returns the engine's values with a warning of class `protdcal_kurtosis_warning`, once per call. Existing values cannot be converted; they must be recalculated from the sequences. The help text for Kurtosis also starts with a description of surface area.
- **R engine:** the published excess kurtosis G2 (applied correction; author decision 2026-12-22: the correct formula, implemented and documented, with a note on the legacy engine). It does not depend on the order of the residues. Documented in `docs/tables/sm08-statistical-invariants.Rmd`. `[E]`

### D027 - Integer overflow in `K` and `S` of large groups
- **Source:** no size limit is stated.
- **Engine:** the products of sizes are calculated as 32-bit integers. (n - 1)(n - 2)(n - 3) no longer fits from **n = 1,293**, so `K` changes sign or size at random: for a 1,293-residue test protein it is negative where the formula of D017 gives a positive value; 1,292 residues are correct. n(n - 2) in `S` overflows from n = 46,342 (sign reversed in one probe; 46,341 is correct).
- **Evidence:** `[F]` for `K` at 1,292, 1,293 and 3,000 residues; bytecode; one manual probe for `S`.
- **Type:** implementation bug. **Impact:** all `K` of groups with more than 1,292 residues, on top of D017. `S` only for unrealistically long sequences.
- **Resolution:** calculate the products as `double`.
- **R engine:** the sizes are doubles (`pdc_skewness`, `pdc_kurtosis` in `R/r-operators.R`; author decision 2026-12-22: prevent it, and note the legacy behaviour in the documentation). `K` at 1,293 and `S` at 46,342 residues equal the published formulas. `[E]`

### D018 - GLN and GLU values are exchanged in the property table
- **Source:** SI Table SM-4 (p. 7) and help *Property Based Indices* (`idx2d.html`) give the same table. GLN: `IP` 3.22, `Z1`-`Z3` 3.08, 0.39, -0.07, `Pa` 1.44, `Pb` 0.75, `ECI` 1.31. GLU: `IP` 5.65, `Z1`-`Z3` 2.18, 0.53, -1.14, `Pa` 1.27, `Pb` 0.80, `ECI` 1.36.
- **Engine:** the same values for all 11 tabulated properties and 20 residues `[F]`; they are compiled into `IndexTools` (static arrays, bytecode), so neither a resource file nor the reader is involved.
- **Against the sources that SM-4 cites:**

  | Column | Cited source | Checked against | Result |
  |---|---|---|---|
  | `Pa`, `Pb` | Levitt 1978 | AAindex LEVM780101, LEVM780102 | identical except **GLN and GLU exchanged** |
  | `Z1`-`Z3` | Hellberg et al. 1987 | z-scale table of PQsarDB (secondary; original not accessible) | identical except **GLN and GLU exchanged** |
  | `IP` | Lehninger | AAindex ZIMJ680104 (Zimmerman 1968) | **GLN and GLU exchanged**; five other residues differ by up to 0.21, so the column comes from another table. Chemistry decides: GLU has an acidic side chain and the low isoelectric point (3.22), GLN the neutral one (5.65). |
  | `HP` | Kyte and Doolittle 1982 | AAindex KYTJ820101 | identical; GLN = GLU = -3.5, so an exchange would not show |
  | `Mw` | Lehninger | residue masses | correct (GLN 128, GLU 129) |
  | `Pt` | Levitt 1978 | AAindex LEVM780103 (weighted), LEVM780106 (unweighted) | **matches neither:** 11 residues differ from LEVM780103 by 0.01-0.02, all 20 from LEVM780106. GLN > GLU in the engine (1.00, 0.97), GLU > GLN in both Levitt scales (0.98, 0.99 and 0.92, 1.02). Probably exchanged too, but the source table is unknown. |
  | `ECI` | Collantes and Dunn 1995 | the original source, checked by the author (2026-12-22) | **GLN and GLU exchanged**: GLN 1.36, GLU 1.31 |
  | `ISA` | Collantes and Dunn 1995 | the original source, checked by the author (2026-12-22) | correct (GLN 19.53, GLU 30.19) |
  | `Vm` | Zamyatin 1972 | not checked | the engine does not define `Vm` (D013) |

  The checks against AAindex and the z-scales are in `[F]`, "GLN and GLU are exchanged in IP, Pa, Pb and Z1-Z3"; `ECI` and `ISA` were checked by the author against the original publication, which was not accessible here.
- **Probable cause:** sorted by English name, Glutamic acid comes before Glutamine; sorted by three-letter code, GLN comes before GLU. For all other residues the two orders agree, also for Asparagine/ASN and Aspartic acid/ASP. Columns copied from sources in name order into a table in code order would show exactly this error. This is an explanation, not evidence.
- **Type:** data error in the paper (SM-4), the help and the engine. **Values affected:** `IP`, `Pa`, `Pb`, `Z1`, `Z2`, `Z3`, `ECI`, possibly `Pt`: every descriptor of these properties for a protein that contains GLN or GLU, unless the two cancel. `ECI` is also the charge of `DGel` (D045) and of the electrostatic term of `DGpack` (D049), so these energies are affected too.
- **Size, from engine runs** (built-in values against the same properties with the two rows exchanged back, supplied as custom properties; `[F]`):
  - Of 96 descriptors (`IP`, `Pa`, `Pb`, `Z1` x `NO`, `ES` x `PRT`, `NCR`, `UCR`, `AHR` x `Ar`, `V`, `MX`) for two proteins, 148 of 192 values change.
  - Equal numbers of GLN and GLU hide the error only in whole-protein values without a modifier: ubiquitin (6 GLN, 6 GLU) has the right `IP_NO_PRT_Ar`, but wrong group and `ES` values.
  - The negatively charged group `NCR` (ASP, GLU) is hit hardest: its mean isoelectric point is 4.34 instead of 3.02 for ubiquitin, its maximum is 5.65 (the GLN value) instead of 3.22 for every protein, its variance is about 40 times too large, and with `ES` its mean even changes sign (2.26 instead of -0.74). `UCR` (with GLN) is hit in the opposite direction: `Z1_NO_UCR_Ar` 2.18 instead of 1.81 for the 78-residue test protein.
  - Whole-protein means move little: `IP_NO_PRT_Ar` -0.06 for the 78-residue test protein.
- **Workaround today:** supply the corrected columns as custom properties (`pdc_run(properties = ...)`), which the engine treats like built-in ones; the test above does exactly this.
- **R engine:** the two rows exchanged back in `IP`, `Pa`, `Pb`, `Z1`-`Z3` and `ECI` (`R/core-data.R`, generated by `data-raw/residue-tables.R`); `ISA` as in 4.0. `Pt` is replaced by the closest Levitt scale, AAindex LEVM780103 (author decision, 2026-12-22): 13 of 20 values change, GLN 1.00 → 0.98 and GLU 0.97 → 0.99 among them, the other 11 by 0.01-0.02. `DGel` uses the corrected `ECI`: `DGel_NO_PRT_N1` of 1UBQ is -522.588 instead of -522.979. `[E]`, `[Q]` (with the JAR's `ECI` or `Pt` column as a custom property, the R engine gives the JAR's values; with its own it does not), `[S]` (with the JAR's column, the `DGel` rules give the JAR's values).
- **Resolution:** exchange the two rows in `IndexTools`, SM-4 and the help for `IP`, `Pa`, `Pb`, `Z1`-`Z3` and `ECI`; for `Pt` the R engine uses LEVM780103 (decided), the JAR keeps its column. Published models that use these properties would have to be recalculated and retrained; descriptors under the old values can only be reproduced with the old table.

### D024 - Geometric mean of negative values
- **Source:** SI Table SM-7: the Nth root of the product; undefined for a negative product and even N.
- **Engine:** the Nth root of the absolute product with the sign of the product: -1.98 for -3, -1, 0, 2, 5, -2 with the zero skipped but counted (N = 6). Observed in one probe, not pinned by a test.
- **Type:** ambiguous source. **Impact:** `G` of signed indices.
- **Decision (2026-12-22, revised the same day):** a sign is kept, since with the absolute value alone all information on the signs would be lost, but it is the sign of the majority of the non-zero values, not of the product: `G` is negative when more of the non-zero values are negative than positive, positive otherwise (also for a tie). Its magnitude is the geometric mean of the absolute values, as in 4.0. (The first decision of the round kept the sign of the product.) Documented in `docs/tables/sm07-means.Rmd`, with a note on the legacy engine.
- **R engine:** applied correction, without a switch. Same magnitude as the JAR; the sign differs where the parity of the number of negative values and the majority disagree: -3, -3, 2 gives -(18)^(1/3) (JAR positive), -3, 2, 2 gives 12^(1/3) (JAR negative), -3, 2 gives sqrt(6) (tie; JAR negative). Over a residue-type group of an index negative for that residue, `G` is now constant in sign. 523 of the 172,152 values of `benchmarks/parity-r-engine.R`. `[E]`, `[Q]` (every differing `G` has the JAR's magnitude)

### D026 - `-9999` is both a number and the code for undefined
- **Source:** help *User properties* gives no restriction on residue values; help *Basic environment* mentions -9999 only as the output for a missing mean.
- **Engine:** a residue whose custom property value is -9999 is left out of the sums but still counted in the mean: `AC` with A = 1 and C = -9999 gives `N1` = 1.000 and `Ar` = 0.500. In the other direction, a calculated result of exactly -9999 (three residues of -3333, `N1`) is printed as `-9999`, like an undefined value, although other large numbers get decimals and separators (`-3,333.000`). `[R]`
- **Type:** undocumented. **Impact:** wrong values without a message for such custom properties; built-in properties are not affected by the first part.
- **Resolution:** document it, or use a separate code such as `NaN`. The package refuses -9999 as a property value and documents the ambiguity of results.

### D028 - `GR` keeps x when the neighbours sum to exactly 1
- **Source:** SI Table SM-10: x_i (x_{i-k} + x_{i+k}) / (k N).
- **Engine:** the engine decides whether a residue had a neighbour at distance k by comparing the product with the unmodified value. When the neighbours sum to exactly 1 the product equals x_i, and the residue is treated as having no neighbour: x_i is kept, undivided. `Pt` of KPAVNQIIQPVV, position 11 (neighbours 0.47 + 0.53 = 1): `GR2` gives 0.47 instead of 0.47/24. `AC` is not affected because there the result is the same either way. `[E]`
- **Type:** implementation bug. **Impact:** rare, but frequent for indices with values such as 0, 0.5, 1.
- **R engine (modifier rule, 2026-12-22):** the residue has neighbours, so the operator is applied: x_i (x_{i-k} + x_{i+k}) / (k N). Applied correction. `[E]`, `[Q]` (differences from the JAR only where its neighbours sum to exactly 1).

### D029 - `IB` next to zero values
- **Source:** SI Table SM-10 defines S_i as the sum of x over residue i and its neighbours and divides by (S_i S_j)^(1/2); it says nothing about S = 0.
- **Engine:** absolute values are summed. A pair with S = 0 contributes as if S were 1, but residues whose own S is 0 get 0 instead, except one residue beside each block of nonzero values, on the side toward the centre of the protein. Example (custom index A = 0, R = 3, divided by 3.5): `RAAAAAAA` gives 1/3, 1/3 + 1/sqrt(3), 1/sqrt(3) + 1, 0, 0, 0, 0, 0; `AARAAAAA` gives 0, 1/sqrt(3) + 1/3, 2/3, 1/3 + 1/sqrt(3), 1/sqrt(3) + 1, 0, 0, 0. An all-zero protein gives 0. `[E]`
- **Type:** undocumented. **Cause (source `[D]`):** the zero test and the formula use different windows; see "Causes in the source code".
- **R engine:** reproduces the first example and gives 1/sqrt(3) to the first residue of the second; in `[Q]` about 0.1% of the cells differ, all `Gw(U)` with `IB` (`Gw(U)` is 0 for residues without water molecules).
- **R engine (modifier rule, 2026-12-22):** where a sum S in the residue's formula is 0 the formula cannot be applied, and the residue keeps its unmodified value. That value is 0, because each such S contains x_i. So only residues whose sums are all non-zero get a formula value: `RAAAAAAA` gives 3.5 (1/3, 0, 0, ...), `AARAAAAA` 3.5 (0, 0, 2/3, 0, ...). The JAR's values for the zero residues beside a non-zero block (S = 0 counted as 1) are not reproduced. `[E]`
- **Decision (2026-12-22):** confirmed by the author: zero sums are an edge case of the modifier rule. Documented in `docs/tables/sm10-modifiers.Rmd`.

### D030 - Custom range ending after the last residue
- **Source:** help *User groups* describes ranges of positions; the case of a protein shorter than the range is not described.
- **Engine:** a range whose end lies after the last residue is ignored completely, wherever it is in the group; a range that starts inside the protein and ends at its last residue is used. On a 20-residue protein, `18 0 25 0` gives an empty group (-9999), `19 0 20 0` gives two residues, and `3 0 4 0` plus `18 0 25 0` gives only positions 3-4. `[Q]`
- **Type:** undocumented. **Impact:** custom groups on proteins of different lengths.
- **Decision (2026-12-22):** the range keeps its residues up to the end of the protein. Documented in `docs/tables/sm11-groups.Rmd`, with a note on the legacy engine.
- **R engine:** applied correction, without a switch (previously the open correction `D030`). A range that starts after the end contributes nothing. `[E]`; `[Q]` (on a 9-residue protein with the range 8-15, the JAR's values equal the R engine's without that range).

## Entries about labels, options and failures

### D009 - Failures end with exit status 0 and a success message
- **Source:** help *CommandLine* and the Tutorial describe no failure behavior.
- **Engine:** every failure tested (missing input, invalid residue, undefined descriptor, missing resource) exits 0 and prints "Calculations for these configurations concluded correctly". An invalid residue removes that protein and all later ones; duplicate identifiers repeat the first record's numbers; `MI-5` never terminates. `[C]`, `[P]`
- **Type:** implementation bug. **Resolution:** return a nonzero status and stop.

### D010 - A silently dropped tag mislabels later information-content columns
- **Source:** not documented.
- **Engine:** after `Mw_NO_ALA_SI5` (dropped), the request `Mw_NO_PRT_MI7` returns a column labelled `Mw_NO_PRT_MI5`. The *value* is that of `MI7`; only the label is wrong. After other dropped tags the label is `MI50`. No message is printed. `[F]`
- **Type:** implementation bug. **Impact:** a user, or a script that matches labels, reads a value under the wrong name.

### D011 - Labels of the arithmetic and harmonic means
- **Source:** SI Table SM-7 (p. 11): `M` = arithmetic, `A` = harmonic. Help and Tutorial list `Ar` and `M`.
- **Engine:** `Ar` = arithmetic, `M` = harmonic. `[P]`, `[F]`
- **Type:** documentation error in the SI. **Impact:** `M` columns interpreted from the SI are misread.
- **Decision (2026-12-22):** the documentation uses the code's labels, `Ar` arithmetic and `M` harmonic (`docs/tables/sm07-means.Rmd`). Both engines unchanged.

### D012 - `parameter.cfg` is positional
- **Source:** the file looks like key=value; the format is not described.
- **Engine:** key names are ignored. An extra line shifts every later value without a message; a missing file or line changes the output precision to raw doubles. `[P]`, `[C]`
- **Type:** undocumented behavior. **Resolution:** read by key, or document the format.

### D013 - `Vm`, `Anp` and `At` are documented but undefined
- **Source:** SI Table SM-4 (`Vm`, `At`), help *Projects* and Tutorial p. 23 (all three).
- **Engine:** reported as not defined and absent from the JAR's index list. `[X]`, `[C]`
- **Type:** documentation error or omission in v4.0. **Impact:** older projects lose these columns; see also D008.
- **Decision (2026-12-22):** `Vm` and `At` are dropped entirely: the R engine does not define them and its documentation (`docs/tables/sm04-residue-properties.Rmd`) omits them, with a one-line note. The JAR wrapper keeps cataloguing them as unavailable in the legacy engine, so that a request gets a specific error. `Anp` is not affected by this decision.

### D014 - Project and command-line options
- `datasetType`: help and Tutorial say `true` = PDB, `false` = FASTA. Both read FASTA in the tests; only `pdb` switches. `[C]` (*suspected*: PDB input is untested.)
- `outputOrder=false`: help *Output Order* shows `group_index_operator`; the engine writes `GROUP_INDEX_NO__INV` with a double underscore, which its own IDL reader rejects. `[C]` (*confirmed*)
- `-v 1`: help and Tutorial p. 28 say that it adds the project name to the labels; no effect was observed. `[C]` (*confirmed*)

### D019 - Other formula errors in the sources
- Help images for variance and standard deviation divide by n; SI Table SM-8 and the engine use n - 1. `[F]` With n, the published `S` and `K` would no longer be the standard statistics G1 and G2 (D016, D017).
- SI Table SM-8 prints the square of `DE` outside the sum of deviations; taken literally it is always 0.
- Help calls `N2` and `N3` "the square" and "the cube" of the elements; they are roots of sums.

### D020 - Percentile rounding
- **Source:** SI Table SM-8: position [N/4 + 1/2] and so on; the meaning of the brackets is not given.
- **Engine:** the position is rounded half up, without interpolation. For six values the median is the fourth smallest value, not the mean of the two central values. `[F]`
- **Type:** ambiguous source. **Resolution:** document it.

### D021 - `t_cont` and `s_cont`
- **Source:** help *Projects* and Tutorial p. 22: `t_cont` is the sequence separation and `s_cont` the spatial cutoff. Help *wCO* states the reverse.
- **Engine:** untested; needs PDB input (C07).

### D031 - TAE section of projects is `cdk:`, not `cdk indices:`
- **Source:** help *Projects*: TAE indices are listed in a section `cdk indices:`.
- **Engine:** a `cdk indices:` section, and TAE names under `indices:`, are ignored without a message; a `cdk:` section works. In the output TAE columns follow the other indices and precede custom properties, whatever the order of the sections. `[Q]` (test-core-project.R writes `cdk:` and the JAR reproduces the predicted columns)
- **Type:** documentation error. **Resolution:** correct the help page.
- **R engine:** reads both headers and TAE names anywhere among the indices; `pdc_project_write()` writes `cdk:`.

### D032 - Chains other than `A` counted twice
- **Source:** nothing suggests that the chain identifier matters for a one-chain structure.
- **Engine:** for a PDB file whose chain identifier is not `A` (and not blank), every residue appears twice in `PRT`, in the residue-type and in the property groups: the same 1UBQ coordinates relabelled as chain `B` give a count of 152 instead of 76, `A_NO_PRT_N1` 10448.32 instead of 5224.16, the same `Ar`, and `Mw_NO_PRT_K` 10781.85 instead of 2806.10. The secondary-structure groups are not affected. Four of the 16 example structures shipped with ProtDCal 4.0 are concerned (1DIV_c, 1LMB_red, 1rlq_C, 2CI2). (R engine probes, 2026-12-21.)
- **Type:** implementation bug. **Impact:** sums, norms and most invariants of those structures; values of different structures are not comparable.
- **4.5 residue table `[A]`:** such structures list every residue twice (2CI2: 130 rows for 65 residues), and the residue values of pairwise indices (`DGel`, `DGLJ`, `wNc`, `wCO`, `wLCO`, `wCTP`, `wR2`, `HBd`, `W(F)`) count both copies of each partner, so they differ from the single chain for 0-55 % of the residues; residue-local values (`Mw`, `HP`, `Psi`, `lnFD`, `DGtor`, `wFLC`, `wNLC`) are the same in both copies.
- **R engine:** counts each residue once, whatever the chain (D032 applied).
- **Decision (2026-12-22):** the R engine keeps its correction; documented in `docs/tables/sm11-groups.Rmd`, with a note on the legacy engine.

### D033 - Blank chain identifiers lose the secondary structure
- **Source:** blank chain identifiers are valid PDB; nothing restricts them.
- **Engine:** with a blank chain identifier every HELIX, SHEET and TURN record is reported as "not valid for the range", so `HEX`, `SHT` and `TRN` are empty (-9999) and `RCL` holds every residue. 1UBQ with its chain blanked: `HEX`, `SHT`, `TRN` -9999, `RCL` 76 residues. Three of the 16 example structures are concerned (1FNF_10, 1FNF_9, 1RFA).
- **Type:** implementation bug. **R engine:** reads the records (D033 applied).
- **Decision (2026-12-22):** the R engine keeps its correction; documented in `docs/tables/sm11-groups.Rmd`, with a note on the legacy engine.

### D034 - Residues counted once per secondary-structure record
- **Source:** help *Topographic groups*: `SHT` holds "all residues in beta sheet conformation", and so on.
- **Engine:** a group is the concatenation of the ranges of its records, so a strand listed in two sheets (closing strands of barrels) and overlapping turns count twice: 1UBQ has 36 `TRN` members for 19 residues, 1CSP 51 `SHT` members for 33 residues. A record whose first or last residue does not exist is skipped with an `ERROR`. A digit chain identifier is read as part of the residue number in HELIX records (1LMB_red: "not valid for the range 49 - 423").
- **Type:** implementation bug (multiple counting); undocumented record handling. **R engine:** counts each residue once (D034 applied); like the JAR it skips a record whose first or last residue is not in the structure, and it reads a digit chain identifier as a chain.
- **Decision (2026-12-22):** the R engine keeps its correction; documented in `docs/tables/sm11-groups.Rmd`, with a note on the legacy engine.

### D035 - Torsion-angle classes and their weights
- **Source:** help *Torsion angles*: helix phi -87 to -27, psi -77 to -17; sheet phi -159 to -99, psi 94 to 154; irregular phi below -159 or over -27, psi 15 to 94 or below -77. Each class index is delta_i * w_i.
- **Engine:** the irregular class is every angle that is neither helix nor sheet, including the gaps the help leaves (phi -99 to -87; psi -17 to 15 and above 154). The residue without the angle (first residue for phi, last for psi; value 0) is in no class. The weight is the product over the two residues that define the angle: w_{i-1} w_i for phi, w_i w_{i+1} for psi. 1BNI: `wPsiS(Mw)` 519,418 and `wPhiH(HP)` -45.27 are reproduced exactly by these rules. `[S]` = test-r-structure.R
- **SI:** Table SM-3 gives the same classes as the engine: irregular phi in [-180, -159), (-99, -87), (-27, 180], irregular psi in [-180, -77), (-17, 94), (154, 180]. Only the help pages leave the gaps. The help's formula images weight residue i alone (delta_i * omega_i).
- **Source code `[D]`:** `wPhiH` ... `wPsiI` as described; see "Causes in the source code". A residue with a missing backbone atom has no angle: removing N of residue 10 and C of residue 30 from 1UBQ gives the same class counts in both engines (phi 29, 27, 16; psi 16, 33, 23: three residues per angle in no class). `[E]` (test-r-structure.R)
- **Type:** documentation differs from the engine (help pages). **Decision (2026-12-23):** the engine's definitions are intended. **R engine:** follows 4.0, without a switch; documented in `docs/tables/sm03-topographic.Rmd`, with a note on the help pages.

### D036 - `wCO` without sequence separation; project runs give no values
- **Source:** help *wCO*: the image formula is w_ij delta_ij summed over j, divided by N times the number of contacts; the text and the original definition (Plaxco 1998) weight each contact with its sequence separation.
- **Engine:** IDL runs follow the image: per residue, the sum of w_ij over the contacts of i divided by N times the number of ordered contact pairs (2 Nc). `wCO(None)_NO_PRT_N1` is therefore 1/N for every protein (1/76 for 1UBQ), and only `wCO(TopDist)`, which supplies |i - j| as the weight, is Plaxco's contact order (0.3273789 for 1UBQ; 0.3780199 with residues 30-34 removed). Project runs give no values: every residue is -9999 in the residue table, `N1` and `Ar` print 0, the other invariants -9999, for every weight. `[S]`, rechecked 2026-12-23 `[E]`
- **Rechecked for parsing errors (2026-12-23, author's question):** the project files are read correctly (the JAR writes the columns `wCO(None)`, `wCO(Mw)`, `wCO(TopDist)`, and `wNc(None)` in the same project is correct); the IDL value 1/N follows from the formula, not from parsing.
- **Source code `[D]`:** `IndexTools.CO` and `denominador` as described. Project runs: `ConfigIndices` creates the index with `new wCO()`, without the `cdk` and `parameters` every other contact index receives, and the project worker never sets them; `parameters.getS_cont()` then throws inside `denominador`, which returns the missing value for every residue. The IDL worker sets the parameters of each tag (`WorkerSpecific`), so IDL runs work.
- **Type:** implementation bug (project runs); the formula is the help's image, with the separation supplied by the weight `TopDist`. **Decision (2026-12-23, revised the same day):** to stay close to the JAR, `wCO` keeps the IDL formula, wCO_i = sum_j delta_ij w_ij / (2 N Nc) (sum over residues: sum_{i<j} w_ij / (N Nc)); the topological distance enters only as the weight `TopDist`, so `wCO(TopDist)` is Plaxco's contact order. w_ij is the product of a residue property of the two residues, 1 for `None`, d_ij for `TopDist`. A first version of the decision built d_ij into the formula; it was withdrawn. **R engine:** the IDL values, in tags and in projects (D036 applied to project runs only). Documented in `docs/tables/sm03-topographic.Rmd`.

### D037 - Weights and modifiers of 3D indices
- **Source:** help pages of the contact indices: the weight is the product of any property-based index of the two residues, or 1.
- **Engine:** the accepted weights are `Mw`, `HP`, `IP`, `ECI`, `L1-9`, `Z1`-`Z3`, `ISA`, `Xi`, `DHf`, `Ap`, `NumAtoms`, `TopDist`, `Psi`, `Phi`, `None`; `Pa`, `Pb`, `Pt`, TAE and custom properties are refused ("The weight ... is not defined in this ProtDCal version"). The weight `Ap` is not the property `Ap`: `wNc(Ap)` of 1UBQ is 158,744,715 for 151 contacts. A contact-type index with a modifier (`wNc(None)_AC2_PRT_N1`) throws `NullPointerException` and the protein is lost; per-residue 3D indices (`A`, `HBd`, `Phi`, `DGel`) accept modifiers. In IDL runs, `INT`/`SUP` fail ("Error creating the groups", empty row) unless a tag with an area index or a secondary-structure group precedes them; `INT5` is relabelled `INT5.0`.
- **Type:** undocumented restrictions and implementation bugs. **R engine:** accepts every property as weight and every modifier on every index (no 4.0 counterpart); the meaning of `Ap`, `NumAtoms` and `TopDist` as weights is being established (R08).

### D038 - Accessible areas too large: the neighbour list drops the first atom of every grid box
- **Source:** help *A*: solvent accessible surface area of each residue; no algorithm, radii or probe given.
- **Engine (black box, before R13):** on atoms 50 A apart (each fully exposed) the area is exactly 4 pi (r + 1.4)^2 with r = 1.9 for carbon, 1.7 for N and for the carbonyl-type carbons (backbone `C`, `ARG CZ`, `ASN CG`, `ASP CG`, `GLN CD`, `GLU CD`), 1.8 for S and `TYR CZ`, 1.4 for O, plus one hydrogen of radius 1.2 per residue (placed, as the source later showed, by template superposition: D056; the C=O construction was the black-box fit). In folded proteins the totals are larger than a numerical surface (icosahedral tessellation, 642 points) with the same atoms: 1UBQ 5224.2 against 4795, 1CSP 4714.9 against 4398, 1SHG 4286.9 against 3883, 1N88 6847.2 against 6356. The excess is concentrated in exposed residues; no tested variant (hydrogen position, burial radius, neighbour cut-off, exclusions within a residue or between neighbours, tessellation level) reproduces it. `[S]`
- **Per residue (4.5 residue table, `[A]`):** of 404 residues of 1UBQ, 1CSP, 1SHG, 1N88 and 1BNI_A, 76 have exactly the area of the numerical surface, 291 are larger in the JAR (median excess 5 %, 90th percentile 32 %, maximum +173 %; 1UBQ ALA46 131.0 against 69.7 Å², GLU24 171.8 against 114.7) and 35 are smaller by at most 1.6 Å². The excess is therefore not a scale factor: some atoms of some residues are buried less, as if a few neighbouring atoms did not occlude them. On 1UBQ, none of these variants reproduces the residue areas: neighbour cell lists of 2.8-4.0 A from the origin or from the minimum, floor or truncation (as a too-small neighbour search in CDK's `NumericalSurface` would do); six placements of the amide hydrogen (own, previous or next carbonyl, unit or full vector, bisector, none); occluders limited to residues whose C-alpha atoms or centroids are within 6-12 A; occluders without the residues i − 1, i + 1 or both (both gives 129.6 for ALA46 but doubles the total). Indices that use only the residue values of other indices, not the areas, agree per residue (`W(F)`, `Gw(F)`, `wSp` except three residues near the threshold).
- **Cause (source `[D]`, R13):** `io.utils.Surface` is a numerical surface in the manner of CDK: 3,840 test points per atom (the vertices of the 1,280 triangles of `Tessellate("ico", 4)`, each once per triangle), probe 1.4 A, area = 4 pi (r + 1.4)^2 times the fraction of exposed points. Neighbours come from `io.utils.NeighborList`, a grid of boxes 2 (r_max + 2.8) = 9.4 A wide keyed by floor(x / 9.4) from the origin. Its constructor creates the list of a box when the first atom falls into it, but does not add that atom (`boxes.put(key, new ArrayList())`); later atoms are added. The first atom of every box, in file order (heavy atoms, then the added hydrogens), is therefore nobody's neighbour and buries nothing. The amide hydrogens are those of D056.
- **Confirmed** by recomputing the JAR's algorithm in R (benchmarks/jar-source-repro.R): every residue area of 1UBQ, 1CSP, 1SHG, 1N88, 1BNI_A and 2CI2 (469 residues) equals the 4.5 residue table to within 6e-13 A^2. With the box defect corrected, 12-51 residues per structure keep their value and the totals fall by 6.6-10.4 % (1UBQ 5224.16 to 4772.52, 1CSP 4714.88 to 4405.45, 1SHG 4286.95 to 3883.37, 1N88 6847.24 to 6352.19, 1BNI_A 6141.51 to 5760.41, 2CI2 4847.36 to 4499.25); single residues lose up to 120 A^2. Where the defect hits depends on where the box edges fall, i.e. on the absolute coordinates, so moving a structure changes its areas: 1UBQ shifted by 5 A along each axis gives `A_NO_PRT_N1` 5269.889 instead of 5224.161 in the JAR, exactly the value of the recomputation (shift 3 A: 5229.91); the corrected algorithm gives 4772.52 in every position.
- **Type:** implementation bug. **Impact:** every index built on atom or residue areas: `A`, `DA`, `DAnp`, `INT`, `SUP`, `wSp`, `W(F)`, `Gw(F)`, `DGw`, `wDHBd` (atom burial, D048), and the functions `DGwat`, `DGfold`, `DGscr`, `ln(kf)` (D049).
- **R engine:** uses a correct neighbour search, i.e. D038 corrected; it still places the amide hydrogen differently from the JAR (D056), which is why its totals differ from the corrected JAR values by about 0.5 % (1UBQ 4795 against 4772.52). Adopting the JAR's hydrogen placement would make the R engine equal to 4.5 with D038 corrected (follow-up, not done in R13).
- **Decision (2026-12-23):** a bug: leaving neighbouring atoms out of the burial is not justified. **R engine:** every neighbour buries (D038 applied, always).

### D039 - Sign of `DA` and `DAnp`; hydrogens in the non-polar area
- **Source:** help *DA*: "the difference between the parametric area of a residue in a fully exposed protein state and the area of this residue in a folded state", i.e. A(U) − A(F); *DAnp*: the same for the non-polar area, "area of all atoms but nitrogen and oxygen".
- **Engine:** `DA` = A(F) − A(U) and `DAnp` = Anp(F) − Anp(U): negative for buried residues, positive for isolated ones. A(U) is the table of 20 residue areas (`pdc_area_unfolded`, exact for G, A, S, C, K). The added amide hydrogen counts as polar: with the hydrogen among the non-polar atoms, the polar area implied by the JAR's `DA` − `DAnp` of 1CSP would be negative. The non-polar unfolded areas, derived from isolated residues, are in `pdc_area_unfolded_np`. `[S]`
- **Type:** documentation differs (sign; definition of non-polar).
- **Decision (2026-12-23):** the unfolded state is the state of maximum exposure, so the folded minus the unfolded area can never be positive, for the total area and for its non-polar and polar parts: the engine's sign is intended. Non-polar atoms are C and S; the amide hydrogen is polar. **R engine:** follows, without a switch (the switch `D039` is removed). The legacy table of unfolded areas does not ensure the sign: D066.

### D040 - `SUP<p>` holds the internal residues
- **Source:** help *Topographic groups*: `INT` "all internal residues", `SUP` "all superficial residues"; parameter `area` "cutoff of surface area percent".
- **Engine:** `INT<p>` holds the residues whose area is below p % of their unfolded area (1UBQ: 15 residues at 5 %, 24 at 25 %, 45 at 50 %, 61 at 75 %). `SUP<p>`, run alone, gives the same counts. `wSp(None)` counts the residues at or above `area` % (61 for 1UBQ), the complement of `INT`. `[S]`
- **Refined (2026-12-23):** IDL runs only. When no residue is internal both groups hold the superficial residues: `INT0.0` of 1UBQ gives 76. Project runs are correct (`area` 5: `INT` 15, `SUP` 61; 25: 24, 52; 95: 65, 11; 0: `INT` -9999, `SUP` 76). The bound is superficial (area >= p %). `[E]` (test-r-surface.R, JAR gated)
- **Type:** implementation bug. **R engine:** `SUP<p>` = the residues with area at least p % of the unfolded area, consistent with `wSp`; `INT<p>` the others (D040 applied). Until 2026-12-23 the R engine put the bound in `INT` (area > p % for `SUP`); it now follows the JAR's rule.
- **Decision (2026-12-23):** the R engine keeps the correction; documented in `docs/tables/sm11-groups.Rmd`, with a note on the legacy engine.

### D041 - Several `INT`/`SUP` tags in one IDL run share one group
- **Engine:** an IDL with `one_NO_SUP5.0_N1`, `one_NO_SUP25.0_N1`, ... `one_NO_INT95.0_N1` gives one and the same value in every column (65 for 1UBQ, a count that none of the tags gives alone). Each tag alone gives the counts in D040. `[S]`
- **Refined (2026-12-23):** `INT5.0`, `SUP5.0`, `INT25.0`, `SUP25.0` in one IDL file give 24 in all four columns (the internal residues at 25 %, D040); `INT25.0` with `INT5.0` gives 15 twice; `SUP25.0` with `INT5.0` gives 24 and 15 (different group names). A project has one threshold and is not affected. `[E]` (test-r-surface.R, JAR gated)
- **Type:** implementation bug (the threshold is cut from the group name; see "Causes in the source code"). **R engine:** each tag is computed on its own (D041 applied); runs with several thresholds therefore differ from 4.0.
- **Decision (2026-12-23):** the R engine keeps the correction; documented in `docs/tables/sm11-groups.Rmd`, with a note on the legacy engine.

### D042 - `kw` of `DGw` is 0.295857, not 0.459179
- **Source:** help *Table of parameters of thermodynamics indices*: kw = 0.459179 for the index `DGw`.
- **Engine:** `DGw` / (`Gw(F)` − `Gw(U)`) = 0.295857 to 15 digits for the `N1` of 1UBQ, 1CSP and 1SHG; DGw_i = 0.295857 (Gw(F)_i − Gw(U)_i) reproduces every invariant. `[S]`
- **Type:** documentation differs (either value may be the intended one). **R engine:** 0.295857 until 2026-12-23; kw is a fitted constant, 1 since D067.

### D043 - `W(F)` and `Gw(F)` are 0 for internal residues
- **Source:** help *W(F)*: W(F)_i = Σ_j δ^ng_ij δ^s_j N^w_j, with δ^ng_ij = 1 if residue j lies within 9.4 A of residue i and δ^s_j = 1 if j is superficial, "its accessible surface area is different than cero".
- **Engine:** the distance is between C-alpha atoms, at most 9.4 A (between 9.3 and 9.5 A in the synthetic tests; the source compares with the literal 9.4 and ignores `dHSG`, D061), the residue itself included; "superficial" means an area above `area` % of the unfolded area (the complement of `INT`), and the factor applies to i as well: an internal residue gets W(F) = 0 and Gw(F) = 0. These rules reproduce `W(F)` (`N1`, `N2`, `MX`, `MN`, `V`) of 1UBQ, 1CSP and 1SHG exactly; synthetic two-residue structures fix the distance and the atom. `[S]`
- **Corrected 2026-12-23:** the threshold is not `area`: it is a fixed 5 % (`ResidueUtility.Superficial`: area truncated to two decimals, above 0.05 times the unfolded area). The tests above ran at the default `area` 5. With `area` 25 or 75, the JAR's `W(F)` of 1UBQ stays 1479 while `wSp` and `INT`/`SUP` change. The distance is fixed too (D061). `[E]` (test-r-surface.R)
- **Type:** undocumented (δ^s_i, the atom); documentation differs (the threshold: help "area different than zero", engine 5 %). **R engine:** the 4.0 rules, including the fixed 5 % since 2026-12-23 (it used `percent_area` before, which agreed with 4.0 only at the default).
- **Decision (2026-12-23):** the fixed 5 % threshold is intended (not `area`, not "area other than zero"), with the gate on residue i as in the engine. **R engine:** follows 4.0, without a switch; documented in `docs/tables/sm01-thermodynamic.Rmd`, with a note on the help.

### D044 - `Gc(F)` is not calculated
- **Source:** help *Gc(F)*: Gc(F)_i = RT (N − 1) p_i ln p_i with the random-walk probability p_i of the C-alpha of residue i around the N-terminal one; 0 for the first residue.
- **Engine:** a project refuses the index ("the index Gc(F) is not defined in this ProtDCal version"); in IDL every invariant on every non-empty group is printed as 0.0 with "Error-> Gc(F) PRT N1" in the log. `[S]`
- **Source code `[D]`:** the help's formula exists as `FunctionsTools.DGc_formula` (RT = 2.4788191, N - 1, the probability of `IndexTools.ResProb` with 3.8 A per residue) but no index calls it. The catalog (`cfg/indices.cfg`) lists the first 3D index as `DGc(F)`, implemented by `thermodynamic.DGcf` as -5.15456 times the effective length change of each residue: the residue form of `DGconf` (D049), 0 for the first residue. The tag `DGc(F)_NO_PRT_N1` works in IDL (350.9746 for 1UBQ); `Gc(F)` names no index.
- **Type:** implementation gap (the documented index is not wired; the wired one has another name and formula). **R engine:** computes the help formula (D044 applied) (p ln p = 0 where p underflows).

### D045 - `DGel`: kel = 7.607573 and the radius of gyration
- **Source:** help *DGel*: ΔGel_i = −kel/(2 r̄²) Σ_j q_i q_j r_i r_j / r_ij, q the electronic charge index, r_i the distance of the C-alpha to the centre, r̄ "the averaged radius of the protein", pairs closer than 4 A left out; kel = 0.167777 in the table of parameters.
- **Engine:** q = `ECI` (with the GLN and GLU values exchanged, D018), the centre is the centroid of the C-alpha atoms, r̄² is the mean of r_i² (radius of gyration of the C-alpha atoms, not the mean radius) and kel = 7.607573 (45.343 times the table's value): with the engine's `ECI` column this reproduces every invariant of 1UBQ, 1CSP, 1SHG, 1N88 and 1BNI to 1e-14. `[S]`
- **Type:** documentation differs. **R engine:** the 4.0 rules with the corrected `ECI` (D018), so its `DGel` differs from 4.0 wherever GLN or GLU take part. kel is a fitted constant: 1 since D067.

### D046 - `DGLJ`: kLJ = 63.9809
- **Source:** help *DGLJ*: ΔGLJ_i = kLJ/2 Σ_{|j−i|>1} [(3.965/r_ij)^12 − (3.965/r_ij)^6], C-alpha distances, pairs beyond 10 A left out; kLJ = 23.043617.
- **Engine:** the same sum with kLJ = 63.9809 (2.7765 times the table's value) reproduces every invariant of five proteins to 1e-14. `[S]`
- **Type:** documentation differs. **R engine:** 63.9809 until 2026-12-23; kLJ is a fitted constant, 1 since D067.

### D047 - `lnFD` divides by N - 1 - x
- **Source:** help *lnFD*: lnFD_i = −Σ_{|j−i|>1} |j−i| / d_ij³ / (N − x), x = 1 for the terminal residues and 2 for the others.
- **Engine:** the denominator is N − 1 − x; d_ij is the C-alpha distance (the help calls it topological). Exact for five proteins. `[S]`
- **SI Table SM-3** defines x as 2 for the terminal residues and 3 for the others, so its N − x equals the engine's N − 1 − x: N − x is the number of residues j in the sum (all but i and its neighbours). Only the help page differs. (Found 2026-12-22.)
- **Type:** help page differs from the SI and the engine.
- **Decision (2026-12-22):** closed in favour of the engine and the SI. **R engine:** N − 1 − x, without a switch; the help page is superseded.

### D048 - `wDHBd`: the bond search stops at the first bond of either kind
- **Source:** help *wDHBd*: ΔHbd_i = ω_i (δ_N + δ_O), δ_X = 0.5 when the backbone atom X has no accessible area and no hydrogen bond.
- **Engine:** `wDHBd(None)` `N1` is 19.5, 20, 15.5 and 30.5 for 1UBQ, 1CSP, 1SHG and 1N88; the help's rule with the hydrogen bonds of `HBd` (exact) and a standard numerical surface gives 10, 12.5, 10.5 and 25.5, although the JAR's areas are larger overall (D038). No variant tried (area threshold, bonds of either kind) fits. `HBd` places the amide hydrogen 1 A from N, whereas the surface calculation places it at the full C=O vector (D038). `[S]`
- **Per residue (4.5 residue table, `[A]`):** 62-75 % of the residues of the five chain-A structures agree; the others differ by ±0.5 (95 residues +0.5 and 28 −0.5 in the JAR, one −1), i.e. by one backbone atom, in both directions, although the JAR's areas are mostly larger. The atom-level burial rule of `wDHBd` is therefore not the area of D038 either.
- **Cause (source `[D]`, R13):** `IndexTools.MissedHbond` loops over the residues of each chain and, for each, tests first whether the residue's N-H donates to that residue's O and then whether the residue's O accepts from that residue's N-H. At the first bond of either kind it leaves the loop of the whole chain (`continue block8` over the chains). A residue whose N-H bond is found first is never tested for a bond at its O, and the reverse; the untested atom then counts as missing if it is buried. Burial is per atom: area below 0.01 A^2 on the surface of D038. Hydrogen positions are those of D056; the bond test is H...O < 2.5 A and an N-H...O angle above 120 degrees from the law of cosines with N-H taken as 1 A (also `HBd`). Proline has no donor test (D064). The same routine with energies 2.929 (N) and 11.715 (O) instead of 0.5 is `DGMissedHbond_aa`, the terms of `DGHBd` (D049).
- **Confirmed** by recomputing it (benchmarks/jar-source-repro.R): `wDHBd(None)` of every residue of the six structures (469) and `HBd` of every residue of the five chain-A structures equal the 4.5 residue table (2CI2's `HBd` differs through D032). Without the early exit, 42-90 residues per structure would keep their value; the remaining ±0.5 differences of the R engine come from the areas (D038) and the hydrogen positions (D056).
- **Type:** implementation bug. **R engine:** the help's rule with its own areas and hydrogens; approximate.
- **Decision (2026-12-23):** a bug. **R engine:** searches every bond of the residue (D048 applied, always) and counts an atom as buried below 0.01 A^2 of accessible area, as the engine (it used exactly 0 before). The R engine's surface and hydrogens still differ (D038 corrected, D056).

### D049 - Project functions: constants and relations of 4.0
- **Source:** help pages *DGfold*, *DGwat*, *DGconf*, *DGcp*, *lnkf*, *DGscr*, *DGHBd* and the table of parameters (knp 0.074095, w1 0.089938, w2 0.283830, w3 10.21; DGHbd = Σ 9.21 δ_N + 19.05 δ_O; DGcp = ΣDGLJ + ΣDGel; DGscr = DGwat + DGcp + ΣDGtor + DGHbd; DGfold = w1 [ΣDGLJ + ΣDGel + ΣDGtor + DGHbd] + w2 [DGconf + knp Σ δ^{np+arm} ΔAnp + ΣDGw] + w3; ln kf = 6.76 ln(ΔGc + ΔGcp + ΣΔGtor) − 13.31 ln N − 416.92 ln ΣFD + 29.67).
- **Engine (16 example structures, projects; synthetic residues):**
  - `DGconf` = 5.15456 ΔN exactly, with ΔN as in the help (k_conf RT = 2.47815); doubled for doubled chains (D032).
  - `DGwat` = 0.078953 Σ δ^{np+arm} DAnp + ΣDGw: knp is 0.078953, not 0.074095 (exact on isolated residues); the non-polar and aromatic residues are G, A, C, V, L, I, M, P, F, Y, W, H.
  - `DGscr` = `DGwat` + `DGpack` exactly, without the torsion and hydrogen-bond terms of the help.
  - `DGfold` = `DGpack` − 0.080165 (`DGconf` + `DGwat`) exactly: the first bracket of the help is not visible separately, and the weight of the second is −0.080165, not w2 = 0.283830.
  - `DGpack` is not ΣDGLJ + ΣDGel of the indices: −17.91 for 1UBQ where that sum is −2001.3; no linear combination of the LJ and electrostatic sums (cut-offs, radius definitions, help constants), torsions and `DGHBd` fits within 1. With the help's own constants ΔGc + ΔGcp + ΣΔGtor would be negative and ln kf undefined, so 4.0 evidently uses another scale.
  - `ln(kf)` and `DGHBd` (298.737 for 1UBQ, not a combination of 9.21 and 19.05) could not be derived either.
  `[S]` (test-r-energy.R)
- **Formulas in the source `[D]`** (classes `indices.functions.*`, `FunctionsTools`; WF1-WF7 as in "Causes in the source code"; i, j residues, r_i the distance of the C-alpha of i from the centroid of the C-alpha atoms, <r^2> the mean of r_i^2, d_ij the C-alpha distance):
  - `DGconf` (class `DGconf`) = -5.15456 Σ ΔN_i (`DescriptorTools.EffectiveLengthChange`), as measured.
  - `DGwat` (`DGwat`) = WF2 Σ DGw_shell_i + WF1 Σ ΔAnp_i, the second sum over residues without water molecules plus TRP, TYR and HIS; ΔAnp_i = the folded area of the atoms whose name contains neither N nor O (hydrogens excluded) minus the unfolded non-polar area. WF1 = 0.078953 is the knp measured.
  - `DGHBd` (`DGHBond`) = Σ (2.929 δN_i + 11.715 δO_i), δ from the missed-bond test of D048: the energies are 0.7 and 2.8 kcal/mol expressed in kJ/mol; the help's 9.21 and 19.05 are not used (D065, decided). Recomputed from this rule, 1UBQ gives 298.737, the JAR's value.
  - `DGpack` (`DGcp`) = WF7 [WF4 Σ LJ + WF5 Σ EL / <r^2> + WF6 ΣDGtor + DGHBd], LJ = (3.965/d_ij)^12 - (3.965/d_ij)^6 over the pairs j ≥ i + 2 with d_ij ≤ 10 A, EL = -ECI_i ECI_j r_i^2 / d_ij over the pairs j > i with d_ij ≥ 4 A. Two defects, D057.
  - `DGfold` (`DGf`) = `DGpack` + WF3 (`DGconf` + `DGwat`), WF3 = -0.080165, as measured.
  - `DGscr` (`DGscore`) = WF7 WF6 ΣDGtor + [`DGwat` + WF7 (WF4 Σ LJ + WF5 Σ EL / <r^2> + `DGHBd`)] = `DGwat` + `DGpack`, as measured.
  - `ln(kf)` (`lnKF`) = 6.760049 ln(`DGconf` + DGcp_red) - 13.313397 ln N + 416.917875 (Σ lnFD_i) / N + 29.669854, with DGcp_red = 0.0015 Σ (A_i - A(U)_i) + 0.2417 Σ_i [-ECI_i r_i (Σ_j ECI_j) / n_i] / sqrt(<r^2>), the inner sum over the n_i residues j with d_ij ≤ 9 A and a separation above 2 (n_i at least 1). Against the help: the mean of the `lnFD` values replaces ln ΣFD, there is no torsion term, and the energy is a reduced contact model of its own; the logarithm is undefined when `DGconf` + DGcp_red ≤ 0.
- **Type:** documentation differs; the formulas are now known. **R engine:** `DGconf` and `DGwat` with the 4.0 constants (`DGwat` approximate through the areas, D038); `DGHBd` with the 4.0 energies (D065) and without proline nitrogens (D064); `DGpack`, `DGscr`, `DGfold` and `ln(kf)` as in the help (ln kf is then usually undefined). Author decision needed: the intended formulas and constants; with them the R engine can follow 4.0 (with D048 and D057 corrected) or the help.
- **Decision (2026-12-23):** `DGpack` is the full packing term of the engine, so `DGscr` and `DGfold` contain the unpaired hydrogen bonds and the torsions through it. In the engine (source above): `DGpack` = WF7 [ΣLJ + ΣEL + ΣDGtor + DGHBd] (each sum with its index constant; D057 for its defects), `DGscr` = `DGwat` + `DGpack`, `DGfold` = `DGpack` + WF3 (`DGconf` + `DGwat`). With D057 corrected, the bracket is the help's [ΣDGLJ + ΣDGel + ΣDGtor + DGHbd]. **R engine:** `DGpack` = ΣDGLJ + ΣDGel + ΣDGtor + `DGHBd`; `DGscr` = `DGwat` + `DGpack` (the help's formula); `DGfold` = w1 `DGpack` + w2 (`DGconf` + `DGwat`) + w3 with the help's w1, w2, w3 (the help's formula); `ln(kf)` keeps the help's ΔGc + ΔGcp + ΣΔGtor with ΔGcp = ΣDGLJ + ΣDGel. Still to agree: the scale of `DGpack` (engine WF7 = 0.010238, help none), the weights of `DGfold` (engine 1 and WF3 = -0.080165 without w3, help w1 = 0.089938, w2 = 0.283830, w3 = 10.21) and the model of `ln(kf)`. Documented in `docs/tables/sm05-functions.Rmd`.
- **Decision (2026-12-23, `ln(kf)`):** the same practice as for the other functions (D067): the fitted coefficients of `ln(kf)` no longer make sense for the R engine's terms, so the factors a1, a2, a3 are 1 and the intercept a4 is 0. The R engine keeps the help's model, ln kf = a1 ln(`DGconf` + ΔGcp + ΣDGtor) + a2 ln N + a3 ln ΣFD + a4 with ΔGcp = ΣDGLJ + ΣDGel; the engine's reduced contact model (above) is not used. 1UBQ: 14.03. With this, D049 has no open point: its formulas are decided and its constants follow D067.
- **The SI (2026-12-23).** Table SM-1 of the supporting information of the ProtDCal article (Ruiz-Blanco et al. 2015, Additional file 1) gives `DGf` = α1 (`DGwat` + `DGconf`) + α2 (`DGel` + `DGLJ` + `DGtor` + `DGHBd`) with α1 = −0.08016 and α2 = 0.01024, `DGscr` = `DGwat` + γ (`DGel` + `DGLJ` + `DGtor` + `DGHBd`) with γ = 0.01024, `DGHBd` with 2.929 and 11.715, kLJ = 63.981, kel = 7.608 and ktor = 1.219: the engine's WF3, WF7, WF4, WF5 and WF6 rounded, and no constant term. Its `DGwat` constants differ from the engine's: knp = 0.054262 and kp = 0.162562 (engine 0.078953 and 0.295857).
- **The help's w1, w2, w3 and the engine (comment, 2026-12-23).** The help's table of parameters (kLJ 23.043617, kel 0.167777, knp 0.074095, kw 0.459179, w1 0.089938, w2 0.283830, w3 10.21; ktor 1.219202 as the engine) is a different parameter set from the one in the engine and the SI, not a different notation for it:
  - the term constants differ by large factors (kLJ 2.78 times, kel 45.3 times, with another normalization of `DGel`, D045), so the weights were fitted to packing energies on another scale;
  - the weight of `DGconf` + `DGwat` has the opposite sign: +0.283830 in the help, −0.080165 in the engine and −0.08016 in the SI. In the help, as in a sum of free-energy terms, a less favourable `DGconf` + `DGwat` raises `DGfold`; in the engine and the SI it lowers it. The source and the SI agree, so the sign is not a slip of one of them; whether it was intended is for the author;
  - the ratio of the two weights is +3.16 in the help and −7.83 in the engine, so the two `DGfold` rank proteins differently, not only on another scale; the engine has no constant term (help w3 = 10.21 kJ/mol);
  - the help is not consistent on `DGscr`: its formula has no weight, its table lists w1 for `DGscr`; the engine and the SI weight the packing term by 0.010238 (0.01024).
  The R engine therefore combines the engine's term constants (kLJ, kel, ktor, knp, kw and the `DGHBd` energies, decided in D042, D045, D046, D065) with the help's weights, a combination that neither parameter set was fitted with: its `DGfold` and `DGscr` have no calibrated absolute value. The weights are in the constants file (`functions/dgfold_w1`, `dgfold_w2`, `dgfold_w3`, `dgscr_pack`): the engine's and the SI's functions are obtained by setting 0.010238, −0.080165, 0 and 0.010238, without changing the code. Refitting is not possible now (the data are not at hand). 1UBQ: `DGfold` −219.42 kJ/mol with the help's weights, −6.11 with the engine's. Superseded by D067: every fitted weight is now 1 and the constant term 0.

### D050 - `wCLQ` divides by the connected pairs only
- **Source:** help *wCLQ*: wCLQ_i = Σ_{j<l} δ_ij δ_il δ_jl ω_ij ω_il ω_jl / Σ_{j<l} δ_ij δ_il ω_ij ω_il (Micheletti's clustering coefficient, weighted).
- **Engine:** the denominator runs over the connected pairs only (δ_jl = 1). The unweighted index is therefore 1 for every residue with at least one triangle and 0 otherwise (1UBQ: 16 ones), and weights of mixed sign can make the denominator almost vanish (1SHG `wCLQ(HP)`: 4.6e17). Contacts as for `wNc`. This rule reproduces `N1`, `N2`, `MX`, `MN` of 1UBQ, 1CSP, 1SHG for `None`, `HP`, `Mw` exactly. `[S]` (test-r-contacts.R)
- **Type:** implementation bug. **R engine:** divides by all pairs as documented (D050 applied) (undefined, NA, when that sum is 0).

### D051 - Local contacts of `wFLC`, `wNLC` start at a separation of 2
- **Source:** help *wFLC*, *wNLC*: local contacts are |j − i| ≤ 4 with the spatial cut-off only; wFLC divides by all weighted contacts.
- **Engine:** local contacts are 2 ≤ |j − i| ≤ 4 within `s_cont` (the window does not follow `t_cont`); the denominator of `wFLC` is the weighted sum over |j − i| ≥ 2 within `s_cont`. Exact for three proteins, three weights and two parameter sets. `[S]`
- **Type:** documentation differs (the consecutive residue, always within 3.8 A, is left out). **R engine:** the 4.0 rule.

### D052 - `wRWCO` is not calculated
- **Source:** help *wRWCO*: wRWCO_i = Σ_j δ_ij ω_ij / N.
- **Engine:** for every weight and protein the sums (`N1`, `N2`, `N3`, `V`, `Ar`, `P2`, `DE`) are 0 and the order statistics (`MX`, `MN`, `I50`, `TI50`) −9999, as if every residue value were undefined and dropped. `[S]`
- **Cause (source `[D]`):** `wRWCO.execute` casts the strand's key set of monomer names to `ArrayList`; the `ClassCastException` is caught per residue and -9999 stored. The formula itself (`IndexTools.RWCO`, divided by N) is the help's.
- **Type:** implementation bug. **R engine:** computes the help formula (D052 applied).

### D053 - Weights `Ap`, `NumAtoms`, `Psi`, `Phi` undocumented
- **Source:** help pages of the contact indices: weights are residue properties or 1.
- **Engine:** besides properties, the JAR accepts `TopDist`, `Ap`, `NumAtoms`, `Psi` and `Phi` (D037). `TopDist` is the sequence separation |i − j| of the pair (exact for `wNc`, `wCO`, `wLCO`, `wCTP`, `wCLQ`, `wFLC`, `wNLC`); `wCO(TopDist)` is therefore Plaxco's contact order (compare D036). In `wR2`, `TopDist` acts as some per-residue weight that is neither i, i − 1 nor the distance to the middle of the chain. `Ap` behaves like a per-residue weight of about 1,000 (1UBQ `wNc(Ap)` 158,744,715 for 151 contacts), not the property `Ap` nor the area of the isolated residue; `NumAtoms` is close to, but not exactly, the number of atoms of each residue with hydrogens; `Psi` and `Phi` leave `wR2` unchanged and are neither products, sums nor differences of the angles in contact sums. `[S]`
- **Source code `[D]`:** explained by D059: for pair weights `NumAtoms` is the product of the two residues' atom counts (property table, with hydrogens), `Psi`/`Phi` a torsion angle of the pair and `Ap` a mixed product; for per-residue weights (`wR2`, `wDHBd`, `wSp`) the names are shifted, so `TopDist` is the polar unfolded area and `Psi`, `Phi` are 1.
- **Type:** undocumented. **R engine:** accepts `TopDist` for pair-weighted indices and refuses `Ap` (as a weight), `NumAtoms`, `Psi`, `Phi`; every residue property, TAE and custom property is accepted as a weight.

### D054 - 4.5 residue table: unmodified values, every column labelled `_NO`
- **Source:** help *Getting started* and *Output of the calculation*: `[name]_AA.txt` stores "all the descriptors for each residue of each protein"; its lines start with "PDB CN RES NUM" followed by "the indices that were calculated". The release notes of 4.5: the residue output "can now be obtained by executing ProtDCal from the command line interface".
- **Engine (4.5, command line):** the columns are the residue values of the indices **without their modifier**, each labelled `<index>_NO`: for `HP_AC2`, `HP_GR1`, `HP_KH3`, `HP_IB` and `HP_ES` the column is `HP_NO` and equals the unmodified values (22-residue sequence; the R engine's modified values differ). In IDL runs consecutive tags of the same index share one column and non-consecutive ones repeat it (`Mw_NO_PRT_N1`, `HP_NO_PRT_N1`, `Mw_AC2_PRT_N1` give `Mw_NO`, `HP_NO`, `Mw_NO`); projects give one column per index. FASTA residues are named with chain `A`. The banner and header end in `\n`, the rows in `\r\n`. NATIVE_CONTRACT.md section 13.
- **Type:** documentation differs: the residue values of modified descriptors are not in the file, and a label does not say which tag a column belongs to. Whether the GUI writes modified values could not be tested (the package runs the command line only).
- **Package:** the wrapper checks that the residue table is complete but does not return it.

### D055 - 4.5: `Gc(F)` in an IDL stops the residue table
- **Engine (4.5):** an IDL containing `Gc(F)` throws `NullPointerException` at `OutputWriterSpecific.printAALine` (line 337) for every protein: the residue table stops after its header, the log fills with stack traces, while the protein table is complete (with the 0.0 values of D044), the success banner is printed and the status is 0. 4.0 wrote no residue table and ran without the exception.
- **Type:** implementation bug, new in 4.5 (the residue writer has no value for an index that is not calculated, D044). **Package:** the wrapper refuses `Gc(F)` and would refuse the run (messages in the log, incomplete residue table).

### D056 - Amide hydrogens: template placement, prolines included, none when a backbone atom is missing
- **Source:** help *A* and *HBd* do not say how hydrogens are obtained.
- **Engine (source `[D]`, `io.utils.StructureRepair`):** when the structure has no amide hydrogens, one is added per residue by superposing a template (N, CA, C and H coordinates; the first residue with its own N, CA, C, the others with N, CA and the previous C) with CDK's `KabschAlignment`. The centring is mass-weighted by element symbol, and the reader gives CA the symbol `Ca`, so calcium's mass (39.96) weights the alpha carbon in both sets. The hydrogen gets radius 1.2 and counts as polar.
  - The proline test of the loop compares the monomer name (`PROA19`) with `PRO` and never matches: prolines get an amide hydrogen too. Inside the CD sphere, it adds no area and buries nothing (removing it leaves every area of 1UBQ unchanged), and `HBd`/`MissedHbond` skip proline donors; no numerical effect was found.
  - If a residue has an amide hydrogen in the file, none is added to it. If any residue of the structure lacks N, CA, C or O, **no hydrogen is added at all** (`repairStructure` requires a complete backbone): areas and hydrogen bonds of such structures are then computed without amide hydrogens (from the source; not run).
- **Confirmed:** this placement, with D038, reproduces every residue area and `HBd`/`wDHBd` value of six structures (benchmarks/jar-source-repro.R).
- **Type:** undocumented; dead code (proline test). **R engine:** places the hydrogen at N + (C - O) of the previous residue, not normalized (fitted on isolated residues before the source was available); adopting the template placement is the follow-up named in D038. Since 2026-12-23 (D064, D066) the R engine gives proline no amide hydrogen and leaves the hydrogens of the file out of the areas.

### D057 - `DGpack`, `DGfold`, `DGscr`: torsion constant applied twice, electrostatic term with r_i^2
- **Source:** help *DGcp* and *DGfold*: the torsion term is ΣDGtor, the electrostatic term that of `DGel`, with r_i r_j.
- **Engine (source `[D]`):** `IndexTools.DGtor` already multiplies by WF6 = 1.219202, and `DGcp`, `DGf` and `DGscore` multiply ΣDGtor by WF6 again: the torsion term carries WF6^2. In `FunctionsTools.DGcp_formula_faster` the second distance is computed from residue i's own C-alpha (`xb = atom.x - prom[0]`, with `atom` the C-alpha of i), so the term uses sqrt(r_i^2 r_i^2) = r_i^2 instead of r_i r_j; the index `DGel` uses r_i r_j correctly. Also, the loop over the partners starts at the position of i in each chain, which is -1 for a residue of another chain and throws there (multi-chain structures, not run).
- **Type:** implementation bug (from the source; the values agree with the measured relations of D049, which do not separate these terms). **Impact:** `DGpack`, `DGfold`, `DGscr`. **R engine:** builds `DGpack` from the indices `DGtor` (constant once) and `DGel` (r_i r_j), i.e. corrects both defects (D057 applied, always).

### D058 - Modifiers lose structures with more than one chain in IDL runs
- **Source:** nothing restricts modifiers to one chain.
- **Engine:** the IDL worker calls the modifier routines with `includeWindexID = true`, which appends the modifier to the index name (`Mw` becomes `Mw_AC1`) inside the loop over the chains: the second chain reads the values under the already extended name, finds none and throws. A test structure of 1UBQ (chain A) followed by 1CSP (chain B) gives `Mw_NO_PRT_N1` 15876 (8537 + 7339, correct) and `HBd`, `A` values, but `Mw_AC1`, `Mw_GR1`, `Mw_IB` and `Mw_ES` lose the protein ("Unexpected error procesing the protein", no row, exit status 0) and `Mw_KH2` gives 0. None of the 16 example structures has two chains. Projects use `includeWindexID = false` and were not tested.
- **Type:** implementation bug.
- **Source code `[D]`:** `Autocorrelation`, `Gravitational`, `KierHall`, `IvanciucBalaban` and `ElectroTopologicalState` loop over the chains (`getStrandNames`), with N the length of each chain in `GR` and `IB`; the renaming with `includeWindexID` inside that loop is what breaks the second chain. Projects therefore modify each chain separately.
- **Decision (2026-12-22):** modifiers are applied to each chain separately, as the routines intend. Documented in `docs/tables/sm10-modifiers.Rmd`, with a note on the legacy engine.
- **R engine:** applied correction. Each run of consecutive residues with the same chain label is modified separately, N is its length, and residues of different chains are never neighbours (`pdc_chain_runs`). Until 2026-12-22 this line claimed per-chain modifiers, but the R engine modified the whole structure as one chain; corrected. `[E]` (two chains give the sums of the chains calculated separately; 1UBQ split into chains A and B gives the sums of its two halves)

### D059 - Per-residue weights shifted from `NumAtoms` on; pair weight `Ap` mixes two formulas
- **Source:** help pages of the weighted 3D indices: the weight is the property named.
- **Engine (source `[D]`, `WeightsFunctions`):** the weight names are, in order, `Mw`, `HP`, `IP`, `ECI`, `L1-9`, `Z1`, `Z2`, `Z3`, `ISA`, `Xi`, `NumAtoms`, `DHf`, `Ap`, `TopDist`, `Psi`, `Phi`, `None`. The pair weight (`weightTwoResidues`) follows this order. The per-residue weight (`weightResidue`, used by `wR2`, `wDHBd`, `wSp`) follows it up to `Xi` and is shifted after it: `NumAtoms` gives the unfolded area of the residue, `DHf` the number of atoms, `Ap` the `DHf` value, `TopDist` the polar unfolded area (unfolded area minus unfolded non-polar area), and `Psi`, `Phi` give 1. Confirmed on 1UBQ: `wR2(TopDist)` 135.142, `wR2(NumAtoms)` 124.3225 and `wR2(Psi)` 132.0866 equal `wR2` recomputed with the polar unfolded area, the unfolded area and 1. In the pair weight, `Ap` is A(U)_i × Anp(U)_i × (A(U)_j - Anp(U)_j): a product for residue i where residue j gets a difference, apparently a typo for the product of the two polar areas; this is the weight of about 1,000 per residue of D053.
- **Type:** implementation bug. **Impact:** every weighted 3D index with these six weights. **R engine:** refuses `Ap`, `NumAtoms`, `Psi`, `Phi` as weights (D053); its `TopDist` is the sequence separation for pair weights.


### D060 - `I50` of a one-residue group is the value itself
- **Source:** SI Table SM-8: `I50` = P75 - P25, the interquartile range. For one value both percentiles are that value, so `I50` = 0.
- **Engine:** `I50` of a group with one residue is the residue's value (`Mw_NO_PRT_I50` of the sequence `W` is 186); `Q1`, `Q2`, `Q3` are that value too. `[Q]` (the one-residue protein of the parity test), `[E]`
- **Source code `[D]`:** `Statistics.I50` returns `array.get(0)` when the group has one element, before computing Q3 - Q1.
- **Type:** documentation differs (a deliberate special case in the code, not described anywhere). **Impact:** `I50` of every group with exactly one residue: residue-type groups of a rare residue, short custom ranges, one-residue proteins.
- **Decision (2026-12-22):** the value itself is intended. **R engine:** follows 4.0, without a switch; documented in `docs/tables/sm08-statistical-invariants.Rmd`.

### D061 - `dHSG` has no effect: the water indices always use 9.4 A
- **Source:** help *Projects*: parameter `dHSG`, "Distance cutoff for HSG (d) [7.6 - 10.6]"; help *W(F)*: the neighbours of a residue lie within 9.4 A.
- **Engine:** `W(F)`, `Gw(F)` and `DGw` of 1UBQ are 1479, -1152.881 and -88.65619 for `dHSG` 7.6, 9.4 and 10.6. `[E]` (test-r-surface.R, JAR gated)
- **Source code `[D]`:** `DescriptorTools.NumbNearSupHydroResidues` compares the C-alpha distance with the literal 9.4; `IndicesParameters.getdHSG()` is never called.
- **Type:** implementation bug (a documented parameter without effect). **R engine:** uses `dHSG` (D061 applied): 1UBQ gives `W(F)` 999 at 7.6 and 1889 at 10.6. The two engines agree at the default 9.4.
- **Decision (2026-12-23):** `dHSG` is used, as documented. Documented in `docs/tables/sm01-thermodynamic.Rmd`, with a note on the legacy engine.

### D062 - Contacts between chains are ignored
- **Source:** help pages of the contact indices: contacts between residues i and j of the protein; chains are not mentioned.
- **Engine (source `[D]`):** contacts are searched chain by chain, and the topological distance of residues of different chains is undefined (-1), which the contact test refuses. A multi-chain structure loses every contact between its chains. (Measured only through D032 so far: the example structures have one chain each.)
- **Decision (2026-12-23):** contacts between chains count. Their topological distance is the shorter of the two concatenations of the chains, d_ij = min(d_ij(AB), d_ij(BA)), with d_ij(AB) = (last_A - r_i) + (r_j - first_B) + 1 in residue numbers (D063). **R engine:** applied (D062), for every contact index and for `TopDist`. 1UBQ with residues 39-76 as chain B numbered 1-38 keeps its 151 contacts; `wNc(TopDist)` falls from 3757 to 2447 because pairs near both ends are closer in the order B then A. `[E]` (test-r-contacts.R); documented in `docs/tables/sm03-topographic.Rmd`.

### D063 - Topological distance = difference of residue numbers
- **Source:** help pages of the contact indices and of `TopDist`: the topological (sequence) distance; how it is counted is not said.
- **Engine:** the absolute difference of the PDB residue numbers, so missing residues count: 1UBQ without residues 30-34 gives `wNc(TopDist)` 3677 (positions in the file would give 3392) and `wCO(TopDist)` 0.3780199. Insertion codes are ignored (residues 52 and 52A are at distance 0, never in contact). `[E]` (test-r-contacts.R)
- **Type:** undocumented. **R engine:** follows the engine since 2026-12-23 (it used positions in the file before, which agreed only for structures without gaps, as are all example structures). Documented in `docs/tables/sm03-topographic.Rmd`.

### D064 - The nitrogen of proline is never an unpaired donor
- **Source:** help *wDHBd* and *DGHBd*: the backbone nitrogen and oxygen atoms with no accessible area and no hydrogen bond; prolines are not mentioned.
- **Engine (source `[D]`):** `MissedHbond` (`wDHBd`) and `DGMissedHbond_aa` (`DGHBd`) test a proline only at its O; its N, which carries no hydrogen, never counts. The author's old slide on the hydrogen-bond energies derives c_N from an amide N-H donor (t-NMA NH...OH2), which agrees (D065).
- **R engine before 2026-12-23:** counted a buried proline N as unpaired; it can never form a bond, so every buried proline N counted: 0-6 per example structure (1UBQ: 3 of 18).
- **Type:** undocumented. **Decision (2026-12-23):** the engine is intended. **R engine:** follows, without a switch; 1UBQ: 15 N-H and 2 O unpaired, `wDHBd(None)` `N1` 8.5. `[E]` (test-r-energy.R); documented in `docs/tables/sm01-thermodynamic.Rmd`.

### D065 - `DGHBd` energies: 2.929 and 11.715 kJ/mol
- **Source:** help *DGHBd*: ΔG_Hbd = Σ 9.21 δ_i^N + Σ 19.05 δ_i^O (2.20 and 4.55 kcal/mol; their origin is unknown).
- **Engine (source `[D]`):** `DGMissedHbond_aa` adds 2.929 per unpaired buried N-H and 11.715 per unpaired buried O: 0.7 and 2.8 kcal/mol at 4.184 kJ/kcal. 1UBQ gives 298.737 (with D038 and D048).
- **Origin:** an old slide of the author's documentation: c_N = ΔH[H2O...H2O] − ΔH[t-NMA(NH)...OH2] = 2.931 kJ/mol and c_O = ΔH[H2O...H2O] − ΔH[t-NMA(O)...H2O] = 11.724 kJ/mol (Ruiz-Blanco et al. 2014, with the enthalpies of Dixon et al. 1994; the slide converts with 4.187 kJ/kcal, 0.1 % from the engine). A buried, unpaired group has lost its bond to water, which forms a water-water bond instead. The slide also shows the older model of Harano et al. (2007), c_N = c_O = 35.16 / 2 = 17.58 kJ/mol (one amide-amide bond split over its two groups), which no version uses.
- **Type:** documentation differs. **Decision (2026-12-23):** the engine's 2.929 and 11.715 are intended. **R engine:** uses them (it used the help's values before); 1UBQ gives 67.365 = 2.929 × 15 + 11.715 × 2 with the R engine's full bond search and its areas (D048, D038 still to agree). `[E]` (test-r-energy.R); documented in `docs/tables/sm01-thermodynamic.Rmd`.

### D066 - Folded residues exceed the unfolded areas of `DA` and `DAnp`
- **Source:** help *DA*, *DAnp*: the difference between "the parametric area of a residue in a fully exposed protein state" and its area in the folded state.
- **Engine (source `[D]`):** a table of 20 total and 20 non-polar unfolded areas (`LoadProperties`; alanine 103.19 and 78.68 A^2, glycine 69.12 and 44.38 A^2), of undocumented origin; `DA` and `DAnp` subtract them from the folded areas (D039).
- **Measured (R engine surface, D038 corrected, 2026-12-23):** of the 1,195 residues of the 16 example structures, 42 have a folded area above the table's total, 15 a non-polar area above its non-polar area and 157 a polar area above the difference of the two; the excess reaches 61.6 A^2 for the total (a glycine) and 70.7 A^2 for the polar part. Glycines and the residues at chain ends are the most frequent. With the JAR's own surface (D038) more residues exceed it. A fully exposed state cannot have less area than a folded one, so the table is not the state of maximum exposure.
- **Type:** documentation differs (the parametric areas are not those of a fully exposed state).
- **Decision (2026-12-23):** the unfolded state is the state of maximum exposure; DA, DAnp and the polar difference must never be positive. If the table does not ensure this, the unfolded areas are estimated from model isolated residues without the terminal hydroxyl and with one amide hydrogen. **R engine (D066 applied, always):** the model residue -NH-CHR-CO- (heavy atoms, one amide hydrogen, none for proline) in its most exposed conformation, non-polar and polar areas maximized separately over the rotations of the amide hydrogen (N-CA), the O (CA-C) and the side-chain angles chi, from residues of the 16 example structures and random starts (`data-raw/unfolded-areas.R`, results in `data-raw/unfolded-areas.csv`); the total is the sum of the two. The values (superseded by the third round below) were 1.6-3.1 times the table's totals (alanine 239.15, glycine 213.12, tryptophan 409.95 A^2), because in isolation the backbone atoms that the neighbouring residues cover in a chain are exposed. With them no residue of the 16 structures has a positive `DA`, `DAnp` or polar difference; the most exposed alanine has `DA` -112.5 A^2. For consistency with the model, the R engine's areas leave out the hydrogens of the file and the terminal OXT (which still buries its neighbours) and give proline no amide hydrogen. The surface groups (`INT`, `SUP`, `wSp`), the water indices and `Gs(U)` keep the table (until the second round below). Documented in `docs/tables/sm03-topographic.Rmd`.
- **Decision (2026-12-23, second round):** the new areas replace the table everywhere: the groups `INT<p>` and `SUP<p>` and the index `wSp` (area at least p % of A^U), the surface rule of the water indices `W(F)`, `Gw(F)`, `DGw` (area above 5 % of A^U, D043), and `Gs(U)` = HP A^U, so `DGs` = `Gs(F)` − `Gs(U)` = HP (A − A^U). No constant is refitted, as the data to fit them are not at hand: knp of `DGwat` and kw of `DGw` keep the values of ProtDCal, which were fitted with its table. **R engine (applied, always):** the areas are in the constants file (`inst/constants/r-engine.yml`, section `unfolded_state`; ProtDCal's table in section `legacy`, for comparison only).
- **Revision (2026-12-23, third round): the model residue in a chain.** Checking why few residues of 1UBQ reached high fractions of the isolated areas (the free C-terminal glycine 53 %, `SUP` empty above that): in isolation, the space next to N and C where the bonded atoms of the neighbouring residues always lie (1.33 A away) counts as exposed. With the atoms of the flanking peptide units present (CA, C, O of residue i − 1; N, CA of residue i + 1), residues of the 16 structures in their own conformations lose 94-98 A^2 on average for every type (about half of it polar backbone area). No residue of a chain can reach the isolated values, so they made every area threshold, and every difference A − A^U, too large by about 95 A^2 per residue. **R engine (applied, always):** the model residue keeps the atoms of the two flanking units as neighbours (those of glycine neighbours without the amide hydrogen of residue i + 1, the least a neighbour can bury) and counts its own atoms only; φ moves the preceding unit with the amide hydrogen, ψ the following unit with the O; the search is otherwise as before (`data-raw/unfolded-areas.R`, 8 residues per type and variant, 1,187 model residues). A residue without a bonded neighbour on one side, the first or last of a chain or next to a gap (C(i−1)−N(i) above 2 A, `unfolded_state/peptide_bond`), has its own values, and one without either the isolated values: four sets in the constants file (`nonpolar`, `polar` and the suffixes `_chain_start`, `_chain_end`, `_isolated`). Sequences take the chain ends of their chains. The internal totals are 1.19 (MET) to 1.82 (GLY) times ProtDCal's (alanine 156.27, glycine 125.74, tryptophan 325.85 A^2). Still no residue of the 16 structures has a positive `DA`, `DAnp` or polar difference (the largest `DA` is −26.0 A^2); the most exposed residue has 84.6 % of its unfolded area (a proline of 1SHG), the median 26.3 %.
- **Misalignment with the legacy engine (1UBQ, after the revision).** The R engine's rules with ProtDCal's table give the JAR's values exactly (tests: test-r-surface.R, test-r-engine-parity.R), so the differences below come from the areas alone (and, for `Gs(F)`, from D038). ProtDCal's totals are 55-84 % of the internal areas, so with them a residue reaches a larger fraction: the C-terminal glycine has 67.6 % of its unfolded area (164 % with ProtDCal's table), the median residue 28.4 %. At 5 % both tables give the same 61 superficial residues, so `INT5`, `SUP5`, `wSp`, `W(F)` (1479) and `Gw(F)` (−1152.88) are the JAR's; `DGw` is the JAR's divided by kw (−299.66 against −88.66, D067). At higher thresholds the R engine has fewer superficial residues: 44 against 51 at 25 % (the JAR's project run: 52, with its own residue areas, D038), 9 against 29 at 50 %, none at 75 % (JAR 10). `Gs(U)` is −12481.59 against −7289.56 and the sum of `DGs` +3189.43 against −2276.14: every residue still has a negative A − A^U, and the polar residues (HP < 0) dominate the sum. Sequences: `Gs(U)` differs for every residue; `W(U)` and `Gw(U)` are unchanged. Before the revision the isolated areas gave 60 superficial residues at 5 %, `W(F)` 1402, `Gs(U)` −16040.20 and a `DGs` sum of +6748.04. Documented in `docs/tables/sm03-topographic.Rmd`, `sm01-thermodynamic.Rmd` and `sm11-groups.Rmd`.

### D067 - Fitted constants of the energy indices and functions
- **Source:** the constants that ProtDCal obtained by fitting to experimental data. In the engine, the fields WF1-WF7 of `IndicesParameters` `[D]`: knp = 0.078953 (`DGwat`), kw = 0.295857 (`DGw`), WF3 = −0.080165 (`DGconf` + `DGwat` in `DGfold`), kLJ = 63.9809 (`DGLJ`), kel = 7.607573 (`DGel`), ktor = 1.219202 (`DGtor`), WF7 = 0.010238 (`DGpack` in `DGscr` and `DGfold`); and the coefficients of `ln(kf)`, 6.760049, −13.313397, 416.917875, 29.669854. In the help, another fitted set: kLJ 23.043617, kel 0.167777, knp 0.074095, kw 0.459179, ktor 1.219202, w1 0.089938, w2 0.283830, w3 10.21, and 6.76, −13.31, −416.92, 29.67 for `ln(kf)`. In the SI, the engine's values rounded, except knp = 0.054262 and kp = 0.162562 for `DGwat` (D049).
- **Why they no longer apply.** Each value was fitted to its term as ProtDCal computed it. The R engine computes the terms differently: the unfolded areas of maximum exposure (D066) change `DAnp`, the superficial residues and hence `DGw` and `DGwat`; the surface is corrected (D038); `DGpack` has neither defect of D057 and its hydrogen-bond term searches every bond (D048); `ECI` is corrected (D018); `DGscr`, `DGfold` and `ln(kf)` follow the help's formulas, which are not the engine's. The two published sets disagree in scale and in the sign of the weight of `DGconf` + `DGwat` (D049). A weight fitted to one set of terms has no calibrated meaning for another, and refitting is not possible now (the data are not at hand).
- **Decision (2026-12-23):** in the R engine every fitted constant that multiplies a term is 1 and every fitted constant that is added (an intercept) is 0, until the constants are refitted. **R engine (applied, always):**
  - `DGLJ`_i = ½ Σ_{|j−i|>1} [(3.965/r_ij)^12 − (3.965/r_ij)^6], `DGel`_i = −1/(2 <r^2>) Σ_j q_i q_j r_i r_j / r_ij, `DGtor`_i = (cos² 2φ_i − 1) + 0.256 (cos² 2ψ_i − 1), `DGw`_i = `Gw(F)`_i − `Gw(U)`_i: each the JAR's value divided by its fitted factor (and with the other corrections that apply to it), so a constant factor per index;
  - `DGwat` = Σ δ^{np+arm} `DAnp` + Σ `DGw`, `DGscr` = `DGwat` + `DGpack`, `DGfold` = `DGpack` + `DGconf` + `DGwat`, `ln(kf)` = ln(`DGconf` + ΔGcp + ΣDGtor) + ln N + ln ΣFD. These combine terms, so the relative weight of the terms changes, not only the scale: with knp = 1 kJ/(mol A^2) the area term dominates (1UBQ: Σ δ `DAnp` −4411.43 A^2, Σ`DGw` −299.66, `DGpack` −71.65, `DGconf` 356.03; `DGwat` −4711.09, `DGscr` −4782.74, `DGfold` −4426.71 kJ/mol; `ln(kf)` 14.03, defined because ln's argument is now positive). They are not calibrated free energies until refitted;
  - not fitted, and kept: RT, kconf = 2.08 RT (5.15456 kJ/mol), the `DGHBd` energies (0.7 and 2.8 kcal/mol, measured, D065), the geometric constants (σ = 3.965 A, cut-offs, radii, probe), N^w, and the relative weight 0.256 of the ψ term of `DGtor` (in the formula of the help, the SI and the engine; not fitted: taken from Thukral et al. 2007, J. Biosci. 32:71-81, to account for the larger variability of ψ, author, 2026-12-23).
  The constants file (`inst/constants/r-engine.yml`, version 2) marks each fitted constant with `fitted: factor` or `fitted: intercept` and keeps the published values in its source; `pdc_constants()` lists them in the column `fitted`. A refit changes only the file.
- **Composite descriptors (author, 2026-12-23).** Several descriptors are built from others (`DGw` from `Gw(F)` and `Gw(U)`; `DGs`; `DA`, `DAnp`, the surface groups and the water indices from the areas and the unfolded areas; `DGpack`, `DGwat`, `DGscr`, `DGfold` and `ln(kf)` from the energy indices). Their values change whenever a parameter of a base descriptor is adjusted, and fitted parameters on both levels (base: kLJ, kel, ktor, kw; composite: knp, γ, w1-w3, a1-a4) cannot be fitted independently: a refit of a base constant requires refitting the composite ones. Each composite descriptor, its base descriptors and its own and inherited parameters are listed in `docs/tables/composites.Rmd`; the pages SM-1, SM-3, SM-5 and SM-11 carry a note, and so does the header of the constants file.
- **Misalignment with the legacy engine.** `DGLJ`, `DGel`, `DGtor` and `DGw` of the R engine times 63.9809, 7.607573, 1.219202 and 0.295857 give the JAR's values where no other correction applies (tests: test-r-energy.R, test-r-surface.R); the parity benchmark labels them D067 (`DGel` D018/D067, `DGw` D066/D067).

### D022 - Residue-type groups accept few operators
- **Source:** any index, group and operator can be combined (Paper pp. 5-6).
- **Engine:** for an unmodified built-in index, residue-type groups give only `N1`-`N3`; other requests vanish without a message. Exceptions: `W(U)`, custom properties and `ES` accept every operator. `Gw(U)` additionally gives nothing for ALA, CYS, GLY, ILE, LEU, MET, PHE, PRO, VAL, `ALR` and `UFR`. `[X]` and test-jar-native-plan.R, which checks all 26,496 combinations of 18 indices.
- **Type:** undocumented. Deliberate: the JAR contains explicit lists of restricted indices and operators (`Environment.restrictedIDX2DNames`, `restrictedProcInvNames`), presumably because the values are constant within one residue type.
- **Refined (R engine work, IDL and projects):** the restriction concerns only the modifier `NO` and the 15 property indices plus `Gs(U)`. `Gw(U)`, `W(U)`, TAE and custom properties give every invariant on residue groups, and so does every index with `AC`, `GR`, `KH`, `IB` or `ES`. `Gw(U)` gives nothing at all for the residue types without water molecules and for `ALR`, `UFR`, with `NO` only. `[Q]` (test-core-project.R)
- **R engine:** calculates these combinations when asked by tag; the expansion of a project keeps them.
- **Decision (2026-12-22):** the restriction aimed to prevent trivial combinations, but its list was never documented and would be hard to maintain as indices, modifiers or invariants are added. The R engine calculates every combination, from tags and from projects, and instead offers to remove trivial columns by their values: `pdc_calculate(..., drop_trivial = TRUE)` (names in the attribute `trivial`) or `pdc_trivial_columns(x)` for any result of `pdc_calculate()` or `pdc_run()`. A column is trivial when it has no defined value (`NA`, -9999), or when its defined values are all equal within a relative tolerance of 1e-10; with one protein only empty columns are trivial. Documented in `docs/tables/sm11-groups.Rmd`, with the legacy list and the dependence on the data set. `[E]` (test-core-engines.R)
- **Comparison:** on 20 random sequences (SM-11 worked example, 420 columns), all 114 combinations left out by the JAR are trivial (before the revised D024, `HP_NO_TRP_G` was not: its sign followed the parity of the count); `I50` of a residue type is not trivial when a protein has only one such residue (D060). 23 further columns are trivial only in that data set (for example `MX`, `MN` over `PRT` when every protein contains every residue type). The JAR keeps `N1`-`N3` over residue types, which vary with the count.

### D023 - Hidden built-in names
- **Source:** help *User properties* does not mention reserved names.
- **Engine:** a custom property named like a built-in one is ignored without a message `[P]`. The JAR also defines about 140 TAE names (`Energy`, `EP1`, `SIK`, ...) that the help does not list by name. That these also shadow custom properties is assumed, not tested; the package refuses such names.

### D025 - Custom property names starting with a lowercase `w`
- **Source:** help *User properties* mentions no such restriction.
- **Engine:** an IDL run takes every index starting with `w` for a contact-weighted 3D index such as `wCO(...)`, looks for a parenthesis, and aborts at the first protein with `StringIndexOutOfBoundsException` (`WorkerSpecific.run2`, bytecode). The header is written, no row is, and the exit status is 0. The same property works in a project, and `W...` works in both modes. `[R]`
- **Author:** Bruno Ruiz-Blanco confirmed on 2026-12-21 that this is the `w` defect known from before this project.
- **Contact indices are concerned too (bytecode, not run):** for PDB input the IDL parser itself requires `wXX(weight)`, so a bare `wCO_NO_PRT_N1` must fail in the same way. The weight names in the JAR are `Mw`, `HP`, `IP`, `ECI`, `L1-9`, `Z1`-`Z3`, `ISA`, `Xi`, `NumAtoms`, `DHf`, `Ap`, `TopDist`, `Psi`, `Phi` and `None`; the code for `None` returns 1. `wCO(None)` is therefore the probable unweighted form, to be tested in C07. Names with a weight in parentheses pass this parser: the crash does not by itself protect against weighted indices.
- **Type:** implementation bug. **Impact:** a descriptor selected in a project cannot be recalculated from its IDL file; no wrong numbers.
- **Resolution:** test for `w...(` instead of `w`, or document the restriction. The package refuses such names in both modes: what IDL cannot reproduce for inference must not enter an exploration project (author decision). Weighted contact indices are refused in both modes as well.

## Verified agreement

- Property values: `Mw`, `HP`, `IP`, `ECI`, `Z1`-`Z3`, `ISA`, `Pa`, `Pb`, `Pt` equal SI Table SM-4 for all residues (see D018 for the table itself). `[F]`
- Members of all 11 property-based groups equal SI Table SM-11. `[F]`
- `N2`, `Ar`, `P2`, `V`, `DE`, `CV`, `RA`, `MN`, `MX`, `I50`, and `P3` with a signed cube root, follow the SI. `[F]`
- `TI` = N * `MI` and `SI` = `TI`/(N log2 N), as in SM-9. `[F]`, `[P]`
- `ES` equals SM-10. `[P]`
- `Gw(U)` (window sum of logarithms), `Gs(U)`, `W(U)` (window of two residues on each side), `Ap`, `L1-9`, `DHf`, `Xi` and the 146 TAE properties agree with the R engine to 1e-9 for every modifier, group and invariant in `[Q]`, apart from D001 ties and D029.
- Phi, Psi and the six torsion-class indices agree exactly on nine structures; secondary-structure groups agree for chain-A and blank-chain structures (D032-D034 aside). `[S]`
- Areas of isolated atoms and residues, `DA`/`DAnp` of isolated residues and `INT`/`wSp` at 5 % agree exactly; areas of proteins do not (D038). `[S]`
- `W(F)`, `Gw(F)`, `DGw` agree exactly where the surface classification agrees (1UBQ, 1CSP, 1SHG, 1N88 except `W(F)` of one non-polar residue); `Gs(F)` and `DGs` follow the areas (D038). `[S]`
- `HBd`, `DGel`, `DGLJ`, `DGtor` and `lnFD` agree to 1e-14 on five chain-A proteins (D045-D047 constants) and on doubled chains (2CI2, 1UBQ as chain B), where pairwise sums count both copies of each partner. `[S]`
- `DGconf` agrees exactly; `DGwat` follows the areas; the other functions are not reproduced (D049). `[S]`
- **Per residue (4.5 residue table, `[A]`, five chain-A structures):** `Mw`, `HP`, `Gw(U)`, `W(U)`, `Phi`, `Psi`, `DGtor`, `lnFD`, `DGel`, `DGLJ`, `Gw(F)`, `wNc` (weights `None`, `HP`), `wCO`, `wLCO`, `wCTP`, `wFLC`, `wNLC` and `wR2` agree for every residue; `W(F)` and `wSp` except three residues the JAR classes as superficial (areas, D038); `HBd` except four residues of 1BNI_A, where two borderline hydrogen bonds differ (L14-H18 found only by the R engine, E29-L33 only by the JAR; totals equal); `A`, `DA`, `Gs(F)` for 76 of 404 residues (D038); `wDHBd` for 62-75 % (D048); `wCLQ` and `wRWCO` differ by design (D050, D052). `DAnp` differs by about 1e-6 everywhere because the R engine stores its unfolded non-polar areas to five decimals.
- `wNc`, `wCO`, `wLCO`, `wCTP`, `wCLQ`, `wFLC`, `wNLC` and `wR2` agree to 1e-14 for three proteins and the weights `None`, `HP`, `Mw` and `TopDist` (pair indices), and on doubled chains, where 4.0 scales `wNc` by 2 and `wCO`, `wLCO`, `wCTP`, `wR2` by 0.5. `[S]`
