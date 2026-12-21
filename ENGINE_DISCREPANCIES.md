# ProtDCal engine versus its documentation

**Purpose.** Every known difference between what the ProtDCal engine does and what its paper, supplement, tutorial or help says, so that a corrected documentation can be written or the engine fixed. The R package reproduces the engine and never corrects values silently. A difference is not automatically a bug: the author decides what was intended.

**Engine tested:** ProtDCal 4.0, JAR SHA-256 `3a3fb574a34b646ac8f054c3403fa95aa7a75f6bcb00f8d63e3264d0e0c65446`, OpenJDK 8, Windows, FASTA input only. 3D behavior is untested (C07).

**Sources.** *Paper*: Ruiz-Blanco et al. 2015, BMC Bioinformatics 16:162. *SI*: its supplement, tables SM-1 to SM-15 (formulas read from the rendered pages). *Tutorial*: PDC_Tutorial.pdf. *Help*: HTML pages and formula images shipped with v4.0.

**Evidence.** `[C]` = tests/testthat/test-native-contract.R, `[P]` = test-native-parameters.R, `[F]` = test-native-formulas.R, `[X]` = test-native-execution.R, `[R]` = test-native-run.R. "Bytecode" means that the cause was also read in the disassembled class file.

**Status:** *confirmed* = source location and engine behavior both checked; *suspected* = one side still open.

## Summary

| ID | Subject | Type | Values affected | Status |
|---|---|---|---|---|
| D017 | Kurtosis `K` | implementation bug | all `K` | confirmed |
| D018 | GLN/GLU property values exchanged | data error, in paper and engine | `IP`, `Pa`, `Pb`; probably `ECI`, `Z1`-`Z3`, `Pt` | confirmed for three |
| D005 | `KH` exponent | bug or documentation error | all `KH`, m > 1 | confirmed |
| D016 | Skewness `S` factor | implementation bug, probable | all `S` | confirmed |
| D006 | `IB` factor | bug or documentation error | all `IB` (factor 2) | confirmed |
| D015 | `N1`, `N3` without absolute value | sources contradict | `N1`, `N3` of signed indices | confirmed |
| D001 | k + 1 information bins | undocumented | most `MI`, `SI`, `TI` | confirmed |
| D004 | `AC`/`GR` residues without a neighbour | undocumented | `AC`, `GR` near the ends | confirmed |
| D007 | Short proteins with `KH`, `IB` | implementation bug | proteins shorter than m; two residues | confirmed |
| D008 | Undefined index changes its neighbour | implementation bug | wrong modifier used | confirmed |
| D010 | Dropped tag mislabels later bins | implementation bug | labels only | confirmed |
| D002 | Order of the mean options | documentation error or bug | `G`, `M` with zeros | confirmed |
| D003 | Mean option 1 | implementation differs | `G`, `M` with zeros | confirmed |
| D009 | Failures reported as success | implementation bug | incomplete output | confirmed |
| D011 | Labels of the means | documentation error (SI) | none, but easy to misread | confirmed |
| D012 | `parameter.cfg` is positional | undocumented | precision, options | confirmed |
| D013 | `Vm`, `Anp`, `At` undefined | documentation error or omission | missing descriptors | confirmed |
| D014 | Project and command-line options | documentation error | labels, input type | mixed |
| D019 | Other formula errors in the sources | documentation error | none | confirmed |
| D020 | Percentile rounding | ambiguous source | `Q1`-`Q3`, `I50` | confirmed |
| D021 | `t_cont` and `s_cont` exchanged on a help page | documentation error | user settings for 3D | suspected |
| D022 | Residue groups accept few operators | undocumented | missing descriptors | confirmed |
| D023 | Custom properties shadowed by hidden names | undocumented | custom properties | suspected |
| D024 | `G` of negative values | ambiguous source | `G` of signed indices | confirmed |
| D025 | Custom property names starting with `w` | implementation bug | IDL runs abort | confirmed |
| D026 | -9999 is both a value and a code | undocumented | custom properties; results equal to -9999 | confirmed |

## Entries that change numbers

### D001 - Information content uses k + 1 bins
- **Source:** SI Table SM-9 (p. 13) and help *classics*: the sum runs over the K bins defined by the user.
- **Engine:** the width is (max - min)/k, bins are `[low, high)`, and both edges advance by repeated addition until `low` exceeds the maximum. The maximum therefore normally occupies an extra bin; accumulated rounding occasionally puts it in bin k. `[F]`, `[P]`, bytecode (`Classics`).
- **Type:** undocumented behavior. **Impact:** most `MI`, `SI`, `TI` values. With one bin the published formula gives 0; the engine gives more than 0.5 bit for nine distinct values.
- **Resolution:** document the rule, or put the maximum in the last bin. A fix changes most published `MI`/`SI`/`TI` values.

### D002 - The two mean options are read in the opposite order
- **Source:** help *Projects*, Tutorial pp. 22-23 and the header of every project file: `harmonicMeanType,geometricMeanType`.
- **Engine:** field 2 controls the geometric mean `G`, field 3 the harmonic mean `M`. In `parameter.cfg` the order is geometric, then harmonic, as named. `[P]`
- **Type:** documentation error or parser bug. **Impact:** only when the two options differ and the group contains zeros.
- **Resolution:** exchange the names in the header and help; swapping the parser would change old projects.

### D003 - Mean option 1 does not print -9999
- **Source:** Tutorial p. 11 and help *means*: option "PRINT -9999" prints -9999 for an empty group (`G`) or when any element is zero (`M`).
- **Engine:** with values 0, 2, 4, 8, option 1 gives `G` = 0 and `M` = 4.571429, the same `M` as option 0. An all-zero group gives `G` = 0 and `M` = -9999 under every option. `[P]`
- **Type:** implementation differs from the documentation. **Impact:** a value is reported where a missing value is documented.
- **Resolution:** author decision.

### D004 - Residues without a neighbour at distance k keep their value (`AC`, `GR`)
- **Source:** Paper Eq. 6 (p. 5) and SI Table SM-10 (p. 14): the sum contains only pairs at distance exactly k, so such a residue should get 0. Paper Table 1 has no such case.
- **Engine:** the unmodified value is kept (not divided by k*N either). `Mw_AC2_PRT_N1` of the protein `AC` is 174; the formula gives 0. `[P]`
- **Type:** undocumented behavior. **Impact:** proteins shorter than 2k + 1 residues have such residues; quantities of different dimension (x and x^2) are then mixed.
- **Resolution:** document it, or return 0.
- **Agreement:** the exact-distance condition, and the division by both N and the distance in `GR` (published as `GV`), match SM-10.

### D005 - `KH` has an additional root
- **Source:** SI Table SM-10 and help *windex*: each segment contributes the square root of the product of its values.
- **Engine:** each segment of n residues contributes product^(1/(2n)). `[P]`
- **Type:** implementation bug or documentation error. **Impact:** all `KH<m>` with m > 1. A segment of ALA and CYS (`Mw` 71 and 103) contributes 9.25 instead of 85.5. The Paper reports that this operator "produces the top relevant descriptors" (discussion of Figure 5).
- **Resolution:** author decision. Changing the engine changes all published `KH` values; changing the documentation does not.

### D006 - `IB` factor
- **Source:** SI Table SM-10: (N - 1) times the sum over adjacent residues of (S_i S_j)^(-1/2). The help image shows a different formula: n^2 (n - 1)/(n + 1), with L instead of S.
- **Engine:** (N - 1)/2 times the SM-10 sum. `[P]`
- **Type:** bug or documentation error; the sources also contradict each other. **Impact:** exactly half of SM-10, for every `IB` value.
- **Resolution:** correct both documents to the engine, unless the author prefers SM-10.

### D007 - `KH` and `IB` on short proteins
- **Source:** no restriction is documented.
- **Engine:** `KH<m>` for a protein shorter than m gives 0 plus an `ERROR` in an IDL run, but the *unmodified* value under the `KH` label in a project run (174 instead of 0 for `AC`, m = 3). With an information-content column the cell is omitted and later values shift left. `IB` loses two-residue proteins completely (`IndexOutOfBoundsException`). `[P]`
- **Type:** implementation bug. **Resolution:** define the result (segments up to the protein length are well defined) and use it in both modes.

### D008 - An undefined index changes the modifier of the tag before it
- **Source:** not documented.
- **Engine:** `Mw_AC2_ALA_N1` followed by `Vm_NO_PRT_N1` returns `Mw_NO_ALA_N1`. `[C]`, `[P]`
- **Type:** implementation bug. **Impact:** a different descriptor is calculated without a specific message.

### D015 - `N1` and `N3` do not take absolute values
- **Source:** SI Table SM-6 (p. 10): sums of |L| and |L|^3. The help images show the sums without absolute value. The sources contradict each other.
- **Engine:** plain sum; signed cube root of the sum of cubes. Values -3, -1, -2 give `N1` = -6 (SM-6: 6) and `N3` = -3.30 (SM-6: 3.30). `[F]`
- **Type:** contradictory sources. **Impact:** `N1`, `N3` (and `P3`) of every index with negative values: `HP`, `Z1`-`Z3`, `DHf`, `Xi`, `Gw(U)`, `Gs(U)`, and any index after `ES`.
- **Resolution:** correct SM-6; `N1` as a signed sum is also how the help uses it for totals.

### D016 - Skewness factor
- **Source:** SI Table SM-8 (p. 12) and help *statistics*: n X3 / ((n - 1)(n - 2) s^3).
- **Engine:** n X3 / (n (n - 2) s^3), that is, (n - 1)/n times the published value. For -3, -1, 0, 2, 5, -2: 0.7533 instead of 0.9040. `[F]`, bytecode (`Statistics.S_Skewness`)
- **Type:** probable implementation bug (n in place of n - 1). **Impact:** all `S`; up to 33% lower for three residues, 1% for 100.

### D017 - Kurtosis is not a kurtosis
- **Source:** SI Table SM-8 and help *statistics*: X4 is the sum of the fourth powers of the deviations.
- **Engine:** inside the loop, X4 adds the square of the *running* sum of squares, instead of the fourth power of each deviation. The result depends on the order in which residue types are visited. For -3, -1, 0, 2, 5, -2: 30.65 instead of 0.25. Assigning the same six values to other residues changes `K` and no other operator. `[F]`, bytecode (`Statistics.K_Kurtosis`)
- **Type:** implementation bug. **Impact:** all `K` descriptors, with a strong dependence on group size. Models trained with `K` remain reproducible only with this engine.
- **Resolution:** fix the engine under a new label or version, and warn users of existing `K` features. The help text for Kurtosis also starts with a description of surface area.

### D018 - GLN and GLU values are exchanged in the property table
- **Source:** SI Table SM-4 (p. 7) and help *Property Based Indices* give GLN `IP` 3.22, `Pa` 1.44, `Pb` 0.75 and GLU `IP` 5.65, `Pa` 1.27, `Pb` 0.80.
- **Engine:** the same values as SM-4, for all 11 tabulated properties and 20 residues. `[F]`
- **External reference:** AAindex ZIMJ680104 (isoelectric point), LEVM780101 and LEVM780102 (Levitt alpha and beta) give the opposite assignment: GLN 5.65, 1.27, 0.80 and GLU 3.22, 1.44, 0.75. An acidic residue with an isoelectric point above that of its amide is not plausible.
- **Type:** data error in both paper and engine. **Impact:** `IP`, `Pa`, `Pb` and everything derived from them for any protein with GLN or GLU. `ECI`, `Z1`-`Z3` and `Pt` look exchanged as well, but were not checked against the original papers; `Mw` and `Vm` look correct.
- **Resolution:** check all properties against the primary papers, then correct the table and engine together. Every model using these indices would need retraining.

### D024 - Geometric mean of negative values
- **Source:** SI Table SM-7: the Nth root of the product; undefined for a negative product and even N.
- **Engine:** the Nth root of the absolute product with the sign of the product: -1.98 for -3, -1, 0, 2, 5, -2 with the zero skipped but counted (N = 6). Observed in one probe, not pinned by a test.
- **Type:** ambiguous source. **Impact:** `G` of signed indices.

### D026 - `-9999` is both a number and the code for undefined
- **Source:** help *User properties* gives no restriction on residue values; help *Basic environment* mentions -9999 only as the output for a missing mean.
- **Engine:** a residue whose custom property value is -9999 is left out of the sums but still counted in the mean: `AC` with A = 1 and C = -9999 gives `N1` = 1.000 and `Ar` = 0.500. In the other direction, a calculated result of exactly -9999 (three residues of -3333, `N1`) is printed as `-9999`, like an undefined value, although other large numbers get decimals and separators (`-3,333.000`). `[R]`
- **Type:** undocumented. **Impact:** wrong values without a message for such custom properties; built-in properties are not affected by the first part.
- **Resolution:** document it, or use a separate code such as `NaN`. The package refuses -9999 as a property value and documents the ambiguity of results.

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

### D012 - `parameter.cfg` is positional
- **Source:** the file looks like key=value; the format is not described.
- **Engine:** key names are ignored. An extra line shifts every later value without a message; a missing file or line changes the output precision to raw doubles. `[P]`, `[C]`
- **Type:** undocumented behavior. **Resolution:** read by key, or document the format.

### D013 - `Vm`, `Anp` and `At` are documented but undefined
- **Source:** SI Table SM-4 (`Vm`, `At`), help *Projects* and Tutorial p. 23 (all three).
- **Engine:** reported as not defined and absent from the JAR's index list. `[X]`, `[C]`
- **Type:** documentation error or omission in v4.0. **Impact:** older projects lose these columns; see also D008.

### D014 - Project and command-line options
- `datasetType`: help and Tutorial say `true` = PDB, `false` = FASTA. Both read FASTA in the tests; only `pdb` switches. `[C]` (*suspected*: PDB input is untested.)
- `outputOrder=false`: help *Output Order* shows `group_index_operator`; the engine writes `GROUP_INDEX_NO__INV` with a double underscore, which its own IDL reader rejects. `[C]` (*confirmed*)
- `-v 1`: help and Tutorial p. 28 say that it adds the project name to the labels; no effect was observed. `[C]` (*confirmed*)

### D019 - Other formula errors in the sources
- Help images for variance and standard deviation divide by n; SI Table SM-8 and the engine use n - 1. `[F]`
- SI Table SM-8 prints the square of `DE` outside the sum of deviations; taken literally it is always 0.
- Help calls `N2` and `N3` "the square" and "the cube" of the elements; they are roots of sums.

### D020 - Percentile rounding
- **Source:** SI Table SM-8: position [N/4 + 1/2] and so on; the meaning of the brackets is not given.
- **Engine:** the position is rounded half up, without interpolation. For six values the median is the fourth smallest value, not the mean of the two central values. `[F]`
- **Type:** ambiguous source. **Resolution:** document it.

### D021 - `t_cont` and `s_cont`
- **Source:** help *Projects* and Tutorial p. 22: `t_cont` is the sequence separation and `s_cont` the spatial cutoff. Help *wCO* states the reverse.
- **Engine:** untested; needs PDB input (C07).

### D022 - Residue-type groups accept few operators
- **Source:** any index, group and operator can be combined (Paper pp. 5-6).
- **Engine:** for an unmodified built-in index, residue-type groups give only `N1`-`N3`; other requests vanish without a message. Exceptions: `W(U)`, custom properties and `ES` accept every operator. `Gw(U)` additionally gives nothing for ALA, CYS, GLY, ILE, LEU, MET, PHE, PRO, VAL, `ALR` and `UFR`. `[X]` and test-native-plan.R, which checks all 26,496 combinations of 18 indices.
- **Type:** undocumented (possibly a deliberate removal of constant columns).

### D023 - Hidden built-in names
- **Source:** help *User properties* does not mention reserved names.
- **Engine:** a custom property named like a built-in one is ignored without a message `[P]`. The JAR also defines about 140 TAE names (`Energy`, `EP1`, `SIK`, ...) that the help does not list by name. That these also shadow custom properties is assumed, not tested; the package refuses such names.

### D025 - Custom property names starting with a lowercase `w`
- **Source:** help *User properties* mentions no such restriction.
- **Engine:** an IDL run takes every index starting with `w` for a contact-weighted 3D index such as `wCO(...)`, looks for a parenthesis, and aborts at the first protein with `StringIndexOutOfBoundsException` (`WorkerSpecific.run2`, bytecode). The header is written, no row is, and the exit status is 0. The same property works in a project, and `W...` works in both modes. `[R]`
- **Type:** implementation bug. **Impact:** a descriptor selected in a project cannot be recalculated from its IDL file; no wrong numbers.
- **Resolution:** test for `w...(` instead of `w`, or document the restriction. The package refuses such names in both modes.

## Verified agreement

- Property values: `Mw`, `HP`, `IP`, `ECI`, `Z1`-`Z3`, `ISA`, `Pa`, `Pb`, `Pt` equal SI Table SM-4 for all residues (see D018 for the table itself). `[F]`
- Members of all 11 property-based groups equal SI Table SM-11. `[F]`
- `N2`, `Ar`, `P2`, `V`, `DE`, `CV`, `RA`, `MN`, `MX`, `I50`, and `P3` with a signed cube root, follow the SI. `[F]`
- `TI` = N * `MI` and `SI` = `TI`/(N log2 N), as in SM-9. `[F]`, `[P]`
- `ES` equals SM-10. `[P]`
- Not yet compared: `Gw(U)`, `Gs(U)`, `W(U)`, `Ap`, `L1-9`, `DHf`, `Xi`, custom TAE properties, and everything 3D.
