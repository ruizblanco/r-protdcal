# ProtDCal engine versus its documentation

**Purpose.** Every known difference between what the ProtDCal engine does and what its paper, supplement, tutorial or help says, so that a corrected documentation can be written or the engine fixed. The JAR wrapper (`pdc_run`) reproduces the engine and never corrects values silently. The R engine (`pdc_calculate`, branch `feature/native-r-engine`) always applies the confirmed corrections and follows 4.0 where the intended behaviour is still open; each open correction can be switched on (`pdc_corrections()`). The R engine has no mode that reproduces the errors: the values of 4.0 come from the JAR wrapper, maintained as the legacy engine. A difference is not automatically a bug: the author decides what was intended.

**Engine tested:** ProtDCal 4.0, JAR SHA-256 `3a3fb574a34b646ac8f054c3403fa95aa7a75f6bcb00f8d63e3264d0e0c65446`, OpenJDK 8, Windows; FASTA input for the wrapper's characterization, structures through the R engine's comparisons. **Re-tested on ProtDCal 4.5** (JAR SHA-256 `ac3bb20911deeb4cce6b57026300e516cd4bed1e7526ed831a568c4e188e6a3c`, now the package's characterized JAR, 2026-12-22): every entry below applies unchanged to 4.5, which gives bit-identical values (see "ProtDCal 4.5" below); "4.0" in the entries means both releases. D054 and D055 are new in 4.5.

**Sources.** *Paper*: Ruiz-Blanco et al. 2015, BMC Bioinformatics 16:162. *SI*: its supplement, tables SM-1 to SM-15 (formulas read from the rendered pages). *Tutorial*: PDC_Tutorial.pdf. *Help*: HTML pages and formula images shipped with v4.0 (identical in v4.5).

**Evidence.** `[C]` = tests/testthat/test-jar-native-contract.R, `[P]` = test-jar-native-parameters.R, `[F]` = test-jar-native-formulas.R, `[X]` = test-jar-native-execution.R, `[R]` = test-jar-native-run.R, `[M]` = test-jar-moments.R (mathematics only, no engine), `[E]` = test-r-engine.R (R engine, values read from the JAR), `[Q]` = test-r-engine-parity.R (R engine against the JAR), `[S]` = test-r-structure.R and test-r-surface.R (structures), `[A]` = benchmarks/residue-parity.R (residue values of the 4.5 residue table against the R engine, five chain-A structures and 2CI2). "Bytecode" means that the cause was also read in the disassembled class file.

**Status:** *confirmed* = source location and engine behavior both checked; *suspected* = one side still open.

## ProtDCal 4.5 and the development code

- **4.5 against 4.0.** Same libraries, resources, help and examples; 18 of 399 classes differ (command-line runner, tasks, workers, output writers, `BasicProperties`, `IndexTools`, GUI). The complete test suite of the JAR wrapper passes unchanged on 4.5, including the tests that recover the errors D016, D017, D018 and D027 from the output; the 172,152 values of `benchmarks/parity-r-engine.R` and the residue tables read by `data-raw/residue-tables.R` are bit-identical. No error of this register is fixed in 4.5. New in 4.5: the residue table `<name>_AA.txt` from the command line (NATIVE_CONTRACT.md section 13), with D054 and D055.
- **Development code** (`.local/old_java_code`, supplied by the author, git-ignored). `protdcal_code1` is a compiled build (399 `.class` files, the class names of 4.0 and 4.5, different bytes from both; no Java sources) and `protdcal_code2` the PHP web front end of the ProtDCal server (job submission scripts, no engine code). Decompiling the classes to read the implementation was refused by the permission system on 2026-12-22 (as for the JAR on 2026-12-21), so the causes below remain established black-box. Run as a black box, the development build gives the same 172,152 values as 4.0 and 4.5: every error measured here predates the 4.0 release.
- **The residue table as evidence `[A]`.** The 4.5 residue table exposes the unmodified residue values of each index, which settles several questions per residue instead of per group: see D032, D038, D048 and "Verified agreement".

## Summary

| ID | Subject | Type | Values affected | Status |
|---|---|---|---|---|
| D017 | Kurtosis `K`: running totals instead of fourth powers | implementation bug | all `K` | confirmed, formula known |
| D027 | Integer overflow | implementation bug | `K` of more than 1,292 residues | confirmed |
| D018 | GLN/GLU property values exchanged | data error, in paper, help and engine | `IP`, `Pa`, `Pb`, `Z1`-`Z3`; `Pt`, `ECI`, `ISA` open | confirmed for six |
| D005 | `KH` exponent | bug or documentation error | all `KH`, m > 1 | confirmed |
| D016 | Skewness `S` factor (n - 1)/n | implementation bug, probable | all `S` | confirmed, formula known |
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
| D028 | `GR` keeps x when the neighbours sum to exactly 1 | implementation bug | rare `GR` values | confirmed |
| D029 | `IB` next to zero values | undocumented, partly unexplained | `IB` of indices with zeros | confirmed, rule incomplete |
| D030 | Custom range ending after the last residue | undocumented | custom groups, short proteins | confirmed |
| D031 | TAE section of projects is `cdk:`, not `cdk indices:` | documentation error | TAE in projects | confirmed |
| D032 | Chains other than `A` counted twice | implementation bug | every descriptor of `PRT`, residue and property groups of such structures | confirmed |
| D033 | Blank chain identifiers lose the secondary structure | implementation bug | `HEX`, `SHT`, `TRN`, `RCL` | confirmed |
| D034 | Residues counted once per secondary-structure record | implementation bug | `SHT`, `TRN`, `HEX` with repeated or overlapping records | confirmed |
| D035 | Torsion-angle classes and their weights | documentation differs | `wPhiH`...`wPsiI` | confirmed |
| D036 | `wCO` without sequence separation; project and IDL disagree | implementation bug or documentation error | `wCO` | confirmed |
| D037 | Weights and modifiers of 3D indices | undocumented restrictions, failures | weighted 3D indices | confirmed |
| D038 | Accessible areas larger than a numerical surface with the same radii: 7-12 % per protein, up to +173 % per residue | undocumented, cause unknown | `A`, `DA`, `DAnp`, `INT`, `SUP`, `wSp` and the energies built on areas | measured per residue |
| D039 | Sign of `DA` and `DAnp`; hydrogens in the non-polar area | documentation differs | `DA`, `DAnp` | confirmed |
| D040 | `SUP<p>` holds the internal residues | implementation bug | `SUP` | confirmed |
| D041 | Several `INT`/`SUP` tags in one IDL run share one group | implementation bug | `INT`, `SUP` in IDL | confirmed |
| D042 | `kw` of `DGw` is 0.295857, not 0.459179 | documentation differs | `DGw` | confirmed |
| D043 | `W(F)` and `Gw(F)` are 0 for internal residues | undocumented | `W(F)`, `Gw(F)`, `DGw` | confirmed |
| D044 | `Gc(F)` is not calculated | implementation gap | `Gc(F)` | confirmed |
| D045 | `DGel`: kel = 7.607573 and the radius of gyration | documentation differs | `DGel` | confirmed |
| D046 | `DGLJ`: kLJ = 63.9809 | documentation differs | `DGLJ` | confirmed |
| D047 | `lnFD` divides by N - 1 - x | documentation differs | `lnFD` | confirmed |
| D048 | `wDHBd`: more buried backbone atoms than a standard surface gives | undocumented, follows D038 | `wDHBd` | measured per residue |
| D049 | Project functions: constants and relations of 4.0 | documentation differs, partly unresolved | `DGfold`, `DGwat`, `DGconf`, `DGpack`, `ln(kf)`, `DGscr`, `DGHBd` | measured |
| D050 | `wCLQ` divides by the connected pairs only | implementation bug | `wCLQ` | confirmed |
| D051 | Local contacts of `wFLC`, `wNLC` start at a separation of 2 | documentation differs | `wFLC`, `wNLC` | confirmed |
| D052 | `wRWCO` is not calculated | implementation bug | `wRWCO` | confirmed |
| D053 | Weights `Ap`, `NumAtoms`, `Psi`, `Phi` undocumented | undocumented | weighted 3D indices | measured |
| D054 | 4.5 residue table: unmodified values, every column labelled `_NO` | documentation differs | `<name>_AA.txt` of 4.5 | confirmed |
| D055 | 4.5: `Gc(F)` in an IDL stops the residue table | implementation bug | `<name>_AA.txt` of 4.5 | confirmed |

## Entries that change numbers

### D001 - Information content uses k + 1 bins
- **Source:** SI Table SM-9 (p. 13) and help *classics*: the sum runs over the K bins defined by the user.
- **Engine:** the width is (max - min)/k, bins are `[low, high)`, and both edges advance by repeated addition until `low` exceeds the maximum. The maximum therefore normally occupies an extra bin; accumulated rounding occasionally puts it in bin k. `[F]`, `[P]`, bytecode (`Classics`).
- **Type:** undocumented behavior. **Impact:** most `MI`, `SI`, `TI` values. With one bin the published formula gives 0; the engine gives more than 0.5 bit for nine distinct values.
- **Resolution:** document the rule, or put the maximum in the last bin. A fix changes most published `MI`/`SI`/`TI` values.
- **R engine:** by default (D001 is open) it repeats the additions in the same order and reproduces the extra bin. When a value falls exactly on an edge, the outcome depends on the last bits of the additions, which the JAR computes with a different evaluation order in some cases (modified values of `IB`, `KH`): in the comparison behind `[Q]`, 327 of about 21,800 information-content cells (1.5%) differ for this reason. Correction `D001` uses k bins with the maximum in the last one.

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
- **Also:** `IB` fails the same way for three-residue proteins (`IndexOutOfBoundsException` in `WindexFunctions.getValueIvanciuc`, index 3 of size 3, from the stack trace); four residues work. `[Q]`
- **Type:** implementation bug. **Resolution:** define the result (segments up to the protein length are well defined) and use it.
- **R engine:** uses the definition: `KH<m>` sums the segments that exist, `IB` is calculated for any length.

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

### D027 - Integer overflow in `K` and `S` of large groups
- **Source:** no size limit is stated.
- **Engine:** the products of sizes are calculated as 32-bit integers. (n - 1)(n - 2)(n - 3) no longer fits from **n = 1,293**, so `K` changes sign or size at random: for a 1,293-residue test protein it is negative where the formula of D017 gives a positive value; 1,292 residues are correct. n(n - 2) in `S` overflows from n = 46,342 (sign reversed in one probe; 46,341 is correct).
- **Evidence:** `[F]` for `K` at 1,292, 1,293 and 3,000 residues; bytecode; one manual probe for `S`.
- **Type:** implementation bug. **Impact:** all `K` of groups with more than 1,292 residues, on top of D017. `S` only for unrealistically long sequences.
- **Resolution:** calculate the products as `double`.

### D018 - GLN and GLU values are exchanged in the property table
- **Source:** SI Table SM-4 (p. 7) and help *Property Based Indices* (`idx2d.html`) give the same table. GLN: `IP` 3.22, `Z1`-`Z3` 3.08, 0.39, -0.07, `Pa` 1.44, `Pb` 0.75. GLU: `IP` 5.65, `Z1`-`Z3` 2.18, 0.53, -1.14, `Pa` 1.27, `Pb` 0.80.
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
  | `ECI`, `ISA` | Collantes and Dunn 1995 | not checked | the original table was not accessible |
  | `Vm` | Zamyatin 1972 | not checked | the engine does not define `Vm` (D013) |

  All checks are in `[F]`, "GLN and GLU are exchanged in IP, Pa, Pb and Z1-Z3".
- **Probable cause:** sorted by English name, Glutamic acid comes before Glutamine; sorted by three-letter code, GLN comes before GLU. For all other residues the two orders agree, also for Asparagine/ASN and Aspartic acid/ASP. Columns copied from sources in name order into a table in code order would show exactly this error. This is an explanation, not evidence.
- **Type:** data error in the paper (SM-4), the help and the engine. **Values affected:** `IP`, `Pa`, `Pb`, `Z1`, `Z2`, `Z3`, possibly `Pt`, `ECI`, `ISA`: every descriptor of these properties for a protein that contains GLN or GLU, unless the two cancel.
- **Size, from engine runs** (built-in values against the same properties with the two rows exchanged back, supplied as custom properties; `[F]`):
  - Of 96 descriptors (`IP`, `Pa`, `Pb`, `Z1` x `NO`, `ES` x `PRT`, `NCR`, `UCR`, `AHR` x `Ar`, `V`, `MX`) for two proteins, 148 of 192 values change.
  - Equal numbers of GLN and GLU hide the error only in whole-protein values without a modifier: ubiquitin (6 GLN, 6 GLU) has the right `IP_NO_PRT_Ar`, but wrong group and `ES` values.
  - The negatively charged group `NCR` (ASP, GLU) is hit hardest: its mean isoelectric point is 4.34 instead of 3.02 for ubiquitin, its maximum is 5.65 (the GLN value) instead of 3.22 for every protein, its variance is about 40 times too large, and with `ES` its mean even changes sign (2.26 instead of -0.74). `UCR` (with GLN) is hit in the opposite direction: `Z1_NO_UCR_Ar` 2.18 instead of 1.81 for the 78-residue test protein.
  - Whole-protein means move little: `IP_NO_PRT_Ar` -0.06 for the 78-residue test protein.
- **Workaround today:** supply the corrected columns as custom properties (`pdc_run(properties = ...)`), which the engine treats like built-in ones; the test above does exactly this.
- **Resolution:** exchange the two rows in `IndexTools`, SM-4 and the help for `IP`, `Pa`, `Pb`, `Z1`-`Z3`; check `Pt`, `ECI` and `ISA` against Levitt 1978 and Collantes and Dunn 1995 first. Published models that use these properties would have to be recalculated and retrained; descriptors under the old values can only be reproduced with the old table.

### D024 - Geometric mean of negative values
- **Source:** SI Table SM-7: the Nth root of the product; undefined for a negative product and even N.
- **Engine:** the Nth root of the absolute product with the sign of the product: -1.98 for -3, -1, 0, 2, 5, -2 with the zero skipped but counted (N = 6). Observed in one probe, not pinned by a test.
- **Type:** ambiguous source. **Impact:** `G` of signed indices.

### D026 - `-9999` is both a number and the code for undefined
- **Source:** help *User properties* gives no restriction on residue values; help *Basic environment* mentions -9999 only as the output for a missing mean.
- **Engine:** a residue whose custom property value is -9999 is left out of the sums but still counted in the mean: `AC` with A = 1 and C = -9999 gives `N1` = 1.000 and `Ar` = 0.500. In the other direction, a calculated result of exactly -9999 (three residues of -3333, `N1`) is printed as `-9999`, like an undefined value, although other large numbers get decimals and separators (`-3,333.000`). `[R]`
- **Type:** undocumented. **Impact:** wrong values without a message for such custom properties; built-in properties are not affected by the first part.
- **Resolution:** document it, or use a separate code such as `NaN`. The package refuses -9999 as a property value and documents the ambiguity of results.

### D028 - `GR` keeps x when the neighbours sum to exactly 1
- **Source:** SI Table SM-10: x_i (x_{i-k} + x_{i+k}) / (k N).
- **Engine:** the engine decides whether a residue had a neighbour at distance k by comparing the product with the unmodified value. When the neighbours sum to exactly 1 the product equals x_i, and the residue is treated as having no neighbour: x_i is kept, undivided. `Pt` of KPAVNQIIQPVV, position 11 (neighbours 0.47 + 0.53 = 1): `GR2` gives 0.47 instead of 0.47/24. `AC` is not affected because there the result is the same either way. `[E]`
- **Type:** implementation bug. **Impact:** rare, but frequent for indices with values such as 0, 0.5, 1.
- **R engine:** reproduces it by default; the open correction `D004` (residues without neighbours) also removes it.

### D029 - `IB` next to zero values
- **Source:** SI Table SM-10 defines S_i as the sum of x over residue i and its neighbours and divides by (S_i S_j)^(1/2); it says nothing about S = 0.
- **Engine:** absolute values are summed. A pair with S = 0 contributes as if S were 1, but residues whose own S is 0 get 0 instead, except one residue beside each block of nonzero values, on the side toward the centre of the protein. Example (custom index A = 0, R = 3, divided by 3.5): `RAAAAAAA` gives 1/3, 1/3 + 1/sqrt(3), 1/sqrt(3) + 1, 0, 0, 0, 0, 0; `AARAAAAA` gives 0, 1/sqrt(3) + 1/3, 2/3, 1/3 + 1/sqrt(3), 1/sqrt(3) + 1, 0, 0, 0. An all-zero protein gives 0. `[E]`
- **Type:** undocumented; the asymmetric part is unexplained without the source code.
- **R engine:** reproduces the first example and gives 1/sqrt(3) to the first residue of the second; in `[Q]` about 0.1% of the cells differ, all `Gw(U)` with `IB` (`Gw(U)` is 0 for residues without water molecules).
- **Resolution:** author decision on the intended definition for zero sums.

### D030 - Custom range ending after the last residue
- **Source:** help *User groups* describes ranges of positions; the case of a protein shorter than the range is not described.
- **Engine:** a range whose end lies after the last residue is ignored completely, wherever it is in the group; a range that starts inside the protein and ends at its last residue is used. On a 20-residue protein, `18 0 25 0` gives an empty group (-9999), `19 0 20 0` gives two residues, and `3 0 4 0` plus `18 0 25 0` gives only positions 3-4. `[Q]`
- **Type:** undocumented. **Impact:** custom groups on proteins of different lengths.
- **R engine:** reproduces it; the open correction `D030` keeps the residues of the range up to the end of the protein.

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

### D033 - Blank chain identifiers lose the secondary structure
- **Source:** blank chain identifiers are valid PDB; nothing restricts them.
- **Engine:** with a blank chain identifier every HELIX, SHEET and TURN record is reported as "not valid for the range", so `HEX`, `SHT` and `TRN` are empty (-9999) and `RCL` holds every residue. 1UBQ with its chain blanked: `HEX`, `SHT`, `TRN` -9999, `RCL` 76 residues. Three of the 16 example structures are concerned (1FNF_10, 1FNF_9, 1RFA).
- **Type:** implementation bug. **R engine:** reads the records (D033 applied).

### D034 - Residues counted once per secondary-structure record
- **Source:** help *Topographic groups*: `SHT` holds "all residues in beta sheet conformation", and so on.
- **Engine:** a group is the concatenation of the ranges of its records, so a strand listed in two sheets (closing strands of barrels) and overlapping turns count twice: 1UBQ has 36 `TRN` members for 19 residues, 1CSP 51 `SHT` members for 33 residues. A record whose first or last residue does not exist is skipped with an `ERROR`. A digit chain identifier is read as part of the residue number in HELIX records (1LMB_red: "not valid for the range 49 - 423").
- **Type:** implementation bug (multiple counting); undocumented record handling. **R engine:** counts each residue once (D034 applied).

### D035 - Torsion-angle classes and their weights
- **Source:** help *Torsion angles*: helix phi -87 to -27, psi -77 to -17; sheet phi -159 to -99, psi 94 to 154; irregular phi below -159 or over -27, psi 15 to 94 or below -77. Each class index is delta_i * w_i.
- **Engine:** the irregular class is every angle that is neither helix nor sheet, including the gaps the help leaves (phi -99 to -87; psi -17 to 15 and above 154). The residue without the angle (first residue for phi, last for psi; value 0) is in no class. The weight is the product over the two residues that define the angle: w_{i-1} w_i for phi, w_i w_{i+1} for psi. 1BNI: `wPsiS(Mw)` 519,418 and `wPhiH(HP)` -45.27 are reproduced exactly by these rules. `[S]` = test-r-structure.R
- **Type:** documentation differs from the engine. **R engine:** follows the engine; the author decides which definition is intended.

### D036 - `wCO` without sequence separation; project and IDL disagree
- **Source:** help *wCO*: the image formula is w_ij delta_ij summed over j, divided by N times the number of contacts; the text and the original definition (Plaxco 1998) weight each contact with its sequence separation.
- **Engine:** IDL runs follow the image: `wCO(None)_NO_PRT_N1` of 1UBQ is 1/76 exactly, i.e. 1/N for every protein, which carries no information. `wCO(Mw)` gives 176.2 in IDL but 0 in a project run, for every weight including `None`.
- **Type:** implementation bug (project) and probable formula error. **R engine:** the image formula (IDL values, exact for three proteins and three weights); the open correction `D036` weights each contact by |i − j| as in Plaxco's definition, which equals `wCO(TopDist)` (D053). The project value 0 is not reproduced. Pending author decision.

### D037 - Weights and modifiers of 3D indices
- **Source:** help pages of the contact indices: the weight is the product of any property-based index of the two residues, or 1.
- **Engine:** the accepted weights are `Mw`, `HP`, `IP`, `ECI`, `L1-9`, `Z1`-`Z3`, `ISA`, `Xi`, `DHf`, `Ap`, `NumAtoms`, `TopDist`, `Psi`, `Phi`, `None`; `Pa`, `Pb`, `Pt`, TAE and custom properties are refused ("The weight ... is not defined in this ProtDCal version"). The weight `Ap` is not the property `Ap`: `wNc(Ap)` of 1UBQ is 158,744,715 for 151 contacts. A contact-type index with a modifier (`wNc(None)_AC2_PRT_N1`) throws `NullPointerException` and the protein is lost; per-residue 3D indices (`A`, `HBd`, `Phi`, `DGel`) accept modifiers. In IDL runs, `INT`/`SUP` fail ("Error creating the groups", empty row) unless a tag with an area index or a secondary-structure group precedes them; `INT5` is relabelled `INT5.0`.
- **Type:** undocumented restrictions and implementation bugs. **R engine:** accepts every property as weight and every modifier on every index (no 4.0 counterpart); the meaning of `Ap`, `NumAtoms` and `TopDist` as weights is being established (R08).

### D038 - Accessible areas larger than a numerical surface with the same radii
- **Source:** help *A*: solvent accessible surface area of each residue; no algorithm, radii or probe given.
- **Engine:** on atoms 50 A apart (each fully exposed) the area is exactly 4 pi (r + 1.4)^2 with r = 1.9 for carbon, 1.7 for N and for the carbonyl-type carbons (backbone `C`, `ARG CZ`, `ASN CG`, `ASP CG`, `GLN CD`, `GLU CD`), 1.8 for S and `TYR CZ`, 1.4 for O, plus one hydrogen of radius 1.2 per residue placed from N along the C=O vector of the previous residue (not normalized). In folded proteins the totals are larger than a numerical surface (icosahedral tessellation, 642 points) with the same atoms: 1UBQ 5224.2 against 4795, 1CSP 4714.9 against 4398, 1SHG 4286.9 against 3883, 1N88 6847.2 against 6356. The excess is concentrated in exposed residues; no tested variant (hydrogen position, burial radius, neighbour cut-off, exclusions within a residue or between neighbours, tessellation level) reproduces it. `[S]`
- **Per residue (4.5 residue table, `[A]`):** of 404 residues of 1UBQ, 1CSP, 1SHG, 1N88 and 1BNI_A, 76 have exactly the area of the numerical surface, 291 are larger in the JAR (median excess 5 %, 90th percentile 32 %, maximum +173 %; 1UBQ ALA46 131.0 against 69.7 Å², GLU24 171.8 against 114.7) and 35 are smaller by at most 1.6 Å². The excess is therefore not a scale factor: some atoms of some residues are buried less, as if a few neighbouring atoms did not occlude them. On 1UBQ, none of these variants reproduces the residue areas: neighbour cell lists of 2.8-4.0 A from the origin or from the minimum, floor or truncation (as a too-small neighbour search in CDK's `NumericalSurface` would do); six placements of the amide hydrogen (own, previous or next carbonyl, unit or full vector, bisector, none); occluders limited to residues whose C-alpha atoms or centroids are within 6-12 A; occluders without the residues i − 1, i + 1 or both (both gives 129.6 for ALA46 but doubles the total). Indices that use only the residue values of other indices, not the areas, agree per residue (`W(F)`, `Gw(F)`, `wSp` except three residues near the threshold).
- **Type:** undocumented. **R engine:** uses the standard numerical surface; values agree exactly for isolated atoms and residues and approximately (−7 to −10 % in `A`) for proteins. Groups `INT`/`SUP` and `wSp` follow from the relative area and agree when no residue lies close to the threshold (1UBQ, 1CSP, 1SHG at 5 %). With the source code, the occluder selection of the JAR's surface routine is the first thing to read.

### D039 - Sign of `DA` and `DAnp`; hydrogens in the non-polar area
- **Source:** help *DA*: "the difference between the parametric area of a residue in a fully exposed protein state and the area of this residue in a folded state", i.e. A(U) − A(F); *DAnp*: the same for the non-polar area, "area of all atoms but nitrogen and oxygen".
- **Engine:** `DA` = A(F) − A(U) and `DAnp` = Anp(F) − Anp(U): negative for buried residues, positive for isolated ones. A(U) is the table of 20 residue areas (`pdc_area_unfolded`, exact for G, A, S, C, K). The added amide hydrogen counts as polar: with the hydrogen among the non-polar atoms, the polar area implied by the JAR's `DA` − `DAnp` of 1CSP would be negative. The non-polar unfolded areas, derived from isolated residues, are in `pdc_area_unfolded_np`. `[S]`
- **Type:** documentation differs (sign; definition of non-polar). **R engine:** the 4.0 sign; the open correction `D039` gives the documented sign. Pending author decision.

### D040 - `SUP<p>` holds the internal residues
- **Source:** help *Topographic groups*: `INT` "all internal residues", `SUP` "all superficial residues"; parameter `area` "cutoff of surface area percent".
- **Engine:** `INT<p>` holds the residues whose area is at most p % of their unfolded area (1UBQ: 15 residues at 5 %, 24 at 25 %, 45 at 50 %, 61 at 75 %). `SUP<p>`, run alone, gives the same counts. `wSp(None)` counts the residues above `area` % (61 for 1UBQ), the complement of `INT`. `[S]`
- **Type:** implementation bug. **R engine:** `SUP<p>` = the residues above p %, consistent with `wSp` (D040 applied).

### D041 - Several `INT`/`SUP` tags in one IDL run share one group
- **Engine:** an IDL with `one_NO_SUP5.0_N1`, `one_NO_SUP25.0_N1`, ... `one_NO_INT95.0_N1` gives one and the same value in every column (65 for 1UBQ, a count that none of the tags gives alone). Each tag alone gives the counts in D040. `[S]`
- **Type:** implementation bug (group cache keyed without the parameter, presumably). **R engine:** each tag is computed on its own; runs with several thresholds therefore differ from 4.0.

### D042 - `kw` of `DGw` is 0.295857, not 0.459179
- **Source:** help *Table of parameters of thermodynamics indices*: kw = 0.459179 for the index `DGw`.
- **Engine:** `DGw` / (`Gw(F)` − `Gw(U)`) = 0.295857 to 15 digits for the `N1` of 1UBQ, 1CSP and 1SHG; DGw_i = 0.295857 (Gw(F)_i − Gw(U)_i) reproduces every invariant. `[S]`
- **Type:** documentation differs (either value may be the intended one). **R engine:** 0.295857. Pending author decision.

### D043 - `W(F)` and `Gw(F)` are 0 for internal residues
- **Source:** help *W(F)*: W(F)_i = Σ_j δ^ng_ij δ^s_j N^w_j, with δ^ng_ij = 1 if residue j lies within 9.4 A of residue i and δ^s_j = 1 if j is superficial, "its accessible surface area is different than cero".
- **Engine:** the distance is between C-alpha atoms, at most `dHSG` (between 9.3 and 9.5 A for the default 9.4), the residue itself included; "superficial" means an area above `area` % of the unfolded area (the complement of `INT`), and the factor applies to i as well: an internal residue gets W(F) = 0 and Gw(F) = 0. These rules reproduce `W(F)` (`N1`, `N2`, `MX`, `MN`, `V`) of 1UBQ, 1CSP and 1SHG exactly; synthetic two-residue structures fix the distance and the atom. `[S]`
- **Type:** undocumented (δ^s_i, the threshold, the atom). **R engine:** the 4.0 rules.

### D044 - `Gc(F)` is not calculated
- **Source:** help *Gc(F)*: Gc(F)_i = RT (N − 1) p_i ln p_i with the random-walk probability p_i of the C-alpha of residue i around the N-terminal one; 0 for the first residue.
- **Engine:** a project refuses the index ("the index Gc(F) is not defined in this ProtDCal version"); in IDL every invariant on every non-empty group is printed as 0.0 with "Error-> Gc(F) PRT N1" in the log. `[S]`
- **Type:** implementation gap. **R engine:** computes the help formula (D044 applied) (p ln p = 0 where p underflows).

### D045 - `DGel`: kel = 7.607573 and the radius of gyration
- **Source:** help *DGel*: ΔGel_i = −kel/(2 r̄²) Σ_j q_i q_j r_i r_j / r_ij, q the electronic charge index, r_i the distance of the C-alpha to the centre, r̄ "the averaged radius of the protein", pairs closer than 4 A left out; kel = 0.167777 in the table of parameters.
- **Engine:** q = `ECI`, the centre is the centroid of the C-alpha atoms, r̄² is the mean of r_i² (radius of gyration of the C-alpha atoms, not the mean radius) and kel = 7.607573 (45.343 times the table's value): this reproduces every invariant of 1UBQ, 1CSP, 1SHG, 1N88 and 1BNI to 1e-14. `[S]`
- **Type:** documentation differs. **R engine:** the 4.0 rules. Pending author decision on the intended constant.

### D046 - `DGLJ`: kLJ = 63.9809
- **Source:** help *DGLJ*: ΔGLJ_i = kLJ/2 Σ_{|j−i|>1} [(3.965/r_ij)^12 − (3.965/r_ij)^6], C-alpha distances, pairs beyond 10 A left out; kLJ = 23.043617.
- **Engine:** the same sum with kLJ = 63.9809 (2.7765 times the table's value) reproduces every invariant of five proteins to 1e-14. `[S]`
- **Type:** documentation differs. **R engine:** 63.9809. Pending author decision.

### D047 - `lnFD` divides by N - 1 - x
- **Source:** help *lnFD*: lnFD_i = −Σ_{|j−i|>1} |j−i| / d_ij³ / (N − x), x = 1 for the terminal residues and 2 for the others.
- **Engine:** the denominator is N − 1 − x; d_ij is the C-alpha distance (the help calls it topological). Exact for five proteins. `[S]`
- **Type:** documentation differs. **R engine:** N − 1 − x; the open correction `D047` gives the help's N − x. Pending author decision.

### D048 - `wDHBd`: more buried backbone atoms than a standard surface gives
- **Source:** help *wDHBd*: ΔHbd_i = ω_i (δ_N + δ_O), δ_X = 0.5 when the backbone atom X has no accessible area and no hydrogen bond.
- **Engine:** `wDHBd(None)` `N1` is 19.5, 20, 15.5 and 30.5 for 1UBQ, 1CSP, 1SHG and 1N88; the help's rule with the hydrogen bonds of `HBd` (exact) and a standard numerical surface gives 10, 12.5, 10.5 and 25.5, although the JAR's areas are larger overall (D038). No variant tried (area threshold, bonds of either kind) fits. `HBd` places the amide hydrogen 1 A from N, whereas the surface calculation places it at the full C=O vector (D038). `[S]`
- **Per residue (4.5 residue table, `[A]`):** 62-75 % of the residues of the five chain-A structures agree; the others differ by ±0.5 (95 residues +0.5 and 28 −0.5 in the JAR, one −1), i.e. by one backbone atom, in both directions, although the JAR's areas are mostly larger. The atom-level burial rule of `wDHBd` is therefore not the area of D038 either.
- **Type:** undocumented, follows D038. **R engine:** the help's rule with its own areas; approximate.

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
- **Type:** documentation differs; the formulas of `DGpack`, `DGHBd`, `ln(kf)` in 4.0 are unknown without the source code. **R engine:** `DGconf` and `DGwat` with the 4.0 constants (`DGwat` approximate through the areas, D038); `DGHBd` as in the help; `DGpack`, `DGscr`, `DGfold` and `ln(kf)` as in the help (ln kf is then usually undefined). Author decision needed: the intended formulas and constants.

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
- **Type:** implementation bug. **R engine:** computes the help formula (D052 applied).

### D053 - Weights `Ap`, `NumAtoms`, `Psi`, `Phi` undocumented
- **Source:** help pages of the contact indices: weights are residue properties or 1.
- **Engine:** besides properties, the JAR accepts `TopDist`, `Ap`, `NumAtoms`, `Psi` and `Phi` (D037). `TopDist` is the sequence separation |i − j| of the pair (exact for `wNc`, `wCO`, `wLCO`, `wCTP`, `wCLQ`, `wFLC`, `wNLC`); `wCO(TopDist)` is therefore Plaxco's contact order (compare D036). In `wR2`, `TopDist` acts as some per-residue weight that is neither i, i − 1 nor the distance to the middle of the chain. `Ap` behaves like a per-residue weight of about 1,000 (1UBQ `wNc(Ap)` 158,744,715 for 151 contacts), not the property `Ap` nor the area of the isolated residue; `NumAtoms` is close to, but not exactly, the number of atoms of each residue with hydrogens; `Psi` and `Phi` leave `wR2` unchanged and are neither products, sums nor differences of the angles in contact sums. `[S]`
- **Type:** undocumented. **R engine:** accepts `TopDist` for pair-weighted indices and refuses `Ap` (as a weight), `NumAtoms`, `Psi`, `Phi`; every residue property, TAE and custom property is accepted as a weight.

### D054 - 4.5 residue table: unmodified values, every column labelled `_NO`
- **Source:** help *Getting started* and *Output of the calculation*: `[name]_AA.txt` stores "all the descriptors for each residue of each protein"; its lines start with "PDB CN RES NUM" followed by "the indices that were calculated". The release notes of 4.5: the residue output "can now be obtained by executing ProtDCal from the command line interface".
- **Engine (4.5, command line):** the columns are the residue values of the indices **without their modifier**, each labelled `<index>_NO`: for `HP_AC2`, `HP_GR1`, `HP_KH3`, `HP_IB` and `HP_ES` the column is `HP_NO` and equals the unmodified values (22-residue sequence; the R engine's modified values differ). In IDL runs consecutive tags of the same index share one column and non-consecutive ones repeat it (`Mw_NO_PRT_N1`, `HP_NO_PRT_N1`, `Mw_AC2_PRT_N1` give `Mw_NO`, `HP_NO`, `Mw_NO`); projects give one column per index. FASTA residues are named with chain `A`. The banner and header end in `\n`, the rows in `\r\n`. NATIVE_CONTRACT.md section 13.
- **Type:** documentation differs: the residue values of modified descriptors are not in the file, and a label does not say which tag a column belongs to. Whether the GUI writes modified values could not be tested (the package runs the command line only).
- **Package:** the wrapper checks that the residue table is complete but does not return it.

### D055 - 4.5: `Gc(F)` in an IDL stops the residue table
- **Engine (4.5):** an IDL containing `Gc(F)` throws `NullPointerException` at `OutputWriterSpecific.printAALine` (line 337) for every protein: the residue table stops after its header, the log fills with stack traces, while the protein table is complete (with the 0.0 values of D044), the success banner is printed and the status is 0. 4.0 wrote no residue table and ran without the exception.
- **Type:** implementation bug, new in 4.5 (the residue writer has no value for an index that is not calculated, D044). **Package:** the wrapper refuses `Gc(F)` and would refuse the run (messages in the log, incomplete residue table).

### D022 - Residue-type groups accept few operators
- **Source:** any index, group and operator can be combined (Paper pp. 5-6).
- **Engine:** for an unmodified built-in index, residue-type groups give only `N1`-`N3`; other requests vanish without a message. Exceptions: `W(U)`, custom properties and `ES` accept every operator. `Gw(U)` additionally gives nothing for ALA, CYS, GLY, ILE, LEU, MET, PHE, PRO, VAL, `ALR` and `UFR`. `[X]` and test-jar-native-plan.R, which checks all 26,496 combinations of 18 indices.
- **Type:** undocumented. Deliberate: the JAR contains explicit lists of restricted indices and operators (`Environment.restrictedIDX2DNames`, `restrictedProcInvNames`), presumably because the values are constant within one residue type.
- **Refined (R engine work, IDL and projects):** the restriction concerns only the modifier `NO` and the 15 property indices plus `Gs(U)`. `Gw(U)`, `W(U)`, TAE and custom properties give every invariant on residue groups, and so does every index with `AC`, `GR`, `KH`, `IB` or `ES`. `Gw(U)` gives nothing at all for the residue types without water molecules and for `ALR`, `UFR`, with `NO` only. `[Q]` (test-core-project.R)
- **R engine:** calculates these combinations when asked by tag; the expansion of a project keeps them.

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
