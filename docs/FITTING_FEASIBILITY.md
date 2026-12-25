# Refitting the R engine's constants: feasibility

This report covers the fitted constants of the R engine:
`inst/constants/r-engine.yml`, the entries marked `fitted`. They were 1
(factors) and 0 (intercepts) until they were refitted for the R engine's
formulation of each term; the fits and their results are in §9. For each
constant, the report first asks three questions:

1. Which model and fit of the original work does the constant come from?
2. Which data were used, and are they available today?
3. How does the R engine's formulation differ from the one that was fitted?

Sections 1 to 8 are the feasibility analysis, written before the fits.

The source is the doctoral thesis in which the models were developed, with
its annexes:

- Y. B. Ruiz-Blanco (2015). *Desarrollo de modelos energéticos reduccionistas
  aplicados al plegamiento de proteínas globulares y su generalización en
  descriptores para proteínas.* Universidad Central "Marta Abreu" de Las
  Villas.

Equation, table and annex numbers below are the thesis's. Section numbers
written as "thesis 3.1.2" refer to the thesis. The ProtDCal article's
supporting information cites the 2013 paper for its values and gives no data
of its own, so the thesis is the only source of the fitting data.

The data are in `data-raw/fitting/`. Its README describes the files and the
scripts that fetch and check them.

## 1. Summary

| Constant (R engine) | Thesis model | Fitted there on | Target | Data today | Verdict |
|---|---|---|---|---|---|
| `klj` | eq. 14, ΔG_LJ | CD-2 (30) | GROMOS96 43B1 VdW energy (annex 6) | structures + annex 6 | **feasible** against the printed GROMOS values; better recomputed (§6, D073) |
| `kel` | eq. 12–13, ΔG_el | CD-2 (30) | GROMOS96 43B1 electrostatic energy (annex 6) | structures + annex 6 | **feasible**, same caveat |
| `ktor` | eq. 16, ΔG_tor | CD-2 (30) | GROMOS96 43B1 torsion energy (annex 6) | structures + annex 6 | **feasible but weakly determined**: R = 0.64 rests on six domain rows (§5); recompute the targets (D073) |
| `knp`, `kw` | eq. 8–11, ΔG_w | CD-1 (1151) | −ΔG_conf of the same protein (eq. 11) | structures; the target is computed by the R engine | **feasible**, needs no experimental data |
| `dgfold_w1`, `dgfold_w2`, `dgfold_w3` | eq. 1, ΔG_f | CD-2 (30); external CD-3 (63) | experimental ΔG_f (annexes 7, 10) | structures + annexes 7, 10 | **feasible**; 30 points for 3 constants: validate on CD-3 |
| `lnkf` (4 values) | eq. 36, ln k_f | CD-4 (79); external CD-5 (17) | experimental ln k_f (annexes 3, 4) | structures + annexes 3, 4 | **feasible** once the formulation is chosen (D069) |
| `dgscr_pack` | eq. 37, ΔG_scr | not fitted: it is ω_H of eq. 1 | decoy discrimination (CD-6, CD-7) | decoy sets downloaded | **derivable** from eq. 1; can be tuned on the decoys (D070) |

The following constants are not fitted in the thesis and stay as they are:

- `kconf` (2.08 RT, eq. 7);
- the hydrogen-bond penalties c_N 2.931 and c_O 11.724 kJ/mol (eq. 15, taken from ab initio energies);
- `psi_weight` 0.256 (Thukral et al.);
- the contact criteria 4/6.4;
- σ 3.965 Å.

The reduced model (eq. 17–20) is not implemented in the R engine and is
outside the scope of the refit.

Every fit can be repeated with the data that are available:

- all 1298 PDB entries of CD-1 to CD-5 are downloaded, and all are current;
- the published targets of each fit are transcribed from the annexes;
- the two decoy sets are downloaded.

The obstacles are of three kinds:

- **Formulation:** five terms differ from what was fitted (§3). That
  difference is why the refit is needed, and it is not an obstacle to it.
- **Defects of the printed tables** (§4.3).
- **Rows that need a decision** before their structures can be used (§4.2):
  - 15 rows are domains or fragments without a residue range, and 4 CD-4
    rows are domains of the deposited chain (D068);
  - 235 rows carry modified residues (D072).

## 2. Fitting order

The constants depend on each other through the composite terms (header of
the constants file; `docs/tables/composites.Rmd`). The thesis fits them in
this order, and the refit should follow it:

1. **Base energies against a force field:** `klj`, `kel`, `ktor`, each by a
   one-parameter regression through the origin on CD-2. The three are
   independent of one another.
2. **Hydrophobic effect:** `knp` and `kw` by a two-parameter regression
   through the origin of ΔG_conf on the area term and the water term (eq.
   11) on CD-1. This step uses only R engine quantities and does not depend
   on step 1.
3. **Stability:** `dgfold_w1`, `dgfold_w2` (and `dgfold_w3`, if an intercept
   is kept, D071) on the CD-2 experimental ΔG_f, with the constants of steps
   1 and 2 in place. The fit is validated by leave-one-out and on CD-3.
4. **Folding rate:** the four `lnkf` values on CD-4 with the constants of
   step 1 (and step 2, if the chosen formulation uses ΔG_w). Validated by
   leave-one-out and on CD-5.
5. **Decoy discrimination:** `dgscr_pack` set from step 3 (D070). It is then
   checked on CD-6 and CD-7 against Table 3.5 (RMSD of the selected model:
   I-TASSER 5.93 Å, ROSETTA 7.5 Å).

## 3. Models, published fits and the R engine's formulation

### 3.1 General stability model (eq. 1, thesis 3.1 and 3.2)

**Thesis:**

- ΔG_f = ω_H ΔG_cp + ω_S (ΔG_w + ΔG_conf), with ΔG_cp = ΔG_el + ΔG_VdW + ΔG_tor + ΔG_HBd.
- Fitted through the origin on CD-2: ω_H = 0.01024, ω_S = −0.08016, R = 0.73.
- Refitting annex 7 by least squares through the origin returns 0.01024 and −0.08015 (R = 0.77). The annex is therefore complete and consistent with the published fit.

**R engine:**

- DGfold = w1 DGpack + w2 (DGconf + DGwat) + w3.
- DGpack is ΣDGLJ + ΣDGel + ΣDGtor + DGHBd, which is ΔG_cp.
- The thesis has no intercept. The ProtDCal help has one (w3 = 10.21), with other weights (0.0899, 0.2838) that have no documented fit.

**Deviation:** none in the form. The weights change because every term
inside changes scale (§3.3–3.6).

### 3.2 Conformational free energy (eq. 3–7, thesis 3.1.1)

- **Thesis:** ΔG_conf = 2.08 RT N_eff. A pair is in contact when |j − i| / d_ij ≥ 4 / 6.4.
- **R engine:** `kconf` = 5.15456 (2.08 × 2.47815) times the same count.
- **Reproduction:** the R engine's DGconf equals annex 7 (§5). Not fitted.

### 3.3 Hydrophobic effect (eq. 8–11, thesis 3.1.2)

**Thesis:**

- ΔG_w = k_np ΔA_np − RT k_p Σ δ_i^S γ_i, with γ_i = ln[C(g_i^F, N_i^w) / C(g_i^U, N_i^w)].
- g_i counts the water molecules of residue i and of its neighbours within 9.4 Å.
- δ^S marks residues whose accessible area exceeds 5 % of the area in the extended state (AAD-max, Table 3.1).
- The constants are fitted by imposing ΔG_w = −ΔG_conf (eq. 11), a linear regression on CD-1: k_np = 0.0452, k_p = 0.2819, R = 0.99, σ = 71.68 kJ/mol.

**R engine:**

- DGwat = knp Σ_{np+arm} DAnp + Σ DGw, with DGw = kw (Gw(F) − Gw(U)).
- The water term is the permutation form of γ. The N_w! of the binomial ratio cancels, so the two forms are the same quantity.

**Deviations:**

- The area term summed ΔA_np over the non-polar and aromatic residues only. It now sums every residue, as the thesis does (D074).
- Unfolded areas come from the R engine's own surface estimate (`data-raw/unfolded-areas.R`), not from Table 3.1.
- The surface test uses the same 5 % rule against those areas.

**Data:**

- Annex 2 lists, for every CD-1 protein, ΔG_conf and the fitted −ΔG_w. It does not list the two regressors.
- The refit therefore recomputes everything from the structures. This is possible because the target, ΔG_conf, is an R engine quantity that equals the thesis's (§5).
- The refit needs no experimental value.

**Other published values,** none with documented data:

| Source | k_np | k_p |
|---|---|---|
| ProtDCal article SI | 0.054262 | 0.162562 |
| ProtDCal 4.5 code | 0.078953 | 0.295857 |
| ProtDCal help | 0.074095 | 0.459179 |

### 3.4 Electrostatics (eq. 12–13, thesis 3.1.3)

**Thesis:**

- ΔG_el = −k_el Σ_{j>i+1} (r_i r_j / r̄²) q_i q_j / r_ij, with ECI charges q.
- k_el = 7.608 is fitted to the GROMOS96 43B1 electrostatic energy (Swiss-PdbViewer) on CD-2, R = 0.75.

**R engine:** the same sum with ⟨r²⟩, the mean of the squared radii. Pairs
closer than 4 Å are left out.

**Deviation:** the thesis text defines r̄² as the square of the mean radius,
not the mean of the squares. The 4 Å exclusion is not in the thesis.

**Reproduction:** annex 6's unscaled ΔG_el, column "raw", is reproduced
(§5). The annex's fitted column is exactly k_el × the unscaled one.

### 3.5 Van der Waals (eq. 14, thesis 3.1.4)

**Thesis:**

- ΔG_LJ is a Cα Lennard-Jones term with σ = 3.965 Å, truncated at 10 Å.
- k_LJ = 63.981 is fitted to the GROMOS96 43B1 VdW energy on CD-2, R = 0.98.

**R engine:** the same form (`klj`, `sigma`, `cutoff`, `min_separation`).

**Reproduction:** ΣDGLJ × 63.981 reproduces annex 6's fitted column.

**Table defect:** annex 6's unscaled VdW column is not consistent with its
fitted column. The ratio is 22–29, not 63.981 (§4.3).

### 3.6 Hydrogen-bond deficit (eq. 15, thesis 3.1.5)

**Thesis:**

- ΔG_HBd = c_N Σ δ^N + c_O Σ δ^O, counting buried backbone N and O atoms without a backbone hydrogen bond.
- An atom is buried at zero accessible area.
- c_N = 2.931 and c_O = 11.724 kJ/mol come from MP2 dimer enthalpies (Dixon et al.). They are not fitted.

**R engine:** the same penalties (`energy_n`, `energy_o`). The differences
are in the counting:

- an atom counts as buried below 0.01 Å² of accessible area;
- prolines are left out of the N count;
- every bond of the residue is searched (D048, D064).

**Deviation:** the counts differ substantially from annex 7 (§5). The cause
is the bond search, not the burial threshold:

- **Threshold.** Counting atoms below 10⁻⁹ Å² instead of 0.01 Å² gives the
  same counts on all 24 CD-2 chains. The smallest non-zero area of a
  tessellated atom is far above 0.01 Å², so the threshold only means
  "exactly zero". Raising it to 1 or 5 Å² does not reproduce annex 7 (r 0.67
  and 0.62).
- **Geometry.** Thesis Figure 3.1 states the R engine's criteria
  (H···O < 2.5 Å, N–H···O 120–180°).
- **Search.** ProtDCal's search (D048) checks the residue's own N–H and C=O
  in one loop over the partners and stops at the first bond of either kind.
  When the N–H bond is found first, as it is for most residues in helices
  and sheets, the carbonyl is never checked and counts as unbonded if it is
  buried. Reimplemented on the R engine's hydrogens and areas, that search
  reproduces annex 7: r = 0.994 (0.62 with the full search), median ratio
  0.97, 19 of 24 chains within 5 %, 4 exact. The rest comes from the amide
  hydrogens (D056) and the surface (D038).

The thesis's ΔG_HBd therefore counted, at four times the N–H penalty, most
buried carbonyls that do have a bond. The R engine's count is the one the
model describes. ΔG_HBd is the largest positive term of ΔG_cp, so the
correction moves `dgfold_w1` and `dgscr_pack` most; the refit absorbs it.

### 3.7 Backbone torsion (eq. 16, thesis 3.1.6)

**Thesis:**

- ΔG_tor sums cosine terms in φ and ψ, with ψ weighted by 0.256.
- k_tor = 1.219 is fitted to the GROMOS96 torsion energy on CD-2, R = 0.64.

**R engine:** the same form (`ktor`, `psi_weight`, helix and sheet ranges).

**Reproduction:** ΣDGtor reproduces annex 6's unscaled column, and the
fitted column is exactly k_tor × the unscaled one.

### 3.8 Reduced stability model (eq. 17–20, thesis 3.2)

**Thesis:**

- ΔG_f = β1 ΔA − β2 Σ C_i q_i q̄_i + β3 (ΔG_conf + ΔG_w).
- Published β = 0.0015, 0.2417, −0.0146; R = 0.81, LOO Q² = 0.59.
- External validation on CD-3: R = 0.74 after six outliers are removed (annex 10 flags them).

**R engine:** not implemented, so there is nothing to fit.

**Table defect:** annex 8's predictions are not reproduced with the
published β (§4.3).

### 3.9 Folding rate (eq. 21–36, thesis 3.3)

**Thesis:**

- Eq. 36: ln k_f = ε1 ln ΔG_s + ε2 ln L0 + ε3 ln(1/F_D − 1) + ε4.
- ε = 6.76, −13.31, −416.92, 29.67, fitted on CD-4: R = 0.88, LOO 0.86.
- External validation on CD-5: R = 0.74.
- ΔG_s is the enthalpic part of the reduced model: ΔG_conf + β1 ΔA + β2 Σ C q q̄, to within 1–2 % on annex 3.
- F_D is the degree of compaction.

**What the tables use:** annex 3 lists −ln F_D × 100. The predictions in the
annex are reproduced, for 72 of 79 rows, with ε3 × (−ln F_D) in place of
ε3 ln(1/F_D − 1). Read literally, eq. 36 gives values near 1700 for 1ADW.

**R engine (from the ProtDCal help):**

- ln(kf) = a1 ln(DGconf + ΣDGLJ + ΣDGel + ΣDGtor) + a2 ln N + a3 ln Σ_i exp(lnFD_i) + a4.
- The energy is ΔG_conf plus the full contact energy, instead of the reduced model's area and charge terms.
- The compaction enters as the log of a sum over residues. The thesis uses the mean of −ln F_D.

**Deviation:** large, in two of the three regressors. The R engine's per
residue lnFD is the thesis's quantity: its mean reproduces annex 3 for 1UBQ
(§5). Deciding which formulation to refit is D069.

**Data:**

- Annex 3: 45 two-state and 34 multi-state proteins.
- Annex 4: 17 proteins.
- Both list observed ln k_f, so the refit is possible with any formulation.

### 3.10 Decoy discrimination function (eq. 37, thesis 3.4)

**Thesis:**

- ΔG_scr = ΔG_w + ω_H ΔG_cp, reusing ω_H from eq. 1. It is not fitted separately.
- It is validated by the RMSD of the lowest-scoring model in CD-6 and CD-7 (Table 3.5).

**R engine:** DGscr = DGwat + dgscr_pack DGpack.

**Deviation:** eq. 37 does not carry ω_S on ΔG_w. With eq. 1 refitted,
`dgscr_pack` is either w1 (literal eq. 37) or w1 / w2 (eq. 1 divided by ω_S,
which keeps the ratio of the two terms). This choice is D070.

### 3.11 Not used for fitting

None of the following fits a constant of the R engine:

- CD-8: CASP-ROLL dynamic sampling, 21 targets.
- CD-9: 874 proteins, used for the PCA of the descriptors.
- CD-10 and CD-11: N-glycosylation segments.

## 4. Datasets

### 4.1 Sources and what was fetched

| Set | Size | Used for | Source in the thesis | Fetched |
|---|---|---|---|---|
| CD-1 | 1151 | eq. 11 | PISCES-like selection: monomers, 50–1000 residues, ≤ 2.0 Å, ≤ 30 % identity (annex 2) | 1151 X-ray entries, all single-chain |
| CD-2 | 30 | eq. 1, 12–16, 17 | ΔG_f at Maxwell et al. standard conditions (annexes 6–8) | 27 PDB entries for 30 rows (3 entries split into domains) |
| CD-3 | 63 | external, eq. 1 and 17 | ProTherm, near-standard conditions (annex 10) | 63 |
| CD-4 | 79 | eq. 36 | Ouyang and Liang 2008 (annex 3) | 74 PDB entries for 79 rows |
| CD-5 | 17 | external, eq. 36 | KineticDB (annex 4) | 17 |
| CD-6 | 7440 decoys, 62 proteins | eq. 37 check | ROSETTA (Tsai et al. 2003) | Rosetta all-atom decoy set (Das et al. 2007), Zenodo doi:10.5281/zenodo.48780, CC0: 100 low-score plus 20 first decoys per protein for 62 proteins, which is 7440 |
| CD-7 | 24706 decoys, 56 proteins | eq. 37 check | I-TASSER decoy set II (Zhang and Zhang 2010) | Zhang lab decoy set II: 56 proteins, with natives |

Structures come from RCSB, unchanged and compressed (`structures/raw/`, 74
MB):

- 1298 entries cover the 1340 rows;
- all are current;
- all are in PDB format;
- `structures/manifest.csv` records their SHA-256.

The decoys take about 520 MB (`structures/decoys/`) and are not unpacked.
These folders are git-ignored. The scripts fetch them again.

### 4.2 Matching rows to chains

`check-structures.R` matches each row to one chain (`structures/entries.csv`).
It drops residues that have no Cα, because the distance terms need one per
residue, and writes chain files to `structures/chains/`.

Status of the rows:

| Status | CD-1 | CD-2 | CD-3 | CD-4 | CD-5 |
|---|---|---|---|---|---|
| ok: one chain matches the thesis length within ±2 | 1151 | 18 | 59 | 67 | 16 |
| length: differs by more than 2 | 0 | 5 | 4 | 3 | 0 |
| first chain: chain chosen without a length match | 0 | 1 | 0 | 1 | 0 |
| segment: a domain or fragment of the chain, range not given | 0 | 6 | 0 | 8 | 1 |

**Segments** (D068). The thesis gives the length of these rows, not their
residue range:

- 1DIV_N and 1DIV_C (56 and 92 or 93 residues of 149);
- 1FNF_9 and 1FNF_10 (fibronectin repeats 9 and 10 of a 7–10 fragment, residues 1142–1509);
- 1PHP_N and 1PHP_C (175 and 219 of 394);
- 1PGB_AB and 1PGB_B (56 and 16 residues: a β-hairpin peptide);
- 1RLQ_A (the SH3 domain is chain C of the file).

Ranges can be proposed from the domain boundaries, for example 1PHP 1–175 and
176–394, or 1DIV 1–56 for its N-terminal domain. The user must confirm them.

For the CD-2 rows, the annexes also allow a check. Since ΔG_conf, ΔG_tor and
ΔG_LJ are reproduced exactly on whole chains (§5), the window of the stated
length whose terms match annexes 6 and 7 identifies the range the thesis
used. The CD-4 domains can be checked the same way against −ln F_D in annex
3.

**Lengths:**

- In CD-4, 1FMK (57 of 437 residues: an SH3 domain), 1PIN (32 of 153: the WW domain) and 2PTL (62 of 78) are also domains of the deposited chain.
- 1HNG (95 of 175) is the first domain of rat CD2.
- The rest differ by 3–6 residues. These are not a problem: the thesis's
  values are reproduced on the deposited chain (§5), so its length is that
  of the construct. Examples are 1AEY 58/62, 1SHG 57/62, 1RIS 97/101, 1FKF 107/110, 1SCE 97/113 (chain C has 111), and in CD-3 1LVE, 1MAX, 1TGN and 2IMM, which are longer by 3–6.
- 1LMB (λ repressor) uses chain 3 (87 residues for 80).

**Modified residues:**

- 235 rows carry modified amino acids as HETATM records: 227 in CD-1, 6 in CD-3, 1 each in CD-4 and CD-5.
- 189 of them are selenomethionine (MSE). The others are PCA, MLY, CSO, SEP, OCS and a few more.
- The R engine reads ATOM records only, so these residues are gaps in the chain.
- Converting MSE to MET, and the common modifications to their parent residue, keeps the chain whole. This is D072.

**Other properties:**

- Five rows (four in CD-1, one in CD-4) have one or two residues without a Cα.
- 74 rows of CD-2 to CD-5 are NMR ensembles. The first model is used, as the reader does.

### 4.3 Defects of the printed tables

These defects are kept as printed in the CSV files and recorded in the
README:

- **Annex 3:** for the last seven rows (2CI2 to 3CHY), the predicted and leave-one-out columns are shifted up by one row. The observed ln k_f and the terms are correct.
- **Annex 6:** the unscaled VdW column is inconsistent with its fitted column (ratios 22–29 instead of 63.981). The torsion and electrostatic columns scale exactly. The GROMOS column itself is usable.
- **Annex 6:** the PDF layout separates the PDB IDs from their rows. The IDs follow the order of annex 7.
- **Annex 8:** the predicted ΔG_f does not follow from the published β1–β3. A regression on the annex gives about 0.00135, 0.394 and −0.0256, with residuals up to 3 kJ/mol. This is not needed for the refit.
- **Annex 3:** the ln(1/F_D − 1) of eq. 36 versus −ln F_D in the table (§3.9).

## 5. Reproduction with the R engine (constants at 1, no fit)

The R engine was run on the chain files with every fitted constant at its
current value (1, intercepts 0), and its terms were compared with the
annexes. The comparisons reproduce existing quantities; nothing is fitted.

Columns of the table:

- **n**: number of proteins compared.
- **r**: Pearson correlation.
- **ratio**: the median of annex value / R engine value. It is 1 when the
  R engine reproduces the annex quantity, or the published constant when the
  annex column is scaled.
- **largest deviation**: the largest relative deviation of a single ratio
  from that median.

CD-2 rows (24 of 30; the six domain rows of 1DIV, 1FNF and 1PHP wait for
D068):

| R engine term | Annex column | n | r | ratio | largest deviation |
|---|---|---|---|---|---|
| DGconf | 7, ΔG_conf | 24 | 0.998 | 1.000 | 9 % (1LMB), else ≤ 6 % |
| ΣDGtor | 6, unscaled torsion | 24 | 0.998 | 1.000 | 8 % (1LMB) |
| ΣDGel | 6, unscaled electrostatics | 24 | 0.9995 | 1.005 | 9 % |
| ΣDGLJ | 6, fitted VdW | 24 | 0.999 | 63.98 (k_LJ) | 7 % (1LMB) |
| ΣDGtor | 6, GROMOS torsion | 24 | 0.15 | 1.12 | — |
| ΣDGel | 6, GROMOS electrostatics | 24 | 0.83 | 10.0 | — |
| ΣDGLJ | 6, GROMOS VdW | 24 | 0.956 | 63.6 | — |
| DGHBd | 7, ΔG_HBd | 24 | 0.62 | 2.34 | ratio 1.4–6.3 |
| ΣDA | 8, ΔA | 24 | 0.976 | 0.588 | 19 % |
| Σ_{np+arm} DAnp | 7, ΔG_w | 24 | 0.993 | — | — |
| ΣDGw (kw = 1) | 7, ΔG_w | 24 | 0.77 | — | — |

CD-4 (65 of 79 rows; left out are the 10 segment rows and the domain rows
1FMK, 1HNG, 1PIN and 2PTL):

| R engine term | Annex column | n | r | ratio | largest deviation |
|---|---|---|---|---|---|
| mean lnFD | 3, −ln F_D × 100 | 65 | −0.998 | −100.0 | 64 rows within 3 %; the other is 1BRS (probably another chain of the entry) |

CD-1 (1151 proteins):

| R engine term | Annex column | n | r | Within 0.5 % | Within 2 % |
|---|---|---|---|---|---|
| DGconf | 2, ΔG_conf | 1151 | 0.9994 | 858 | 1066 |

On CD-1, the two regressors of eq. 11 both correlate with the target
ΔG_conf:

- the area term Σ_{np+arm} DAnp, r = −0.99;
- the water term ΣDGw, r = −0.55.

The two regressors correlate with each other at r = 0.51, so both
coefficients can be estimated.

Also on CD-1, the proteins without modified residues reproduce better than
those with them: 736 of 924 within 0.5 %, against 122 of 227. The remaining
deviations are consistent with modified residues dropped from the chains
(D072) and with entries re-refined since the thesis.

**What this shows:**

- The R engine computes the thesis's quantities for ΔG_conf, the unscaled
  ΔG_tor, ΔG_el and ΔG_LJ, and F_D. They are computed on the deposited
  chains, including the rows whose thesis length differs from the deposited
  one: 1AEY, 1FKF, 1RIS and 1SHG reproduce to 1.000. The thesis's lengths
  are those of the construct, not of the resolved chain. For 1UBQ:
  - DGconf 356.03, as annex 7 (356.03);
  - ΣDGtor −47.21, as the unscaled column of annex 6 (−47.21);
  - ΣDGel −68.69, against −68.74;
  - ΣDGLJ × 63.981 = −1478.3, against −1478.36;
  - mean lnFD −0.01597, which annex 3 lists as 1.60.
- Refitting annex 6 through the origin gives back the published k_tor 1.219
  and k_el 7.608. The torsion fit, however, rests on the six domain rows,
  which have the largest energies: without them, R falls from 0.64 to 0.17
  and the slope from 1.219 to 0.98. A refit of `ktor` against these 30
  values is poorly determined (D073).
- **ΔG_HBd is not reproduced.** The R engine counts 1.4 to 6.3 times fewer
  unbalanced groups than annex 7 (1UBQ: 64.4 against 298.74 kJ/mol), with r
  = 0.62. Section 3.6 traces this to ProtDCal's early-exit bond search,
  which the thesis used.
- **ΔA follows a different scale.** The R engine's |ΔA| is about 0.59 of the
  thesis's, because its unfolded areas are smaller than the AAD-max of Table
  3.1. This changes the scale of `knp`, not the feasibility of the fit.
- **ΔG_w:** annex 7's ΔG_w correlates with the R engine's area term (r =
  0.993) and, more loosely, with its water term (r = 0.77). Both regressors
  of eq. 11 are therefore present and informative.

The full set of R engine terms for every chain is
`data-raw/fitting/structures/r-engine-terms.csv`, written by
`check-structures.R`.

## 6. Force-field targets

The thesis took its force-field targets from GROMOS96 43B1 energies computed
in Swiss-PdbViewer. These are available as annex 6, but:

- they cover only CD-2 (30 proteins);
- the hydrogens, protonation states and minimization used are not stated.

Two ways of fitting `klj`, `kel` and `ktor` are possible:

1. Fit to the printed GROMOS columns of annex 6. This repeats the thesis's fit exactly, and is limited to its 30 proteins and to its unstated preparation.
2. Recompute the targets with a documented force-field evaluation (GROMOS or another) on a larger set, for example CD-2 plus CD-3. The procedure becomes reproducible, but the scale changes with the force field.

This is D073. Option 1 is the minimum: its data are complete.

## 7. Decisions (settled 2026-12-25)

- **D068 — segment ranges:** the CD-2 ranges of 1DIV, 1FNF and 1PHP are
  recovered from the annex values: the window of the stated length whose
  terms match annexes 6 and 7.
- **D069 — ln(kf):** the R engine's formula (help) is kept and refitted.
- **D070 — `dgscr_pack`:** w1 or w1 / w2, whichever selects better models on
  the decoys (CD-6, CD-7); w1 / w2 if the two are similar.
- **D071 — `dgfold_w3`:** kept if statistically significant, dropped
  otherwise.
- **D072 — modified residues:** converted to their parent amino acid in the
  fitting copies of the chains.
- **D073 — force-field targets:** recomputed with an open force field
  (OpenMM); the printed values of annex 6 if that fails. For ΔG_el, both
  normalizations (the mean of r_i², the square of the mean r_i) are fitted
  and the better one is kept.
- **D074 — area term of `DGwat`:** summed over every residue (the protein's
  ΔA_np, as in eq. 8), not only over the non-polar and aromatic residues.
  Implemented in the R engine.
- **D075 — energy term of ln(kf)** (settled 2026-12-25): the help's model is
  refitted if its energy argument is clearly positive (every value above
  10 % of the median); otherwise ΔG_pack enters it weighted by w1, as in
  ΔG_fold. The help's argument is negative for every protein (§9.5), so the
  R engine uses ΔG_conf + w1 ΔG_pack.
- **D076 — electrostatic target** (settled 2026-12-25): `kel` is fitted to
  the electrostatic energy in a generalized Born solvent as well. It is
  kept because it fits better and validates better (§9.2, §9.4).

## 8. R engine issues found

**Alternate locations (fixed on dev, c41bf11):** `pdc_pdb_atoms`
(R/core-pdb.R) kept, for each residue, the alternate location of the
residue's first atom. When that atom (usually N) had none and later atoms
had A and B, all the alternate atoms of the residue were dropped, sometimes
the Cα with them, which turned the residue's distance terms into NA (195 of
the 1297 chains of CD-1 to CD-5). The reader now keeps, in each residue, the
first alternate location listed in it, and the atoms without one.

**ln(kf) on chains with missing Cα atoms (fixed on this branch):**
`pdc_protein_functions` (R/r-energy.R) tested `if (energy > 0 && fd > 0)`;
when a distance term was NA, the test raised an error ("missing value where
TRUE/FALSE needed") instead of returning NA. It now returns NA (test in
test-r-energy.R).

## 9. Results (fitted 2026-12-25)

The fits are run by `data-raw/fitting/fit-constants.R`, which writes every
table to `data-raw/fitting/fits/<target>/`, one folder per electrostatic
target of `kel` (`screened`, used by the R engine; `vacuum_nonlocal`;
`vacuum`). The terms are calculated at unit constants (every fitted factor
1, every intercept 0), so that they do not depend on the constants fitted to
them.

### 9.1 Data preparation

- **Segments (D068).** `recover-segments.R` scores every window of the
  stated length ±3 by its largest relative deviation from annexes 6 and 7
  in ΔG_conf, ΔG_tor and ΔG_LJ. Every range is recovered to about 4 × 10⁻⁵,
  with the runner-up at 1.5 × 10⁻³ or more: 1DIV_N A 1–56, 1DIV_C A 57–149
  (93 residues; the thesis states 92), 1FNF_9 A 1327–1416, 1FNF_10 A
  1417–1509, 1PHP_N A 1–175, 1PHP_C A 176–394, and 1LMB chain 3, 11–90.
- **Modified residues (D072).** MODRES residues become their parent amino
  acid (selenomethionine: SE renamed SD, element S). On CD-1 this makes
  ΔG_conf agree less with annex 2 for the proteins that carry them (30 of
  227 within 0.5 %, against 122 before), so the thesis dropped these
  residues. Eq. 11 is fitted to the R engine's own ΔG_conf, so this does not
  affect the fit.
- **Force-field targets (D073, D076).** `forcefield-energies.py`: Amber
  ff14SB (OpenMM 8, no cutoff). PDBFixer adds missing atoms (seed 1) and
  hydrogens at pH 7; chains are split at gaps; the hydrogens and the added
  heavy atoms are minimized with the deposited heavy atoms fixed, then every
  atom with the deposited heavy atoms restrained. Restraining the added
  atoms too, as first done, left badly placed side chains clashing (1WRP:
  Lennard-Jones −64 instead of −1618 kJ/mol). Runs repeat to about 0.1 %.
  The electrostatic targets:
  - every atom pair in vacuum (Coulomb);
  - the atom pairs of residues that are not chain neighbours (|i − j| ≥ 2,
    the pairs ΔG_el counts), in vacuum;
  - the same pairs in water: Coulomb plus the pair terms of the generalized
    Born solvent (GBn2; solute dielectric 1, solvent 78.5). The Born
    self-energies of the charges (1UBQ: −40,977 kJ/mol) depend on the burial
    of each charge, not on its partners, and are left out.

  155 chains of the fitting rows of CD-2 to CD-5; left out are two
  cytochromes whose heme was removed (no template for the coordinating
  residues: 1AKK, 2HQI) and 1TIT, whose deposited model has a clash (Cα of
  residues 16 and 62 at 2.8 Å) that makes the minimization fail. The
  printed GROMOS values of annex 6 are fitted too, for comparison.
- **Decoys (D070).** The R engine needs about 15 s per decoy and worker, so
  a fixed random sample of 40 decoys per protein (seed 1) and the native are
  used: 4838 structures of 118 proteins.

### 9.2 Base energies (152 proteins)

| Constant | Target | ⟨r²⟩ | ⟨r⟩² | r | residual error (kJ/mol) |
|---|---|---|---|---|---|
| `klj` | Amber Lennard-Jones | 52.56 | | 0.947 | 415 |
| `kel` | Coulomb, every pair, vacuum | 85.67 | 78.47 | 0.901 / 0.902 | 4258 / 4208 |
| `kel` | Coulomb, non-neighbour residues, vacuum | 36.82 | 33.67 | 0.747 / 0.744 | 2753 / 2760 |
| `kel` | **Coulomb + GBn2, non-neighbour residues** | **18.71** | 17.12 | **0.930** / 0.926 | **796** / 800 |
| `ktor` | Amber φ, ψ dihedrals | 16.92 | | 0.963 | 166 |
| `ktor` | Amber, all proper dihedrals | 255.2 | | 0.969 | 2294 |
| `klj` | GROMOS annex 6 | 63.90 | | 0.980 | 196 |
| `kel` | GROMOS annex 6 | 7.70 | 6.95 | 0.857 / 0.856 | 261 / 258 |
| `ktor` | GROMOS annex 6 | 1.208 | | 0.625 | 46 |

The R engine uses the screened target: it has the highest correlation, it
is the pairwise quantity that ΔG_el describes, and it validates better on
CD-3 (§9.4). With it, the mean of r_i² fits slightly better than ⟨r⟩², so
ΔG_el keeps ProtDCal's normalization (D045). Electrostatics is then about a
third of ΔG_pack (1UBQ: −1285 of −3234 kJ/mol), against three quarters with
the vacuum target. `ktor` is fitted to the backbone dihedrals, the motion
the term describes.

### 9.3 Hydrophobic effect (CD-1, 1151 proteins)

`knp` 0.04648 (SE 0.00012) and `kw` 0.08248 (SE 0.0063), r 0.997, residual
error 49.7 kJ/mol (thesis: 0.0452 and 0.2819, on its own terms).

### 9.4 Stability (CD-2, 30 proteins)

| `kel` target | w1 | w2 (p) | w3 (p) | fit r | leave-one-out r | CD-3 r (63) | CD-3 r without outliers (57) |
|---|---|---|---|---|---|---|---|
| **screened** | 0.004162 | −0.0524 (0.51) | −7.565 (0.029) | 0.772 | 0.718 | 0.519 | 0.726 |
| vacuum, non-neighbours | 0.002810 | −0.0586 | −8.617 (0.010) | 0.772 | 0.715 | 0.514 | 0.719 |
| vacuum, every pair | 0.001495 | −0.0542 | −9.372 (0.004) | 0.774 | 0.716 | 0.496 | 0.706 |

The intercept is significant in every case and kept (D071). `dgfold_w2` is
not significant because step 2 makes ΔG_conf + ΔG_wat the residual of eq.
11, close to zero in native proteins; the stability is carried by ΔG_pack.

### 9.5 Folding rate (CD-4, 67 proteins; external CD-5, 16)

| Energy argument | non-positive | minimum | median | a1, a2, a3, a4 | r | leave-one-out | CD-5 |
|---|---|---|---|---|---|---|---|
| ΔG_conf + ΣΔG_LJ + ΣΔG_el + ΣΔG_tor (help) | 83 of 83 | −12,794 | −3,407 | — | — | — | — |
| ΔG_conf + w1 (ΣΔG_LJ + ΣΔG_el + ΣΔG_tor) | 0 | 67.9 | 402 | 11.17, −439.3, 421.0, 25.49 | 0.854 | 0.837 | 0.759 |
| **ΔG_conf + w1 ΔG_pack** | 0 | 68.0 | 403 | 11.19, −439.7, 421.5, 25.45 | 0.854 | 0.837 | 0.760 |

(screened target; the other two targets give the same picture.) The help's
argument is negative for every protein even with the screened electrostatics,
because the energy terms are on the scale of all-atom energies, not of
folding free energies. Weighted by w1 the argument is clearly positive: its
smallest values are those of the smallest proteins (1L2Y, 20 residues, 68
kJ/mol; 1T8J, 23 residues, 73 kJ/mol), 17 % of the median. It can only
approach zero for a structure with almost no configurational cost, such as
an unfolded chain. The two w1 variants are equivalent; the one with ΔG_pack,
the term of ΔG_fold, is kept (D075).

a2 and a3 nearly cancel: the model rests on ln N and the log of the mean
compaction ln(ΣFD/N), which alone give r 0.849. The energy term is
correlated with N (alone r 0.738) and adds little; a1 is not significant (SE
7.9).

**Simplified models (2026-12-25).** ln k_f fitted to ΔG_conf alone, linearly
or through its logarithm, is clearly worse than the model above
(`fits/screened/step4-folding-rate-simplified.csv`):

| Model | parameters | r | leave-one-out r (RMSE) | CD-5 r (RMSE) | AIC | p, leave-one-out errors |
|---|---|---|---|---|---|---|
| a1 ln(ΔG_conf + w1 ΔG_pack) + a2 ln N + a3 ln ΣFD + a4 | 4 | 0.854 | 0.837 (2.24) | 0.760 (2.23) | 301.1 | |
| b1 ΔG_conf + b0 | 2 | 0.701 | 0.678 (3.01) | 0.550 (2.93) | 339.4 | 0.001 |
| b1 ln ΔG_conf + b0 | 2 | 0.738 | 0.721 (2.83) | 0.636 (2.99) | 332.1 | 0.003 |

The p values are those of a paired t-test of the squared leave-one-out
errors against the full model (Wilcoxon: 0.009 and 0.024). Adding ln N and
ln ΣFD to ln ΔG_conf lowers the residual sum of squares from 510 to 304 (F
21.4, p 8 × 10⁻⁸). ln ΔG_conf and ln N correlate at 0.998, so ΔG_conf
stands for the chain length; the compaction term is what the simplified
models lack. The full model is kept.

### 9.6 Decoy discrimination

| γ | CD-6 (Rosetta), mean RMSD of the selected model | CD-7 (I-TASSER) | natives ranked first |
|---|---|---|---|
| w1 = 0.004162 | 7.76 Å | 5.66 Å | 19 of 62, 45 of 56 |
| w1 / w2 = −0.0794 | 9.75 Å | 6.53 Å | 10 of 62, 2 of 56 |
| closest decoy (bound) | 5.43 Å | 3.74 Å | |
| average decoy | 9.23 Å | 6.34 Å | |

The two candidates differ by more than 0.1 Å, so the better one, w1, is
kept (D070). The thesis reports 7.5 Å (Rosetta) and 5.93 Å (I-TASSER) on
the full sets. The selection follows ΔG_wat: γ = 0 gives 7.80 and 5.55 Å,
and no γ from 0.0015 to 10⁶ does clearly better.

### 9.7 Hydrogen-bond count and burial threshold

The deviation of ΔG_HBd from annex 7 comes from ProtDCal's early-exit bond
search, not from the 0.01 Å² threshold (§3.6). On the threshold itself: an
atom with zero accessible area is one that no water probe can reach, which
is the physical meaning of "buried" in the model. With a tessellated
surface the smallest non-zero area of an atom is far above 0.01 Å², so the
cutoff only separates zero from non-zero. A larger cutoff would count
partly exposed groups as buried; a weight proportional to the buried
fraction of the group would be the continuous alternative.
