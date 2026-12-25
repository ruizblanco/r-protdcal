# Data for fitting the constants of the R engine

The fitted constants of the R engine (`inst/constants/r-engine.yml`, those
marked `fitted`) are fitted for the R engine's formulation of each term by
the scripts of this folder. The data come from the doctoral thesis in which
the models were developed:

- Y. B. Ruiz-Blanco (2015). *Desarrollo de modelos energéticos reduccionistas
  aplicados al plegamiento de proteínas globulares y su generalización en
  descriptores para proteínas.* Universidad Central "Marta Abreu" de Las
  Villas, Santa Clara, Cuba. Thesis and annexes (`article/`, not in the
  repository).

The analysis of what can be fitted, with which data and how the
formulations differ, and the results of the fits, are in
`docs/FITTING_FEASIBILITY.md`.

## Thesis tables (`thesis/`)

Transcribed from the annexes and checked against the page images; the
column names keep the thesis's quantities (kJ/mol, Å²).

| File | Annex | Dataset | Rows | Content |
|---|---|---|---|---|
| `annex02-cd1-hydrophobic.csv` | 2 | CD-1 | 1151 | PDB ID, ΔGconf and −ΔGw (fitted) of the hydrophobic-effect fit |
| `annex03-cd4-folding-rate.csv` | 3 | CD-4 | 79 | mechanism, class, length, ln kf (observed, predicted, leave-one-out), ln ΔGs, ln(−ΔGw), ln L0, −ln FD × 100 |
| `annex04-cd5-folding-rate-external.csv` | 4 | CD-5 | 17 | ln kf observed and predicted, length, mechanism |
| `annex06-cd2-gromos.csv` | 6 | CD-2 | 30 | ΔGtor, ΔGVdW, ΔGel: fitted, GROMOS96 43B1 (Swiss-PdbViewer), unscaled |
| `annex07-cd2-stability.csv` | 7 | CD-2 | 30 | experimental ΔGf, ΔGw, ΔGconf, ΔGtor, ΔGVdW, ΔGel, ΔGHBd |
| `annex08-cd2-reduced-model.csv` | 8 | CD-2 | 30 | experimental ΔGf, length, ΔA, Σ C q q̄, predicted ΔGf (reduced model) |
| `annex10-cd3-stability-external.csv` | 10 | CD-3 | 63 | class, length, experimental and predicted ΔGf, FoldX, Swiss-PdbViewer, outlier flag |

Known defects of the printed tables, kept as printed:

- Annex 3: for the last seven rows (2CI2 to 3CHY) the predicted and
  leave-one-out columns are shifted up by one row; the observed ln kf and the
  terms are in their rows (the other 72 rows reproduce the published model).
- Annex 6: the order of the PDB IDs is that of Annex 7 (the text layout of
  the PDF separates them from their values).
- Entries with a suffix are a chain (`1BNI_A`) or a part of the entry
  (`1DIV_N`, `1FNF_9`, `1PGB_b`): the thesis gives their length, not their
  residue range. `recover-segments.R` recovers the CD-2 ranges (below).

## Structures (`structures/`, git-ignored except the CSV files)

- `fetch-structures.R` downloads the 1298 PDB entries of CD-1 to CD-5 from
  the RCSB, unchanged and compressed, to `structures/raw/` (74 MB), and writes
  `structures/manifest.csv` (status, SHA-256, datasets of each entry).
- `fetch-decoys.R` downloads the decoy sets CD-6 (Rosetta, 62 proteins,
  Zenodo doi:10.5281/zenodo.48780) and CD-7 (I-TASSER decoy set II, 56
  proteins) to `structures/decoys/` (about 520 MB, not unpacked).
- `recover-segments.R` recovers the residue ranges of the CD-2 domain rows
  (1DIV, 1FNF, 1PHP) and of 1LMB (D068): every window of the stated length
  (±3) is scored by its largest relative deviation from annexes 6 and 7 in
  ΔG_conf, ΔG_tor and ΔG_LJ. Writes `segments.csv`; every range matches to
  about 4 × 10⁻⁵, the runner-up deviates by 1.5 × 10⁻³ or more.
- `check-structures.R`:
  - matches every dataset entry to a chain of its file, or to its range of
    `segments.csv` (`structures/entries.csv`; column `fit` marks the rows
    the fits use);
  - writes the chain files to `structures/chains/`, without the residues
    that have no CA, with only the first alternate location of each atom,
    and with modified amino acids (MODRES, such as selenomethionine) turned
    into their parent amino acid (D072);
  - calculates with the R engine, at unit constants (every fitted factor 1,
    every intercept 0; `fitting-helpers.R`), the terms the thesis lists,
    ΔG_el under both normalizations (`structures/r-engine-terms.csv`).

  The calculation takes about 40 minutes. It saves each batch of 100 chains to
  `structures/terms-cache.rds`, keyed by the MD5 of each chain file: a rerun
  calculates only new or changed chains (delete the cache after changing the
  package's terms).
- `forcefield-energies.py` computes the force-field targets of `klj`, `kel`
  and `ktor` (D073, D076) for the CD-2 to CD-5 chains the fits use: Amber
  ff14SB without cutoff (OpenMM); PDBFixer adds missing atoms (seed 1) and
  the hydrogens at pH 7; the hydrogens and added atoms are minimized, then
  every atom with the deposited heavy atoms restrained. Chains are split at
  gaps. Writes `structures/forcefield-energies.csv` (kJ/mol): Lennard-Jones,
  Coulomb (every pair, and between residues that are not chain neighbours),
  the generalized Born (GBn2) response of water to the latter, their sum
  `coulomb_gb` (the screened interaction), torsion and backbone torsion
  energies. About 25 minutes with 5 processes. Run it in the conda
  environment of `environment.yml`, from the package root:

      conda run -n protdcal-dev python -I data-raw/fitting/forcefield-energies.py

- `decoy-terms.R` calculates the terms of the decoy sets CD-6 and CD-7 for
  `dgscr_pack` (D070), at unit constants: a fixed random sample of 40 decoys
  per protein (seed 1) and its native, with the C-alpha RMSD to the native.
  Unpack the two archives of `structures/decoys/` into
  `structures/decoys/extracted/rosetta/` and `.../itasser/` first. Each
  protein is saved to `structures/decoy-batches/`; the run takes about two
  hours with 5 workers. Writes `structures/decoy-terms.csv`.
- `fit-constants.R` fits the constants, in the order of the thesis, and
  writes every table to `fits/<target>/` (the constants to
  `constants.csv`), for the electrostatic target given as argument:
  `screened` (the default, used by the R engine), `vacuum_nonlocal` or
  `vacuum`:
  1. `klj`, `kel`, `ktor`: regressions through the origin on the Amber
     energies; the better ΔG_el normalization for the target is kept;
  2. `knp`, `kw`: eq. 11 on CD-1 (ΔG_wat = −ΔG_conf);
  3. `dgfold_w1`, `dgfold_w2`, `dgfold_w3` on the CD-2 experimental ΔG_f,
     the intercept kept only if significant (D071); leave-one-out and CD-3;
  4. `lnkf` on CD-4, validated on CD-5: the help's energy term if it is
     clearly positive, otherwise with ΔG_pack weighted by w1 (D075);
     models with ΔG_conf alone are compared with it and would replace it
     if not worse;
  5. `dgscr_pack` on the decoys (D070).

Run the scripts from the package root, in this order.
