# Data for fitting the constants of the R engine

The fitted constants of the R engine (`inst/constants/r-engine.yml`, those
marked `fitted`) are set to 1 (factors) and 0 (intercepts) until they are
refitted for the R engine's formulation of each term. This folder holds the
data for those fits, taken from the doctoral thesis in which the models were
developed:

- Y. B. Ruiz-Blanco (2015). *Desarrollo de modelos energéticos reduccionistas
  aplicados al plegamiento de proteínas globulares y su generalización en
  descriptores para proteínas.* Universidad Central "Marta Abreu" de Las
  Villas, Santa Clara, Cuba. Thesis and annexes (`article/`, not in the
  repository).

The analysis of what can be fitted, with which data and how the
formulations differ, is in `docs/FITTING_FEASIBILITY.md`.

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
  residue range.

## Structures (`structures/`, git-ignored except the CSV files)

- `fetch-structures.R` downloads the 1298 PDB entries of CD-1 to CD-5 from
  the RCSB, unchanged and compressed, to `structures/raw/` (74 MB), and writes
  `structures/manifest.csv` (status, SHA-256, datasets of each entry).
- `fetch-decoys.R` downloads the decoy sets CD-6 (Rosetta, 62 proteins,
  Zenodo doi:10.5281/zenodo.48780) and CD-7 (I-TASSER decoy set II, 56
  proteins) to `structures/decoys/` (about 520 MB, not unpacked).
- `check-structures.R`:
  - matches every dataset entry to a chain of its file
    (`structures/entries.csv`);
  - writes the chain files to `structures/chains/`, without the residues
    that have no CA and with only the first alternate location of each atom;
  - calculates with the R engine, without fitting anything, the terms the
    thesis lists (`structures/r-engine-terms.csv`).

  The calculation takes about 40 minutes. It saves each batch of 100 chains to
  `structures/terms-cache.rds`, keyed by the MD5 of each chain file: a rerun
  calculates only new or changed chains (delete the cache after changing the
  package or its constants).

Run the three scripts from the package root, in this order.
