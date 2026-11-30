# Cross-cohort AD disease score, log1p(CP10k) version

This repo has the minimal code to reproduce the cross-cohort single-nucleus Alzheimer's disease (AD) score
between two prefrontal-cortex snRNA-seq cohorts: **ROSMAP** (427 donors) and **SEA-AD** (84 donors).
The score is computed for each of 52 CellTypist cell subtypes, using log1p(CP10k) normalisation.

## The score

For each cell type:

1. **Reference.** For each donor, sum the raw counts of all their cells and normalise the sum to
   `log1p(counts / total × 10,000)`. The reference for a class is the mean of these vectors over that
   class's donors: AD (dementia) and NCI (no dementia).
2. **Cell score.** Normalise each cell the same way, then take
   `diff = cos(cell, AD reference) − cos(cell, NCI reference)`.
3. **Donor score.** Average `diff` over each donor's cells.
4. **Discrimination.** Compare AD and NCI donors for each cell type: ROC-AUC, Mann-Whitney U, and
   Benjamini-Hochberg FDR across the 52 cell types.

Group definitions (clinical-dementia axis):

| cohort | AD side | NCI side |
|---|---|---|
| ROSMAP | `cogdx == 4` | `cogdx == 1` |
| SEA-AD | `Cognitive Status == "Dementia"` | `Cognitive Status == "No dementia"` |

The repo runs the score in both cross-cohort directions:

- **SEA-AD → ROSMAP.** SEA-AD donors build the references and every ROSMAP cell is scored. The
  per-donor scores are then batch-corrected with ComBat to remove the ROSMAP sequencing `batch`.
  All 427 subjects go into ComBat, with `cogdx` (1–6) kept as a numeric covariate.
- **ROSMAP → SEA-AD.** ROSMAP subjects build the references. Before the references are made, ComBat
  removes `batch` from the ROSMAP donor pseudobulks, again with `cogdx` as a numeric covariate.
  Every SEA-AD cell is then scored.

## Notebooks

Run the notebooks from inside `notebooks/`, in order:

| notebook | what it does | output in `results/` |
|---|---|---|
| `01_seaad_to_rosmap_score.ipynb` | SEA-AD references, scores every ROSMAP cell, takes donor means | `seaad_to_rosmap_subject_scores.csv` |
| `02_seaad_to_rosmap_batch_correction_and_stats.ipynb` | ComBat, per-cell-type AUC/FDR, global score | `seaad_to_rosmap_subject_scores_batchcorrected.csv`, `seaad_to_rosmap_discrimination.csv`, `seaad_to_rosmap_global_score.csv` |
| `03_rosmap_to_seaad_score_and_stats.ipynb` | ComBat on ROSMAP pseudobulks, references, scores every SEA-AD cell, per-cell-type AUC/FDR, global score | `rosmap_to_seaad_subject_scores_batchcorrected.csv`, `rosmap_to_seaad_discrimination.csv`, `rosmap_to_seaad_global_score.csv` |

Notebooks 01 and 03 work through one cell type at a time and save each one to `results/*_parts/`.
If a run stops partway, start it again and the finished cell types are skipped. Running all 52 cell
types takes several hours, and the largest cell types need about 100 GB of RAM.

## Expected results

| | mean per-cell-type AUC (batch-corrected) | cell types FDR < 0.05 | global donor AUC |
|---|---|---|---|
| SEA-AD → ROSMAP (290 ROSMAP donors, cogdx 4 vs 1) | 0.643 | 51 / 52 | 0.669 (p = 6.7e-7) |
| ROSMAP → SEA-AD (80 SEA-AD donors, Dementia vs No dementia) | 0.731 | 50 / 52 | 0.750 (p = 1.2e-4) |

The global donor score is the mean of the donor's scores over all cell types.

## Input data (not included)

Put two folders in `data/`, or symlinks to them. Each folder holds one `.h5ad` file per cell type,
and the 52 file names are the same in both folders:

```
data/ROSMAP_per_cell_celltypist/{cell_type}.h5ad   # .X = raw UMI counts; obs: subject, cogdx, batch
data/SEA_AD_per_cell_celltypist/{cell_type}.h5ad   # layers["UMIs"] = raw counts; obs: Donor ID, Cognitive Status
```

Both cohorts use the same genes in the same order (18,468 protein-coding genes common to both). Cell
types come from CellTypist (`Adult_Human_PrefrontalCortex` model) run on each cohort.
ROSMAP snRNA-seq is controlled-access through the AD Knowledge Portal (Synapse). SEA-AD is public from
the Allen Institute (`SEAAD_A9_RNAseq_final`).

## Environment

Python 3.13. Install the packages with `pip install -r requirements.txt`.

## License

MIT — see `LICENSE`.
