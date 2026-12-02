# Step 4: Neutrophil doublet removal (295 -> 233 nuclei)

## What this step does

Applies a neutrophil-specific doublet QC filter on top of the cohort-level consensus doublet filter (`>= 2/3` callers in Step 1) to remove neutrophil-T-cell and residual doublets. The retained **233 high-confidence neutrophils** are the reported analysis set used for all downstream figures and statistics.

## Filtering rule (`s4_1_remove_doublets.py`)

A nucleus in the 295-cell atlas neutrophil cluster is removed if **either** criterion holds:
1. **T-cell marker expression:** any of `CD3D`, `CD3E`, `CD3G`, or `TRAC` detected (`> 0` in `.raw`)
2. **Elevated single-caller doublet score:** `scDblFinder_score > 0.3` or `solo_score > 0.5` (scores from Step 1)

Signature scores from Step 3 are not recomputed; cells are only filtered and summarized.

## Summary counts

| Criterion | Nuclei |
|---|---|
| T-cell marker positive | 49 |
| High single-caller doublet score | 27 |
| Removed (union: 35 T-cell only, 14 both, 13 doublet score only) | **62** |
| **Retained clean neutrophils** | **233** |

| Organ | Atlas cluster | Removed | Retained (`n = 233`) |
|---|---|---|---|
| Brain | 47 | 7 | 40 |
| Liver | 177 | 20 | 157 |
| Lung | 71 | 35 | 36 |

The 233 clean neutrophils span 14 samples (Brain 4, Liver 3, Lung 7) from 12 patients. Macrophage marker expression in the clean set is low (`CD68` detected in 5.2%, `CD163` in 4.3%).

## Outputs (`results/tables/`)

| File | Description | Used by |
|---|---|---|
| `s4_1_neutrophil_scores_295_flagged.csv` | All 295 atlas neutrophils with marker values, doublet scores, and QC flags | 295 -> 233 QC audit |
| `s4_1_clean_cell_ids.txt` | Barcodes of the 233 clean neutrophils | `s5_1`, `s6_1` |
| `s4_1_neutrophil_scores_233.csv` | Scores and marker expression for the 233 clean neutrophils | `s5_1`, `s6_2` |
| `s4_1_sample_summary_233.csv` | Per-sample mean scores and marker expression (14 samples) | Summary table |
| `s4_1_stats_cell_level_233.csv` | Cell-level Kruskal-Wallis (BH-FDR) and pairwise Mann-Whitney U tests across organs | Summary table |
| `s4_1_stats_sample_level_233.csv` | Sample-level (pseudobulk mean) organ comparisons | Summary table |
