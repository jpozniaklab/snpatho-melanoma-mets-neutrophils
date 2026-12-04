# Step 5: Build the deposited neutrophil AnnData object

## What this step does

Builds `neutrophils_clean_233.h5ad` — the **233** high-confidence neutrophils (Brain 40, Liver 157, Lung 36; 14 samples, 12 patients) reported in the collaboration and deposited on KU Leuven RDR — from the Step 1 immune object and Step 4 clean neutrophil tables.

The reconciliation between the full atlas neutrophil cluster (`n = 295`) and this clean analysis set (`n = 233`) is recorded in Step 4 (`s4_1_neutrophil_scores_295_flagged.csv`).

## Object contents (`s5_1_build_objects.py`)

| Slot | Content |
|---|---|
| `.X` | PFlog1pPF log-normalized expression (17,734 genes expressed in `>= 3` immune nuclei) |
| `.raw` | PFlog1pPF log-normalized expression across all 18,079 QC-retained genes (used for signature scoring in Step 3) |
| `.layers['counts']` | Raw integer UMI counts |
| `.obsm['X_scvi']` | 30-dimensional scVI latent representation from the immune compartment |
| `.obsm['X_umap']` | Neutrophil UMAP computed from `X_scvi` (`n_neighbors=15`, `random_state=0`) |
| `.obs` | `organ`, `sample_id` (`01_001`–`02_011`), `patient` (`P56`–`P579`, `P801`, `P802`), `n_genes`, `total_counts`, `pct_mito`, `cell_type`, and the 8 signature scores from Step 3 |

## Output

- `results/objects/neutrophils_clean_233.h5ad`
