# Step 3: Score gene lists on the immune compartment

## What this step does

Scores all 8 gene lists from Step 2 across the full immune compartment (`58,218` nuclei in `09_node_immune_applied.h5ad`) using Scanpy `sc.tl.score_genes`, then subsets the `295` nuclei labelled `Neutrophil` and exports their signature scores and 12 granulocyte marker expression values.

## Method (`s3_1_score_gene_lists.py`)

1. **Scoring background:** `sc.tl.score_genes` is run on **all 58,218 immune nuclei** using `.raw` (PFlog1pPF log-normalized expression, 18,079 genes) with Scanpy defaults (`ctrl_size=50`, `n_bins=25`, `random_state=0`). Because control-gene expression bins are computed over all cells passed to `score_genes`, reproducing exact score values requires the full immune object rather than only the neutrophil subset.
2. **Gene coverage in the expression panel:**

| Signature | Genes scored |
|---|---|
| `score_neut_immature` | 12 / 13 (`DEFA1` absent) |
| `score_neut_mature` | 15 / 15 |
| `score_NeuMap_APC_IS_II` | 76 / 100 |
| `score_NeuMap_IFN_response` | 89 / 100 |
| `score_NeuMap_Immature` | 90 / 100 |
| `score_NeuMap_Immuno_silent` | 78 / 100 |
| `score_NeuMap_Immunosuppression_I` | 86 / 100 |
| `score_NeuMap_PreNeu` | 99 / 100 |

3. **Extraction:** Keep the `295` nuclei with `cell_type == "Neutrophil"` (Brain 47, Liver 177, Lung 71) along with public metadata (`organ`, `sample_id`, `patient_id`) and `.raw` expression of 12 markers (`S100A9`, `S100A8`, `S100A12`, `CSF3R`, `SELL`, `CXCR4`, `CXCR2`, `CEACAM8`, `FCGR3B`, `MMP9`, `MPO`, `ELANE`).

## Outputs

- `results/tables/s3_1_neutrophil_scores_295.csv` (read by `s4_1_remove_doublets.py`)
- `results/tables/s3_1_score_cols.json` (column names read by `s4_1_remove_doublets.py`)
