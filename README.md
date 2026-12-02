# `snpatho-melanoma-mets-neutrophils`

Reproducible code for the human melanoma metastasis neutrophil analysis supporting *"Splenic production of immature neutrophils drives systemic resistance to checkpoint inhibitors conferred by liver metastases"* (Fig. 7G–H and Supplementary Fig. 7J–P). Organized sequentially from raw 10x count matrices to the deposited neutrophil AnnData object (`n = 233` high-confidence neutrophils) and publication figure panels.

The processed neutrophil object (`neutrophils_clean_233.h5ad`) and pretrained Step 1 artifacts (`saved_artifacts/`) are deposited on the KU Leuven Research Data Repository (RDR). The broader multi-organ human melanoma metastasis snPATHO-seq atlas is currently being expanded and will be released separately upon publication of the primary atlas study (planned parent repository: `jpozniaklab/snpatho-melanoma-mets-atlas`).

## Pipeline overview

| Step | Folder | Description |
|---|---|---|
| 1 | `step_01_raw_counts_to_immune_object/` | Compact Snakemake pipeline: 22 raw snPATHO-seq count matrices -> annotated immune compartment (`09_node_immune_applied.h5ad`; 58,218 immune nuclei, 295 `Neutrophil`) |
| 2 | `step_02_gene_lists/` | Build the 6 human NeuMap hub signatures and 2 maturity signatures |
| 3 | `step_03_scoring/` | Score all 8 signatures on the full immune compartment (`score_genes` on `.raw`); extract the 295 neutrophils and 12 marker genes |
| 4 | `step_04_doublet_removal/` | Remove neutrophil-T-cell and residual doublets (295 -> **233** clean neutrophils); compute sample summaries and organ statistics |
| 5 | `step_05_objects/` | Build the deposited neutrophil object (`neutrophils_clean_233.h5ad`) |
| 6 | `step_06_tables_figures/` | Generate paper panels: Supp. Fig. 7J (granulocyte marker specificity dot plot) and Fig. 7G–H / Supp. Fig. 7K–P (organ violin plots and pairwise Wilcoxon BH-adjusted p-values) |

## Folder layout

```
final_publication/
  config.py, config.R     Shared relative paths for Steps 2–6
  data/                   Inputs: gene_lists/*.xlsx and 09_node_immune_applied.h5ad (Step 1 output)
  results/                Outputs of Steps 2–6 (tables/, figures/, objects/)
  step_01_.../ … step_06_.../
  RDR_DESCRIPTION.md      KU Leuven RDR dataset description and data dictionary
```

No script uses hardcoded absolute paths. Override input/output locations via environment variables `NEUT_DATA`, `NEUT_RESULTS`, and `NEUT_IMMUNE_OBJ` (Steps 2–6), or `SNPATHO_RAW_COUNTS`, `SNPATHO_RESULTS_DIR`, `SNPATHO_ENV_ROOT`, and `SNPATHO_SAVED_ARTIFACTS` (Step 1).

## Quick start from the KU Leuven RDR object (Fig. 7G–H, Supp. Fig. 7K–P)

To reproduce all organ violin plots and Benjamini–Hochberg Wilcoxon p-values directly from the deposited `neutrophils_clean_233.h5ad` object (without needing raw counts or the full immune object):

```bash
cd final_publication
python  step_06_tables_figures/s6_0_export_from_h5ad.py /path/to/neutrophils_clean_233.h5ad
Rscript step_06_tables_figures/s6_2_violin_panels.R
```

## Running the full Steps 2–6 (from the Step 1 immune object)

```bash
cd final_publication
python  step_02_gene_lists/s2_1_gene_lists.py
python  step_03_scoring/s3_1_score_gene_lists.py
python  step_04_doublet_removal/s4_1_remove_doublets.py
python  step_05_objects/s5_1_build_objects.py
python  step_06_tables_figures/s6_1_panel_J_dotplot.py
Rscript step_06_tables_figures/s6_2_violin_panels.R
```

Software environments and exact package locks are documented in `step_01_raw_counts_to_immune_object/envs/` (`scpython_snpatho` for Python, `Renv_snpatho` for R).

## Data privacy and scope

- Only de-identified public sample (`S01`–`S22`) and patient (`PT01`–`PT20`) codes and metastatic organ site (`Brain`, `Liver`, `Lung`) are included; no clinical variables or internal hospital/block identifiers are present.
- All downstream analyses and published panels use the **233** high-confidence neutrophils (Brain 40, Liver 157, Lung 36; 14 samples, 12 patients).
