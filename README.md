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
snpatho-melanoma-mets-neutrophils/
  config.py, config.R     Shared relative paths for Steps 2–6
  data/                   Inputs: gene_lists/*.xlsx; raw_counts/ and 09_node_immune_applied.h5ad (not in git)
  results/                Outputs of Steps 1–6 (step_01/, tables/, figures/, objects/; not in git)
  step_01_.../ … step_06_.../
  RDR_DESCRIPTION.md      KU Leuven RDR dataset description and data dictionary
```

No script uses hardcoded absolute paths. Override input/output locations via environment variables `NEUT_DATA`, `NEUT_RESULTS`, and `NEUT_IMMUNE_OBJ` (Steps 2–6), or `SNPATHO_RAW_COUNTS`, `SNPATHO_RESULTS_DIR`, `SNPATHO_ENV_ROOT`, and `SNPATHO_SAVED_ARTIFACTS` (Step 1).

## Quick start from the KU Leuven RDR object (Fig. 7G–H, Supp. Fig. 7K–P)

To reproduce all organ violin plots and Benjamini–Hochberg Wilcoxon p-values directly from the deposited `neutrophils_clean_233.h5ad` object (without needing raw counts or the full immune object):

```bash
python  step_06_tables_figures/s6_0_export_from_h5ad.py /path/to/neutrophils_clean_233.h5ad
Rscript step_06_tables_figures/s6_2_violin_panels.R
```

## Running Step 1 (once the full atlas raw counts are released)

Step 1 rebuilds the full annotated immune compartment (`09_node_immune_applied.h5ad`; 58,218 immune nuclei, 295 `Neutrophil`) from the 22 raw CellRanger filtered matrices via Snakemake. Once the primary atlas raw counts are released:

1. **Place the raw count matrices** in `data/raw_counts/<sample_id>/sample_filtered_feature_bc_matrix.h5` matching the `S01`–`S22` sample IDs in `step_01_raw_counts_to_immune_object/samples.csv` (or set `SNPATHO_RAW_COUNTS`).
2. **Unpack `saved_artifacts/`** from the KU Leuven RDR archive into `step_01_raw_counts_to_immune_object/saved_artifacts/` (or set `SNPATHO_SAVED_ARTIFACTS`). This reuses the pretrained scVI models, SOLO doublet calls, stromal latent, and GRCh37 gene coordinates for exact regeneration; set `saved_artifacts_dir: null` in `pipeline/config/config.yaml` to train from scratch.
3. **Prepare the software environments** from `step_01_raw_counts_to_immune_object/envs/` (or `pipeline/envs/{scanpy,r_cnv}.yaml`, plus `HoneyBADGER` commit `9060ef5` in the R env; see `step_01_raw_counts_to_immune_object/README.md`).
4. **Run Snakemake** from `step_01_raw_counts_to_immune_object/pipeline/`:

```bash
cd step_01_raw_counts_to_immune_object/pipeline

# Local execution
snakemake --cores 12 --use-conda

# Or on an HPC cluster with SLURM (requires snakemake-executor-plugin-slurm)
snakemake --executor slurm --jobs 22 --use-conda
```

This writes `results/step_01/objects/09_node_immune_applied.h5ad`. Copy or symlink it to `data/09_node_immune_applied.h5ad` (or set `NEUT_IMMUNE_OBJ`) and proceed with Steps 2–6 below. Full parameter and environment details are in `step_01_raw_counts_to_immune_object/README.md`.

## Running Steps 2–6 (from the Step 1 immune object)

```bash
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
