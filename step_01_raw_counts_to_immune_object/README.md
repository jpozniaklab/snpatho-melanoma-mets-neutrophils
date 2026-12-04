# Step 1: Raw counts to annotated immune object

Turns the raw 10x CellRanger filtered count matrices of all 22 snPATHO-seq samples (20 patients; Brain, Liver, Lung metastases) into the annotated immune compartment object (`09_node_immune_applied.h5ad`: 58,218 immune nuclei, including 295 labelled `Neutrophil`). Steps 2–6 start from this object.

## Contents

| Path | Description |
|---|---|
| `pipeline/Snakefile` | Complete Snakemake workflow targeting `09_node_immune_applied.h5ad` |
| `pipeline/config/config.yaml` | All pipeline parameters and relative paths |
| `pipeline/config/signatures.yaml` | Cell-type gene signatures used for scoring and CNV diploid reference |
| `pipeline/config/immune_labels.yaml` | Leiden r1.0 cluster-to-cell-type mapping for the immune compartment (cluster 16 = `Neutrophil`) |
| `pipeline/workflow/scripts/` | Self-contained step scripts (`01_load.py` through `09_immune_node.py` + `helpers.py`) |
| `samples.csv` | Sample sheet (22 samples, de-identified IDs `01_001`–`02_011` and `P56`–`P579`, `P801`, `P802`, organ site) |
| `saved_artifacts/` | Saved SOLO doublet calls, pretrained scVI models/latent, and GRCh37 gene coordinates for exact regeneration (to be released alongside the full atlas raw counts; set `saved_artifacts_dir: null` to train from scratch) |
| `envs/` | Conda lock files and full Python/R package version lists |

Raw count matrices are not yet publicly released (the broader metastasis atlas is still being expanded; raw sequencing data will be deposited under controlled access upon publication of the full atlas). When available, place them at `final_publication/data/raw_counts/<sample_id>/sample_filtered_feature_bc_matrix.h5`.

## Pipeline stages

| Stage | Scripts | Summary |
|---|---|---|
| 1. Load | `01_load.py` | Load and concatenate the 22 filtered 10x `.h5` matrices with public sample/patient/organ metadata |
| 2. QC | `02_qc.py` | Retain nuclei with `>= 200` genes, `< 5%` mitochondrial counts, `<= 99.5th` percentile genes; keep genes in `>= 3` nuclei |
| 3. Doublets | `03a_split_samples.py`, `03b_scrublet.py`, `03c_scdblfinder.R`, `03d_solo.py`, `03e_doublets_consensus.py` | Per-sample Scrublet, scDblFinder, and SOLO; remove nuclei called by `>= 2/3` tools |
| 4. Normalize | `04_preprocess.py` | PFlog1pPF normalization (delta-method target `K = 4 * alpha * s`), batch-aware HVGs (3,000), per-cell centering, PCA (50 PCs) |
| 5. Integrate | `05_integrate_scvi.py` | scVI integration (`batch_key = patient_id`, 30 latents), kNN graph (`k = 15`), UMAP, Leiden clustering |
| 6. Score & CNV ref | `06_assess_cnv_ref.py` | Score cell-type signatures on `.raw`, build balanced 3-tier diploid reference (immune, stromal, organ-parenchymal), export MTX for R |
| 7. CNV & compartments | `07a_biomart_prefetch.R`, `07b_honeybadger_prep.R`, `07c_honeybadger_batch.R`, `07d_cnv_compartment.py` | Per-patient HoneyBADGER CNV inference, 2-component GMMs + Naive-Bayes posterior fusion (`conservative`), Oligodendrocyte/OPC override |
| 8. Kupffer reroute | `08_reroute_kupffer.py` | Re-cluster stromal compartment (scVI) and move Kupffer macrophage cluster 9 (232 nuclei) to `immune` |
| 9. Immune annotation | `09_immune_node.py` | Subset `immune`, HVG + scVI integration + Leiden clustering, apply `immune_labels.yaml` -> `09_node_immune_applied.h5ad` |

## Why `saved_artifacts/` is included

SOLO and scVI training are stochastic across hardware and thread schedules, and Ensembl GRCh37 `biomaRt` lookups are unversioned. Setting `saved_artifacts_dir: ../saved_artifacts` (default in `config.yaml`) reuses the saved SOLO calls (`solo_results.csv`), pretrained scVI models (`scvi_all_model/`, `scvi_immune_model/`), stromal scVI latent (`stromal_scvi_latent.h5ad`), and GRCh37 gene coordinates (`grch37_gene_positions.rds`, `grch37_genes.csv`) so the immune object reproduces identically. Set `saved_artifacts_dir: null` to train all models from scratch. All identifiers inside `saved_artifacts/` use de-identified study codes (`01_001`–`02_011`, `P56`–`P579`, `P801`, `P802`).

## How to run

1. Create the Python and R environments from `envs/` (exact versions: Python 3.11, scanpy 1.11.5, anndata 0.12.10, scvi-tools 1.4.2, torch 2.10.0 CPU MKL; R 4.4.3, scDblFinder 1.20.2, HoneyBADGER commit `9060ef5`). Saved scVI models require `scvi-tools == 1.4.2`; bit-for-bit latent reproduction assumes `linux-64` with PyTorch 2.10.0 MKL (`helpers.py` pins the original per-model CPU thread counts during reuse: `1` for `scvi_all_model`, `16` for `scvi_immune_model`).
2. Place raw count matrices in `final_publication/data/raw_counts/<sample_id>/sample_filtered_feature_bc_matrix.h5` (or set `SNPATHO_RAW_COUNTS`).
3. Run from `pipeline/`:

```bash
cd step_01_raw_counts_to_immune_object/pipeline

# Local execution (using conda YAML definitions or existing envs via SNPATHO_ENV_ROOT)
snakemake --cores 12 --use-conda

# Example with existing environments and custom output path
SNPATHO_ENV_ROOT=/path/to/conda/envs \
SNPATHO_RESULTS_DIR=/path/to/output \
snakemake --cores 12 --use-conda

# HPC / SLURM execution (with snakemake-executor-plugin-slurm)
snakemake --executor slurm --jobs 22 --use-conda
```

Output: `final_publication/results/step_01/objects/09_node_immune_applied.h5ad`. Copy or symlink it to `final_publication/data/09_node_immune_applied.h5ad` (or set `NEUT_IMMUNE_OBJ`) before running Steps 2–6.
