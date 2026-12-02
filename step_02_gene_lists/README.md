# Step 2: Build neutrophil gene lists

## What this step does

Extracts the 8 gene lists scored in Step 3 from the two input Excel tables:
- **6 human NeuMap hub signatures** (top 100 positive, significant markers each)
- **2 neutrophil maturity signatures** (immature: 13 genes; mature: 15 genes)

## Sources

- **NeuMap hub markers** (`NeuMap_human_neutrophil_subset_genes_v2.xlsx`, sheet `hNeuMap_integrated_hub_markers`): human NeuMap integrated hub markers from Cerezo-Wallis, Rubio-Ponce et al., *Nature* 649, 1003 (2026), doi: `10.1038/s41586-025-09807-0` (Supplementary Table 4; Seurat `FindAllMarkers()` output containing both positive and negative log2FC markers).
- **Maturity signatures** (`Neutrophil maturity signature human_v2.xlsx`, sheet `Immat and Mature`):
  - **Immature (13 genes):** `AZU1, BPI, CAMP, CTSG, CYBB, DEFA1, DEFA4, ELANE, LCN2, MMP8, MPO` (MSigDB `MARTINELLI_IMMATURE_NEUTROPHIL_UP`, M14418; Martinelli et al., 2004, PMID 15302890) plus `CXCR4, SELL` (Adrover et al., *Immunity* 2019).
  - **Mature (15 genes):** `ALPL, AOAH, CSF3R, CXCL8, CXCR1, CXCR2, FCGR2A, FCGR3B, HCAR3, NCF2, SEMA3C, SOD2, ST6GALNAC2` (MSigDB `MARTINELLI_IMMATURE_NEUTROPHIL_DN`, M5149; Martinelli et al., 2004) plus `MME, CEACAM8` (*Frontiers in Immunology* 2021, doi: `10.3389/fimmu.2021.602963`).

## Selection rules (`s2_1_gene_lists.py`)

For each NeuMap hub:
1. Keep positive, significant markers (`avg_log2FC > 0` and `p_val_adj < 0.05`).
2. Drop Ensembl IDs (`ENSG*` / `ENST*`).
3. Sort descending by `avg_log2FC`, de-duplicate, and retain the top 100 genes.

| Hub | Up / down rows | Up & significant | Retained |
|---|---|---|---|
| `hub_hs_APC_IS_II` | 1,152 / 581 | 1,089 | 100 |
| `hub_hs_IFN_response` | 173 / 1,621 | 144 | 100 |
| `hub_hs_Immature` | 795 / 943 | 756 | 100 |
| `hub_hs_Immuno_silent` | 150 / 1,523 | 114 | 100 |
| `hub_hs_Immunosuppression_I` | 337 / 1,222 | 256 | 100 |
| `hub_hs_PreNeu` | 1,175 / 439 | 1,106 | 100 |

In outputs, the prefix `hub_hs_` is renamed to `NeuMap_`.

## Outputs

- `results/tables/s2_1_gene_lists.json` (read by `s3_1_score_gene_lists.py`)
- `results/tables/s2_1_gene_lists.csv` (628 rows; one per signature and gene)
