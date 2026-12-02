# Step 6: Paper figures (Fig. 7G–H, Supp. Fig. 7J–P)

## What this step does

Generates all figure panels using the **233** clean neutrophils from Step 4:
- **Supp. Fig. 7J** (`s6_1_panel_J_dotplot.py`): granulocyte marker specificity dot plot comparing the 233 clean neutrophils against all other non-dropped immune cell types in `09_node_immune_applied.h5ad`.
- **Fig. 7G–H & Supp. Fig. 7K–P** (`s6_2_violin_panels.R`): per-organ violin plots of the 6 NeuMap hub scores plus `S100A9` and `S100A8`, with pairwise Wilcoxon rank-sum tests (Benjamini-Hochberg adjusted across the 3 organ pairs).

## Reproducing Fig. 7G–H & Supp. Fig. 7K–P directly from the RDR object

If you downloaded `neutrophils_clean_233.h5ad` from KU Leuven RDR (without running Steps 1–4), run the standalone export helper first to recreate `results/tables/s4_1_neutrophil_scores_233.csv`:

```bash
python  step_06_tables_figures/s6_0_export_from_h5ad.py /path/to/neutrophils_clean_233.h5ad
Rscript step_06_tables_figures/s6_2_violin_panels.R
```

## Panels and outputs

| Panel | Script | Variable | Figure (`results/figures/`) |
|---|---|---|---|
| Supp. Fig. 7J | `s6_1_panel_J_dotplot.py` | 8 granulocyte markers (`S100A9`, `S100A8`, `S100A12`, `CSF3R`, `FCGR3B`, `CXCR2`, `CXCR1`, `MMP9`) | `s6_1_panel_J_dotplot.pdf` (`results/tables/s6_1_panel_J_marker_table.csv`) |
| Fig. 7G | `s6_2_violin_panels.R` | `score_NeuMap_Immature` | `s6_2_panel_G_Immature.pdf` |
| Fig. 7H | `s6_2_violin_panels.R` | `expr_S100A9` | `s6_2_panel_H_S100A9.pdf` |
| Supp. Fig. 7K | `s6_2_violin_panels.R` | `score_NeuMap_IFN_response` | `s6_2_panel_K_IFN_response.pdf` |
| Supp. Fig. 7L | `s6_2_violin_panels.R` | `score_NeuMap_Immunosuppression_I` | `s6_2_panel_L_Immunosuppression_I.pdf` |
| Supp. Fig. 7M | `s6_2_violin_panels.R` | `score_NeuMap_PreNeu` | `s6_2_panel_M_PreNeu.pdf` |
| Supp. Fig. 7N | `s6_2_violin_panels.R` | `score_NeuMap_Immuno_silent` | `s6_2_panel_N_Immuno_silent.pdf` |
| Supp. Fig. 7O | `s6_2_violin_panels.R` | `score_NeuMap_APC_IS_II` | `s6_2_panel_O_APC_IS_II.pdf` |
| Supp. Fig. 7P | `s6_2_violin_panels.R` | `expr_S100A8` | `s6_2_panel_P_S100A8.pdf` |

Combined layouts: `s6_2_fig7_G_H.pdf` and `s6_2_suppfig7_K_to_P.pdf`. Full pairwise p-values (raw and BH-adjusted): `results/tables/s6_2_violin_pvalues.csv`.

## Statistical notes

- Pairwise organ comparisons use R's `pairwise.wilcox.test(..., p.adjust.method = "BH")` across Brain (`n = 40`), Liver (`n = 157`), and Lung (`n = 36`); brackets display Brain–Liver and Liver–Lung as in the published panels.
- `coord_cartesian()` matches the published y-axis display limits without dropping high-value outliers from the statistical tests.
