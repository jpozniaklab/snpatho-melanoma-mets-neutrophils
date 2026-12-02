#!/usr/bin/env python
"""
Env: scpython_snpatho
Removes the neutrophils that are really doublets (295 -> 233 clean neutrophils).
A neutrophil is removed if either is true:
    1. T-cell genes: any of CD3D, CD3E, CD3G, TRAC detected (> 0)
    2. high doublet score: scDblFinder > 0.3, or SOLO > 0.5 (scores from the pipeline, step 1)
The scores of step 3 are not recomputed; the table is only filtered and summarised.

Input:
    09_node_immune_applied.h5ad (step 1): T-cell genes, doublet scores, QC metrics
    results/tables/s3_1_neutrophil_scores_295.csv, s3_1_score_cols.json (step 3)
Output:
    results/tables/s4_1_neutrophil_scores_295_flagged.csv   all 295 + the genes, scores and flags behind the rule (295 -> 233 QC audit)
    results/tables/s4_1_clean_cell_ids.txt                  the 233 clean cell IDs (read by s5_1, s6_1)
    results/tables/s4_1_neutrophil_scores_233.csv           the 233 clean neutrophils (read by s5_1, s6_2)
    results/tables/s4_1_sample_summary_233.csv              per-sample means, clean 233
    results/tables/s4_1_stats_cell_level_233.csv            organ tests per cell: Kruskal-Wallis + pairwise Mann-Whitney
    results/tables/s4_1_stats_sample_level_233.csv          the same on sample means
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import false_discovery_control, kruskal, mannwhitneyu

warnings.filterwarnings("ignore")
# Import constants/configuration
ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path.cwd()
sys.path.insert(0, str(ROOT))
from config import TABLES, IMMUNE_OBJ  # noqa: E402

ORGANS = ["Brain", "Liver", "Lung"]
TCELL_GENES = ["CD3D", "CD3E", "CD3G", "TRAC"]
SCDBL_MAX, SOLO_MAX = 0.3, 0.5
PIPELINE_COLS = ["scrublet_score", "scDblFinder_score", "solo_score", "n_doublet_calls",
                 "n_genes_by_counts", "total_counts", "pct_counts_mt"]


def expr(ad, gene):
    v = ad[:, gene].X
    return v.toarray().flatten() if hasattr(v, "toarray") else np.asarray(v).flatten()


# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 1. Load the scored neutrophils (step 3) and the immune object

cell = pd.read_csv(TABLES / "s3_1_neutrophil_scores_295.csv")
cols = json.loads((TABLES / "s3_1_score_cols.json").read_text())
score_cols, gene_cols = cols["score_cols"], cols["gene_cols"]

a = sc.read_h5ad(IMMUNE_OBJ)
neut = a[a.obs["cell_type"] == "Neutrophil"].copy()
raw = neut.raw.to_adata()

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 2. Flag T-cell genes and high doublet scores

flags = pd.DataFrame(index=neut.obs_names)
for g in TCELL_GENES:
    flags[g] = expr(raw, g) if g in raw.var_names else 0.0
for c in PIPELINE_COLS:
    flags[c] = neut.obs[c].values
flags["Tcell_pos"] = (flags[TCELL_GENES] > 0).any(axis=1)
flags["high_doublet"] = (flags["scDblFinder_score"] > SCDBL_MAX) | (flags["solo_score"] > SOLO_MAX)
flags["suspect"] = flags["Tcell_pos"] | flags["high_doublet"]
flags["clean"] = ~flags["suspect"]
flags = flags.reset_index().rename(columns={"index": "cell_id"})

cell = cell.merge(flags, on="cell_id", how="left")
clean = cell[cell["clean"]].copy()

print(f"T-cell genes: {int(cell['Tcell_pos'].sum())}   high doublet score: {int(cell['high_doublet'].sum())}   "
      f"removed (either): {int(cell['suspect'].sum())}   clean: {len(clean)} / {len(cell)}")
print("clean by organ:  ", dict(clean["organ"].value_counts().reindex(ORGANS)))
print("removed by organ:", dict(cell.loc[~cell["clean"], "organ"].value_counts().reindex(ORGANS)))

# check: macrophage genes should be rare in the clean set
for g in ["CD68", "CD163"]:
    if g in raw.var_names:
        e = pd.Series(expr(raw, g), index=neut.obs_names).loc[clean["cell_id"]]
        print(f"  {g} in the clean set: {(e > 0).mean() * 100:.1f}% of nuclei, mean {e.mean():.2f}")

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 3. Per-sample means and organ tests on the clean 233


def organ_tests(df, value_cols, level):
    """Kruskal-Wallis over the 3 organs + pairwise Mann-Whitney (two-sided); BH-FDR over the KW p."""
    min_n = 2 if level == "sample" else 3
    rows = []
    for col in value_cols:
        groups = {o: df.loc[df["organ"] == o, col].dropna() for o in ORGANS}  # pandas Series (mean below)
        enough = [g.values for g in groups.values() if len(g) >= min_n]
        kw = kruskal(*enough) if len(enough) >= 2 else (np.nan, np.nan)
        row = {"variable": col.replace("mean_", "").replace("score_", "").replace("expr_", ""),
               "level": level, "kruskal_wallis_p": kw[1], "kw_stat": kw[0]}
        for i, oa in enumerate(ORGANS):
            for ob in ORGANS[i + 1:]:
                ga, gb = groups[oa].values, groups[ob].values
                row[f"{oa}_vs_{ob}"] = (mannwhitneyu(ga, gb, alternative="two-sided")[1]
                                        if len(ga) >= min_n and len(gb) >= min_n else np.nan)
        for o in ORGANS:
            row[f"mean_{o}"] = groups[o].mean() if len(groups[o]) else np.nan
            row[f"n_{o}"] = len(groups[o])
        rows.append(row)
    out = pd.DataFrame(rows)
    valid = out["kruskal_wallis_p"].notna()
    out.loc[valid, "kw_p_fdr"] = false_discovery_control(out.loc[valid, "kruskal_wallis_p"].values)
    return out


samp = clean.groupby("sample_id").agg(organ=("organ", "first"), patient_id=("patient_id", "first"),
                                       n_cells=("cell_id", "size")).reset_index()
for c in score_cols + gene_cols:
    samp = samp.merge(clean.groupby("sample_id")[c].mean().rename(f"mean_{c}").reset_index(), on="sample_id")
print(f"clean samples: {len(samp)}  {dict(samp['organ'].value_counts())}")

stats_cell = organ_tests(clean, score_cols + gene_cols, "cell")
stats_samp = organ_tests(samp, [f"mean_{c}" for c in score_cols + gene_cols], "sample")

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 4. Output

cell.to_csv(TABLES / "s4_1_neutrophil_scores_295_flagged.csv", index=False)
(TABLES / "s4_1_clean_cell_ids.txt").write_text("\n".join(clean["cell_id"]))
clean.to_csv(TABLES / "s4_1_neutrophil_scores_233.csv", index=False)
samp.to_csv(TABLES / "s4_1_sample_summary_233.csv", index=False)
stats_cell.to_csv(TABLES / "s4_1_stats_cell_level_233.csv", index=False)
stats_samp.to_csv(TABLES / "s4_1_stats_sample_level_233.csv", index=False)
print(f"Wrote 6 files to {TABLES} (s4_1_*)")
