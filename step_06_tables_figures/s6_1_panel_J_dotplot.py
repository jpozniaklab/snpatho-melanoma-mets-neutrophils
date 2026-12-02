#!/usr/bin/env python
"""
Env: scpython_snpatho
Supp. Fig. 7J: dot plot of 8 granulocyte markers, neutrophils vs the other immune cell types.
    dot size   = % of nuclei expressing the gene (> 0)
    dot colour = mean log-normalised expression, scaled per gene to its highest cell type
The Neutrophil column uses the 233 clean neutrophils (the 62 removed in step 4 are left out);
the other columns use every nucleus of that cell type in the immune object.

Input:
    09_node_immune_applied.h5ad (step 1): .raw expression and cell_type
    results/tables/s4_1_clean_cell_ids.txt (step 4)
Output:
    results/tables/s6_1_panel_J_marker_table.csv   mean and % expressing, per gene and cell type
    results/figures/s6_1_panel_J_dotplot.pdf
"""
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402

warnings.filterwarnings("ignore")
# Import constants/configuration
ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path.cwd()
sys.path.insert(0, str(ROOT))
from config import TABLES, FIGURES, IMMUNE_OBJ  # noqa: E402

MARKERS = ["S100A9", "S100A8", "S100A12", "CSF3R", "FCGR3B", "CXCR2", "CXCR1", "MMP9"]
W2R = LinearSegmentedColormap.from_list("w2r", ["#f7f7f7", "#b2182b"])  # white -> red
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "Nimbus Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "axes.linewidth": 0.8, "axes.edgecolor": "#333333",
    "axes.grid": True, "axes.grid.axis": "y", "grid.color": "#d9d9d9", "grid.linewidth": 0.6,
    "axes.axisbelow": True, "font.size": 9, "xtick.color": "#1b2838", "ytick.color": "#1b2838",
})

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 1. Mean and % expressing per cell type

print("Loading immune object ...")
a = sc.read_h5ad(IMMUNE_OBJ)
raw = a.raw.to_adata()
cell_type = a.obs["cell_type"]
cell_types = [c for c in cell_type.cat.categories if c != "dropped"]

clean_ids = set((TABLES / "s4_1_clean_cell_ids.txt").read_text().split())
removed = (cell_type == "Neutrophil").values & ~a.obs_names.isin(clean_ids)
assert len(clean_ids) == 233 and removed.sum() == 62, (len(clean_ids), removed.sum())

rows = []
for g in MARKERS:
    v = raw[:, g].X
    e = v.toarray().flatten() if hasattr(v, "toarray") else np.asarray(v).flatten()
    row = {"gene": g}
    for ct in cell_types:
        m = (cell_type == ct).values & ~removed
        row[f"mean_{ct}"] = round(float(e[m].mean()), 3)
        row[f"pct_{ct}"] = round(float((e[m] > 0).mean() * 100), 1)
    rows.append(row)
table = pd.DataFrame(rows)
table.to_csv(TABLES / "s6_1_panel_J_marker_table.csv", index=False)

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 2. Dot plot (Neutrophil first, then the other cell types)

order = ["Neutrophil"] + [c for c in cell_types if c != "Neutrophil"]
t = table.set_index("gene")
mean_mat = t[[f"mean_{c}" for c in order]].set_axis(order, axis=1)
pct_mat = t[[f"pct_{c}" for c in order]].set_axis(order, axis=1)

fig, ax = plt.subplots(figsize=(7.5, 4.2), facecolor="white")
for yi, g in enumerate(MARKERS):
    mx = mean_mat.loc[g].max() or 1
    for xi, ct in enumerate(order):
        ax.scatter(xi, yi, s=12 + pct_mat.loc[g, ct] * 6, c=[W2R(mean_mat.loc[g, ct] / mx)],
                   edgecolors="#888", linewidth=0.35, clip_on=False)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=90, fontsize=8)
ax.set_yticks(range(len(MARKERS)))
ax.set_yticklabels(MARKERS, fontsize=9)
ax.invert_yaxis()
ax.axvline(0.5, color="black", lw=0.9, ls="--")
ax.margins(x=0.04, y=0.10)  # pad the edges so the largest dots are not clipped
ax.set_title("Marker specificity (dot = % expressing, colour = mean expr)", fontsize=10, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(length=0)
fig.colorbar(ScalarMappable(norm=Normalize(0, 1), cmap=W2R), ax=ax, fraction=0.025, pad=0.02,
             label="mean (per-gene scaled)")
fig.tight_layout()
out = FIGURES / "s6_1_panel_J_dotplot.pdf"
fig.savefig(out, bbox_inches="tight", facecolor="white", dpi=300)
print(f"Wrote {out}")
