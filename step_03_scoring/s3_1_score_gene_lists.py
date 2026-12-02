#!/usr/bin/env python
"""
Env: scpython_snpatho
Starting from the general object and after subsetting immune cells, this script works only on the n=295 neutrophils.
Each gene list is scored on ALL immune nuclei (score_genes bins genes by their expression over the
cells it is given), then the 295 neutrophils are kept.

Input:
    09_node_immune_applied.h5ad (step 1; 58,218 immune nuclei, 295 labelled Neutrophil)
        .raw = PFlog1pPF log-normalised expression, all genes. Scoring via scanpy score_genes (use_raw=True).
    results/tables/s2_1_gene_lists.json (step 2)
Output:
    results/tables/s3_1_neutrophil_scores_295.csv   one row per neutrophil: organ, sample, patient,
                                                    8 scores, expression of 12 marker genes
    results/tables/s3_1_score_cols.json             names of the score and gene columns (read by s4_1)
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import scanpy as sc

warnings.filterwarnings("ignore")
# Import constants/configuration
ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path.cwd()
sys.path.insert(0, str(ROOT))
from config import TABLES, IMMUNE_OBJ  # noqa: E402

MIN_GENES = 3         # a list needs at least this many genes in the data to be scored
RANDOM_STATE = 0      # score_genes control-gene sampling (scanpy default)
MARKER_GENES = ["S100A9", "S100A8", "S100A12", "CSF3R", "SELL", "CXCR4", "CXCR2",
                "CEACAM8", "FCGR3B", "MMP9", "MPO", "ELANE"]

SIGS = json.loads((TABLES / "s2_1_gene_lists.json").read_text())

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 1. Load the immune object

print("Loading object ...")
a = sc.read_h5ad(IMMUNE_OBJ)
raw_genes = set(a.raw.var_names)

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 2. Score each gene list on all immune nuclei

score_cols = []


def score(name, gene_list):
    present = [g for g in gene_list if g in raw_genes]
    if len(present) < MIN_GENES:
        print(f"  SKIP {name}: only {len(present)} genes present")
        return
    sc.tl.score_genes(a, gene_list=present, score_name=name, use_raw=True, random_state=RANDOM_STATE)
    score_cols.append(name)
    print(f"  {name:34s} {len(present)}/{len(gene_list)} genes")


print("Scoring gene lists (use_raw=True) ...")
mat = SIGS["maturity_signatures"]
score("score_neut_immature", mat["immature_neutrophils"]["genes"])
score("score_neut_mature", mat["mature_neutrophils"]["genes"])
for hub, info in SIGS["NeuMap_hub_signatures"]["clusters"].items():
    score(f"score_NeuMap_{hub.replace('hub_hs_', '')}", info["genes"])

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 3. Keep the neutrophils and add the expression of the marker genes

neut = a[a.obs["cell_type"] == "Neutrophil"].copy()
print(f"\nNeutrophils: {neut.n_obs}  ", dict(neut.obs["organ_site"].value_counts()))
rawn = neut.raw.to_adata()
gene_cols = []
for g in MARKER_GENES:
    if g in rawn.var_names:
        v = rawn[:, g].X
        neut.obs[f"expr_{g}"] = v.toarray().flatten() if hasattr(v, "toarray") else np.asarray(v).flatten()
        gene_cols.append(f"expr_{g}")

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 4. Output

cell = neut.obs[score_cols + gene_cols].copy()
cell.insert(0, "cell_id", neut.obs_names)
cell.insert(1, "organ", neut.obs["organ_site"].astype(str).values)
cell.insert(2, "sample_id", neut.obs["snpatho_id"].astype(str).values)
cell.insert(3, "patient_id", neut.obs["patient_id"].astype(str).values)
cell_path = TABLES / "s3_1_neutrophil_scores_295.csv"
cell.to_csv(cell_path, index=False)
print(f"Wrote {cell_path} ({len(cell)} cells)")

cols_path = TABLES / "s3_1_score_cols.json"
cols_path.write_text(json.dumps({"score_cols": score_cols, "gene_cols": gene_cols, "marker_genes": MARKER_GENES}, indent=2))
print(f"Wrote {cols_path}")
