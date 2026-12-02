#!/usr/bin/env python
"""
Env: scpython_snpatho
Builds the deposited neutrophil analysis object (AnnData .h5ad):
    neutrophils_clean_233.h5ad   233 high-confidence neutrophils (Brain 40 / Liver 157 / Lung 36)

Keeps .X / .raw (PFlog1pPF log-normalized), layers['counts'] (raw counts), the immune-node
scVI latent (X_scvi), and computes a neutrophil UMAP on X_scvi.

Input:
    09_node_immune_applied.h5ad (step 1)
    results/tables/s4_1_clean_cell_ids.txt, s4_1_neutrophil_scores_233.csv (step 4)
Output:
    results/objects/neutrophils_clean_233.h5ad
"""
import sys
import warnings
from pathlib import Path

import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path.cwd()
sys.path.insert(0, str(ROOT))
from config import TABLES, OBJECTS, IMMUNE_OBJ  # noqa: E402

N_NEIGHBORS = 15
RANDOM_STATE = 0
DESCRIPTION_233 = (
    "snPATHO melanoma-met neutrophils, clean set (doublet/T-cell-"
    "contaminated cells removed). X=PFlog1pPF log-norm; layers['counts']=raw counts. "
    "Scores via scanpy score_genes on all 58,218 immune nuclei. "
    "n=233 (Brain 40/Liver 157/Lung 36)."
)

# 1. Load immune object and clean neutrophil IDs / scores
print("Loading object ...")
a = sc.read_h5ad(IMMUNE_OBJ)
clean_ids = (TABLES / "s4_1_clean_cell_ids.txt").read_text().split()
scores_233 = pd.read_csv(TABLES / "s4_1_neutrophil_scores_233.csv").set_index("cell_id")

# 2. Subset to the 233 clean neutrophils and attach public metadata + scores
neut = a[a.obs_names.isin(clean_ids) & (a.obs["cell_type"] == "Neutrophil")].copy()
assert neut.n_obs == 233, neut.n_obs

obs = pd.DataFrame({
    "organ": neut.obs["organ_site"].astype(str),
    "sample_id": neut.obs["snpatho_id"].astype(str),
    "patient": neut.obs["patient_id"].astype(str),
    "n_genes": neut.obs["n_genes_by_counts"].astype(int),
    "total_counts": neut.obs["total_counts"].astype(float),
    "pct_mito": neut.obs["pct_counts_mt"].astype(float),
    "cell_type": "Neutrophil",
}, index=neut.obs_names)
for col in [c for c in scores_233.columns if c.startswith("score_")]:
    obs[col] = scores_233.reindex(obs.index)[col].values

# 3. Compute UMAP on X_scvi, slim auxiliary slots, and write
neut.obs = obs
sc.pp.neighbors(neut, use_rep="X_scvi", n_neighbors=N_NEIGHBORS, random_state=RANDOM_STATE)
sc.tl.umap(neut, random_state=RANDOM_STATE)
neut.obsm = {"X_umap": neut.obsm["X_umap"], "X_scvi": neut.obsm["X_scvi"]}
neut.uns = {"description": DESCRIPTION_233}
for k in ("varm", "obsp"):
    if hasattr(neut, k):
        getattr(neut, k).clear()

out_path = OBJECTS / "neutrophils_clean_233.h5ad"
neut.write_h5ad(out_path)
print(f"Wrote {out_path}  ({neut.n_obs} cells x {neut.n_vars} genes, {out_path.stat().st_size / 1e6:.1f} MB)")
print("Counts per organ:", obs["organ"].value_counts().to_dict())
