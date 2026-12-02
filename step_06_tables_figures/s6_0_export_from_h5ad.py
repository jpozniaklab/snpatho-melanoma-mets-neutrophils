#!/usr/bin/env python
"""
Env: scpython_snpatho
Standalone helper to reproduce Fig. 7G-H and Supp. Fig. 7K-P directly from the
KU Leuven RDR deposit (`neutrophils_clean_233.h5ad`) without needing raw counts
or the full immune object.

Exports `results/tables/s4_1_neutrophil_scores_233.csv` (the exact input table
read by `s6_2_violin_panels.R`) from `neutrophils_clean_233.h5ad`.

Usage:
    python  step_06_tables_figures/s6_0_export_from_h5ad.py path/to/neutrophils_clean_233.h5ad
    Rscript step_06_tables_figures/s6_2_violin_panels.R
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path.cwd()
sys.path.insert(0, str(ROOT))
from config import DATA, OBJECTS, TABLES  # noqa: E402

GENES = ["S100A9", "S100A8"]

if len(sys.argv) > 1:
    h5ad_path = Path(sys.argv[1])
elif (DATA / "neutrophils_clean_233.h5ad").exists():
    h5ad_path = DATA / "neutrophils_clean_233.h5ad"
else:
    h5ad_path = OBJECTS / "neutrophils_clean_233.h5ad"

if not h5ad_path.exists():
    raise FileNotFoundError(
        f"Could not find {h5ad_path}. Pass the path to neutrophils_clean_233.h5ad as an argument."
    )

neut = ad.read_h5ad(h5ad_path)
assert neut.n_obs == 233, f"Expected 233 neutrophils, found {neut.n_obs}"

score_cols = [c for c in neut.obs.columns if c.startswith("score_")]
out = pd.DataFrame({
    "cell_id": neut.obs_names.astype(str),
    "organ": neut.obs["organ"].astype(str).values,
    "sample_id": neut.obs["sample_id"].astype(str).values,
    "patient_id": neut.obs["patient"].astype(str).values,
})
for col in score_cols:
    out[col] = neut.obs[col].values

raw = neut.raw.to_adata()
for gene in GENES:
    v = raw[:, gene].X
    out[f"expr_{gene}"] = v.toarray().flatten() if hasattr(v, "toarray") else np.asarray(v).flatten()

out_csv = TABLES / "s4_1_neutrophil_scores_233.csv"
out.to_csv(out_csv, index=False)
print(f"Exported {len(out)} neutrophils from {h5ad_path} -> {out_csv}")
