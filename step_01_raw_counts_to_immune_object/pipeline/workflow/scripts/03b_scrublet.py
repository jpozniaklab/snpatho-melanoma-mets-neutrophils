"""Step 03b: Per-sample Scrublet doublet detection."""

import numpy as np
import pandas as pd
import scanpy as sc
import scrublet as scr

p = snakemake.params
sample = snakemake.wildcards.sample
adata = sc.read_h5ad(snakemake.input.h5ad)

scrub = scr.Scrublet(adata.X, expected_doublet_rate=p.expected_doublet_rate)
scores, calls = scrub.scrub_doublets(
    min_counts=p.min_counts,
    min_cells=p.min_cells,
    min_gene_variability_pctl=p.min_gene_variability_pctl,
    n_prin_comps=p.n_prin_comps,
)
if calls is None:
    calls = np.zeros(adata.n_obs, dtype=bool)

df = pd.DataFrame({
    "barcode": adata.obs_names,
    "sample": sample,
    "scrublet_score": scores,
    "scrublet_doublet": np.asarray(calls, dtype=bool),
})
df.to_csv(snakemake.output.csv, index=False)
print(f"[scrublet] {sample}: {int(df['scrublet_doublet'].sum())}/{len(df)} doublets")
