"""Step 03e: Consensus doublet filter (remove nuclei flagged by >= 2 of 3 callers)."""

import pandas as pd
import scanpy as sc

adata = sc.read_h5ad(snakemake.input.h5ad)
min_agreement = snakemake.params.min_agreement

dfs = [
    pd.concat([pd.read_csv(f, index_col="barcode") for f in snakemake.input.scrublet]),
    pd.concat([pd.read_csv(f, index_col="barcode") for f in snakemake.input.scdblfinder]),
    pd.read_csv(snakemake.input.solo, index_col=0),
]

for df in dfs:
    aligned = df.reindex(adata.obs_names)
    for col in df.columns:
        if col.endswith("_doublet"):
            adata.obs[col] = aligned[col].fillna(False).astype(bool).values
        elif col.endswith("_score"):
            adata.obs[col] = aligned[col].values

doublet_cols = ["scrublet_doublet", "scDblFinder_doublet", "solo_doublet"]
n_calls = sum(adata.obs[c].astype(int) for c in doublet_cols)
adata.obs["n_doublet_calls"] = n_calls
adata.obs["is_doublet"] = n_calls >= min_agreement

clean = adata[~adata.obs["is_doublet"]].copy()
doublets = adata[adata.obs["is_doublet"]].copy()
doublets.write(snakemake.output.doublets)
clean.write(snakemake.output.clean)
print(f"[consensus] removed {doublets.n_obs}/{adata.n_obs} doublets; kept {clean.n_obs} clean nuclei")
