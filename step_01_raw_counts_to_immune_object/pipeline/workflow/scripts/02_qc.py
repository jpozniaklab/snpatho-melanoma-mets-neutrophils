"""Step 02: Quality control filtering for snPATHO-seq nuclei."""

import numpy as np
import scanpy as sc

p = snakemake.params
sc.settings.seed = p.seed

adata = sc.read_h5ad(snakemake.input.h5ad)
n_cells_0, n_genes_0 = adata.n_obs, adata.n_vars

adata.var["mt"] = adata.var_names.str.startswith(p.mito_prefix)
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

pct_mt = adata.obs["pct_counts_mt"].to_numpy()
n_genes = adata.obs["n_genes_by_counts"].to_numpy()
high_cut = float(np.percentile(n_genes, p.max_genes_percentile))

keep = (pct_mt < p.max_pct_mt) & (n_genes >= p.min_genes) & (n_genes <= high_cut)
adata = adata[keep].copy()
sc.pp.filter_genes(adata, min_cells=p.min_cells_per_gene)

# Recompute QC metrics on the retained nuclei and genes
adata.var["mt"] = adata.var_names.str.startswith(p.mito_prefix)
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

adata.write(snakemake.output.h5ad)
print(
    f"[qc] cells {n_cells_0} -> {adata.n_obs} (high-gene cutoff {high_cut:.0f}); "
    f"genes {n_genes_0} -> {adata.n_vars} -> {snakemake.output.h5ad}"
)
