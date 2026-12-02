"""Step 04: PFlog1pPF normalization (Booeshaghi et al., Pachter lab), HVG selection, and PCA."""

import numpy as np
import scanpy as sc
import scipy.sparse as sp
from scipy.optimize import curve_fit


def fit_overdispersion(counts) -> float:
    """Estimate negative-binomial overdispersion alpha in var = mu + alpha * mu^2."""
    c = counts.tocsc() if sp.issparse(counts) else sp.csc_matrix(counts)
    mu = np.asarray(c.mean(0)).ravel()
    sq = c.copy()
    sq.data = sq.data ** 2
    var = np.asarray(sq.mean(0)).ravel() - mu ** 2
    mask = mu > 0
    alpha, _ = curve_fit(lambda x, a: x + a * x ** 2, mu[mask], var[mask], p0=[1.0], maxfev=10000)
    return float(alpha[0])


p = snakemake.params
np.random.seed(p.seed)
sc.settings.seed = p.seed

adata = sc.read_h5ad(snakemake.input.h5ad)
adata.layers["counts"] = adata.X.copy()

# PF -> log1p with delta-method target K = 4 * alpha * mean_UMI (stays sparse)
counts = adata.X if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
s = float(np.asarray(counts.sum(1)).ravel().mean())
alpha = fit_overdispersion(counts)
K = 4.0 * alpha * s
row_sum = np.asarray(counts.sum(1)).ravel()
row_sum[row_sum == 0] = 1.0
pf = (sp.diags(K / row_sum) @ counts.tocsr()).tocsr()
pf.data = np.log1p(pf.data)
adata.X = pf

sc.pp.highly_variable_genes(adata, batch_key=p.hvg_batch_key, n_top_genes=p.n_top_genes)
adata.raw = adata  # normalized, unscaled full gene matrix for scoring and markers

# Per-cell centering (3rd PFlog1pPF step) on the HVG subset before PCA
hvg = adata[:, adata.var["highly_variable"]].copy()
dense = hvg.X.toarray() if sp.issparse(hvg.X) else np.asarray(hvg.X)
dense = dense.astype(np.float32, copy=False)
dense -= dense.mean(axis=1, keepdims=True)
hvg.X = dense
sc.tl.pca(hvg, n_comps=p.n_pcs, svd_solver="arpack")

adata.obsm["X_pca"] = hvg.obsm["X_pca"]
adata.uns["pca"] = hvg.uns["pca"]
full_pcs = np.zeros((adata.n_vars, p.n_pcs), dtype=np.float32)
full_pcs[adata.var["highly_variable"].to_numpy(), :] = hvg.varm["PCs"]
adata.varm["PCs"] = full_pcs
adata.uns["preprocess_info"] = {
    "alpha": alpha,
    "s": s,
    "K": K,
    "pseudocount_y0": 1.0 / (4.0 * alpha),
    "n_hvg": int(adata.var["highly_variable"].sum()),
    "n_pcs": int(p.n_pcs),
    "cumvar_at_npcs": float(np.cumsum(adata.uns["pca"]["variance_ratio"])[-1]),
}

adata.write(snakemake.output.h5ad)
print(f"[preprocess] alpha={alpha:.4f}, K={K:.1f}, HVGs={adata.uns['preprocess_info']['n_hvg']} -> {snakemake.output.h5ad}")
