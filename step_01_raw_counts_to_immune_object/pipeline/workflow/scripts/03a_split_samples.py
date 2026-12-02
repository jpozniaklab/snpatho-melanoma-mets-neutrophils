"""Step 03a: Split QC-filtered counts per sample into h5ad (Scrublet) and MTX (scDblFinder)."""

from pathlib import Path

import pandas as pd
import scanpy as sc
from scipy.io import mmwrite

p = snakemake.params
adata = sc.read_h5ad(snakemake.input.h5ad)
out_h5ad = Path(p.outdir_h5ad)
out_mtx = Path(p.outdir_mtx)
out_h5ad.mkdir(parents=True, exist_ok=True)
out_mtx.mkdir(parents=True, exist_ok=True)

for sample in p.samples:
    sub = adata[adata.obs[p.sample_key].astype(str) == str(sample)].copy()
    sub.write(out_h5ad / f"{sample}.h5ad")

    d = out_mtx / str(sample)
    d.mkdir(exist_ok=True)
    mmwrite(str(d / "matrix.mtx"), sub.X.T)  # genes x cells
    pd.Series(sub.obs_names).to_csv(d / "barcodes.tsv", sep="\t", header=False, index=False)
    pd.Series(sub.var_names).to_csv(d / "features.tsv", sep="\t", header=False, index=False)
    print(f"[split] {sample}: {sub.n_obs} cells")
