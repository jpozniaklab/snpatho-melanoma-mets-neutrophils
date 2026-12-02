"""Step 03d: SOLO doublet detection (loads saved_artifacts/solo_results.csv if set, else trains)."""

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

p = snakemake.params
np.random.seed(p.seed)

if p.saved_artifacts_dir:
    src = Path(p.saved_artifacts_dir) / "solo_results.csv"
    obs_names = sc.read_h5ad(snakemake.input.h5ad, backed="r").obs_names
    df = pd.read_csv(src, index_col=0)
    if set(df.index) != set(obs_names):
        raise ValueError(f"Saved SOLO table ({len(df)} cells) does not match QC cells ({len(obs_names)})")
    df = df.loc[obs_names]
    df.to_csv(snakemake.output.csv)
    print(f"[solo] reused {int(df['solo_doublet'].sum())}/{len(df)} doublets from {src}")
    sys.exit(0)

import scvi
import torch

torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "0")) or os.cpu_count() or 1)

adata = sc.read_h5ad(snakemake.input.h5ad)
work = adata.copy()
work.layers["counts"] = work.X.copy()
sc.pp.normalize_total(work, target_sum=1e4)
sc.pp.log1p(work)
sc.pp.highly_variable_genes(work, batch_key=p.sample_key, n_top_genes=p.n_top_genes)

hvg = work[:, work.var["highly_variable"]].copy()
hvg.X = hvg.layers["counts"].copy()
hvg.obs[p.sample_key] = hvg.obs[p.sample_key].astype(str)

scvi.model.SCVI.setup_anndata(hvg, batch_key=p.sample_key)
vae = scvi.model.SCVI(hvg, n_latent=p.n_latent)
vae.train(max_epochs=p.scvi_max_epochs, early_stopping=True, accelerator=p.accelerator)

results = []
for sample in sorted(hvg.obs[p.sample_key].unique()):
    barcodes = hvg.obs_names[hvg.obs[p.sample_key] == sample]
    try:
        solo = scvi.external.SOLO.from_scvi_model(vae, restrict_to_batch=sample)
        solo.train(max_epochs=p.solo_max_epochs, early_stopping=True, accelerator=p.accelerator)
        preds = solo.predict()
        df = pd.DataFrame({
            "barcode": barcodes,
            "sample": sample,
            "solo_score": preds["doublet"].values,
            "solo_doublet": preds.idxmax(axis=1).values == "doublet",
        }, index=barcodes)
    except Exception as e:
        print(f"[solo] WARNING {sample} failed: {e}")
        df = pd.DataFrame(
            {"barcode": barcodes, "sample": sample, "solo_score": np.nan, "solo_doublet": False},
            index=barcodes,
        )
    results.append(df)

out = pd.concat(results)
out.to_csv(snakemake.output.csv)
print(f"[solo] {int(out['solo_doublet'].sum())}/{len(out)} doublets -> {snakemake.output.csv}")
