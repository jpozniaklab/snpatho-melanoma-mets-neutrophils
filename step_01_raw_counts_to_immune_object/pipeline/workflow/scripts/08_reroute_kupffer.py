"""Step 08: Re-cluster stromal compartment and reroute Kupffer macrophages (cluster 9) to immune."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helpers as H

p = snakemake.params
rr = p.reroute
comp = sc.read_h5ad(snakemake.input.h5ad)

stromal = H.subset_and_prepare(
    comp,
    column="compartment_final",
    values=["stromal"],
    n_top_genes=rr["n_top_genes"],
    batch_key=p.batch_key,
    n_pcs=p.n_pcs,
    seed=p.seed,
)
latent, _, _ = H.get_scvi_latent(
    stromal,
    batch_key=p.batch_key,
    scvi_cfg=p.scvi,
    artifact_name="stromal_scvi_latent.h5ad",
    saved_artifacts_dir=p.saved_artifacts_dir,
    seed=p.seed,
    n_latent=rr["n_latent"],
)
H.cluster_embedding(
    stromal,
    latent,
    n_neighbors=p.scvi["n_neighbors"],
    resolutions=rr["leiden_resolutions"],
    seed=p.seed,
)

# Move Kupffer macrophage cluster barcodes from stromal -> immune
clusters = [str(x) for x in rr["clusters"]]
kupffer_bc = stromal.obs_names[stromal.obs[rr["leiden_key"]].astype(str).isin(clusters)]
mask = np.asarray(comp.obs_names.isin(kupffer_bc))

cf = comp.obs["compartment_final"].astype(str).copy()
audit = pd.Series("", index=comp.obs_names)
cf[mask] = "immune"
audit[mask] = f"stromal:{'/'.join(clusters)}->immune:Kupffer_macrophage"

comp.obs["compartment_final"] = cf.astype("category")
comp.obs["compartment_reroute"] = audit.values
comp.write(snakemake.output.h5ad)
print(f"[reroute_kupffer] moved {int(mask.sum())} Kupffer nuclei stromal -> immune -> {snakemake.output.h5ad}")
