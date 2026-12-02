"""Step 05: Full-cohort scVI batch integration, kNN graph, UMAP, and Leiden clustering."""

import sys
from pathlib import Path

import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helpers as H

p = snakemake.params
adata = sc.read_h5ad(snakemake.input.h5ad)

latent, model, rec = H.get_scvi_latent(
    adata,
    batch_key=p.batch_key,
    scvi_cfg=p.scvi,
    artifact_name="scvi_all_model",
    saved_artifacts_dir=p.saved_artifacts_dir,
    seed=p.seed,
    reuse_threads=1,
)
H.save_model_and_record(model, snakemake.output.model, rec)
H.cluster_embedding(
    adata,
    latent,
    n_neighbors=p.scvi["n_neighbors"],
    resolutions=p.scvi["leiden_resolutions"],
    seed=p.seed,
)

adata.write(snakemake.output.h5ad)
print(f"[integrate] {adata.n_obs} cells, latent {latent.shape} -> {snakemake.output.h5ad}")
