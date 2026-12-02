"""Shared utilities for scVI integration, clustering, subsetting, and model reuse."""

from __future__ import annotations

import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc


def _scvi_input(adata: ad.AnnData, batch_key: str) -> ad.AnnData:
    hvg = adata[:, adata.var["highly_variable"]].copy()
    hvg.X = hvg.layers["counts"].copy()
    hvg.obs[batch_key] = hvg.obs[batch_key].astype(str)
    return hvg


def _set_torch_threads(n_threads: int | None = None) -> None:
    import torch

    n = n_threads or int(os.environ.get("OMP_NUM_THREADS", "0")) or os.cpu_count() or 1
    torch.set_num_threads(int(n))


def get_scvi_latent(
    adata: ad.AnnData,
    batch_key: str,
    scvi_cfg: dict,
    artifact_name: str,
    saved_artifacts_dir: str = "",
    seed: int = 42,
    n_latent: int | None = None,
    reuse_threads: int | None = None,
) -> tuple[np.ndarray, object | None, dict]:
    """Return (latent, model_or_None, provenance_dict) by loading a saved model/latent or training."""
    import scvi

    # Match the exact CPU thread count used when each saved model was run (float32 reduction order)
    _set_torch_threads(reuse_threads if saved_artifacts_dir else None)
    rec = {"artifact": artifact_name, "mode": "trained"}

    if saved_artifacts_dir:
        artifact = Path(saved_artifacts_dir) / artifact_name

        if artifact.is_dir() and (artifact / "model.pt").exists():
            hvg = _scvi_input(adata, batch_key)
            model = scvi.model.SCVI.load(str(artifact), adata=hvg, accelerator="cpu")
            latent = np.asarray(model.get_latent_representation(), dtype=np.float32)
            rec.update(mode="loaded_model", model=str(artifact))
            print(f"[scvi:{artifact_name}] loaded saved model from {artifact}")
            return latent, model, rec

        if artifact.is_file() and artifact.suffix == ".h5ad":
            prev = ad.read_h5ad(artifact, backed="r")
            if prev.n_obs == adata.n_obs and len(prev.obs_names.intersection(adata.obs_names)) == adata.n_obs:
                lat = pd.DataFrame(np.asarray(prev.obsm["X_scvi"]), index=prev.obs_names)
                latent = lat.loc[adata.obs_names].to_numpy(dtype=np.float32)
                rec.update(mode="saved_latent", source=str(artifact))
                print(f"[scvi:{artifact_name}] loaded saved latent from {artifact}")
                return latent, None, rec

    scvi.settings.seed = seed
    hvg = _scvi_input(adata, batch_key)
    scvi.model.SCVI.setup_anndata(hvg, batch_key=batch_key, layer="counts")
    model = scvi.model.SCVI(hvg, n_latent=n_latent or scvi_cfg["n_latent"])
    plan = {
        "max_epochs": scvi_cfg["max_epochs"],
        "early_stopping": scvi_cfg["early_stopping"],
        "accelerator": scvi_cfg.get("accelerator", "cpu"),
        "batch_size": scvi_cfg.get("batch_size", 1024),
    }
    try:
        model.train(datasplitter_kwargs={"num_workers": scvi_cfg.get("num_workers", 4)}, **plan)
    except TypeError:
        model.train(num_workers=scvi_cfg.get("num_workers", 4), **plan)

    latent = np.asarray(model.get_latent_representation(), dtype=np.float32)
    print(f"[scvi:{artifact_name}] trained scVI ({latent.shape})")
    return latent, model, rec


def save_model_and_record(model, model_dir: str | Path, rec: dict) -> None:
    model_dir = Path(model_dir)
    model_dir.mkdir(parents=True, exist_ok=True)
    if model is not None:
        model.save(str(model_dir), overwrite=True)
    (model_dir / "reuse.json").write_text(json.dumps(rec, indent=2))


def cluster_embedding(
    adata: ad.AnnData,
    embedding: np.ndarray,
    n_neighbors: int = 15,
    resolutions: list[float] = (0.3, 0.5, 0.8, 1.0),
    seed: int = 42,
) -> None:
    """Attach X_scvi, build kNN graph, UMAP, and Leiden clusterings in place."""
    adata.obsm["X_scvi"] = np.asarray(embedding, dtype=np.float32)
    sc.pp.neighbors(
        adata, use_rep="X_scvi", n_neighbors=n_neighbors,
        key_added="neighbors_scvi", random_state=seed,
    )
    sc.tl.umap(adata, neighbors_key="neighbors_scvi", random_state=seed)
    adata.obsm["X_umap_scvi"] = adata.obsm["X_umap"].copy()
    for res in resolutions:
        sc.tl.leiden(
            adata,
            neighbors_key="neighbors_scvi",
            key_added=f"leiden_scvi_r{res}",
            resolution=res,
            random_state=seed,
            flavor="igraph",
            n_iterations=2,
            directed=False,
        )


def subset_and_prepare(
    parent: ad.AnnData,
    column: str,
    values: list[str],
    n_top_genes: int,
    batch_key: str,
    n_pcs: int = 50,
    seed: int = 42,
) -> ad.AnnData:
    """Subset a compartment, clear parent embeddings, filter expressed genes, and run HVG + PCA."""
    mask = parent.obs[column].astype(str).isin([str(v) for v in values]).to_numpy()
    sub = parent[mask].copy()

    for k in [k for k in sub.obsm if k.startswith(("X_pca", "X_scvi", "X_umap"))]:
        del sub.obsm[k]
    for k in list(sub.obsp):
        del sub.obsp[k]
    for k in [k for k in sub.uns if k.startswith(("neighbors", "leiden", "umap", "pca"))]:
        del sub.uns[k]

    np.random.seed(seed)
    sc.pp.filter_genes(sub, min_cells=3)  # filters .X and layers['counts']; keeps .raw intact
    bk = batch_key if batch_key in sub.obs.columns else None
    try:
        sc.pp.highly_variable_genes(sub, flavor="seurat_v3", n_top_genes=n_top_genes, batch_key=bk, layer="counts")
    except Exception:
        sc.pp.highly_variable_genes(sub, flavor="seurat_v3", n_top_genes=n_top_genes, batch_key=None, layer="counts")

    hvg = sub[:, sub.var["highly_variable"]].copy()
    sc.pp.scale(hvg, max_value=10)
    sc.tl.pca(hvg, n_comps=min(n_pcs, hvg.n_vars - 1), svd_solver="arpack")
    sub.obsm["X_pca"] = hvg.obsm["X_pca"]
    return sub
