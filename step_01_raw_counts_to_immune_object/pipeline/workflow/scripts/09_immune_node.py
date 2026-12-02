"""Step 09: Subset immune compartment, run scVI + Leiden clustering, and assign cell_type labels."""

import sys
from pathlib import Path

import pandas as pd
import scanpy as sc
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helpers as H

p = snakemake.params
node_cfg = p.node
comp = sc.read_h5ad(snakemake.input.h5ad)

immune = H.subset_and_prepare(
    comp,
    column="compartment_final",
    values=["immune"],
    n_top_genes=node_cfg["n_top_genes"],
    batch_key=p.batch_key,
    n_pcs=p.n_pcs,
    seed=p.seed,
)
latent, model, rec = H.get_scvi_latent(
    immune,
    batch_key=p.batch_key,
    scvi_cfg=p.scvi,
    artifact_name="scvi_immune_model",
    saved_artifacts_dir=p.saved_artifacts_dir,
    seed=p.seed,
    n_latent=node_cfg["n_latent"],
    reuse_threads=16,
)
H.save_model_and_record(model, snakemake.output.model, rec)
H.cluster_embedding(
    immune,
    latent,
    n_neighbors=p.scvi["n_neighbors"],
    resolutions=node_cfg["leiden_resolutions"],
    seed=p.seed,
)

# Apply committed cluster -> cell_type mapping (fails loudly if any cluster is unmapped)
mapping = yaml.safe_load(open(snakemake.input.labels))
leiden_key = mapping["leiden_key"]
labels = {str(k): v for k, v in mapping["labels"].items()}

cl = immune.obs[leiden_key].astype(str)
missing = set(cl.unique()) - set(labels)
if missing:
    raise ValueError(f"Unmapped clusters in {leiden_key}: {sorted(missing)}")

immune.obs["cell_type"] = cl.map(lambda c: str(labels[c].get("label", "unassigned"))).astype(str)
dropped_bc = []
reason = pd.Series("", index=immune.obs_names)
for c, spec in labels.items():
    if spec.get("drop"):
        sel = (cl == c).to_numpy()
        dropped_bc.extend(immune.obs_names[sel])
        reason[sel] = str(spec.get("contamination_reason", "manual_drop"))
        immune.obs.loc[sel, "cell_type"] = "dropped"

immune.obs["dropped"] = immune.obs_names.isin(dropped_bc)
immune.obs["contamination_flag"] = immune.obs["dropped"]
immune.obs["contamination_reason"] = reason.values

immune.write(snakemake.output.h5ad)
n_neut = int((immune.obs["cell_type"] == "Neutrophil").sum())
print(f"[immune_node] {immune.n_obs} immune nuclei ({n_neut} Neutrophil) -> {snakemake.output.h5ad}")
