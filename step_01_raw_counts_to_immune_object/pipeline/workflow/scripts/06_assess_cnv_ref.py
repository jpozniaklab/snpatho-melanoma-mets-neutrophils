"""Step 06: Score cell-type signatures, build 3-tier diploid CNV reference, and export for HoneyBADGER."""

from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
import yaml


def stratified_sample(adata, mask, max_total, group_col, rng):
    """Sample up to max_total cells from mask, balanced across patients."""
    candidates = adata.obs_names[mask]
    if len(candidates) <= max_total:
        return list(candidates)
    groups = adata.obs.loc[candidates, group_col]
    per_group = max(1, max_total // groups.nunique())
    sampled = []
    for _, idx in groups.groupby(groups, observed=True):
        sampled.extend(rng.choice(idx.index.to_numpy(), min(len(idx), per_group), replace=False))
    remaining = max_total - len(sampled)
    if remaining > 0:
        leftover = np.setdiff1d(candidates.to_numpy(), np.array(sampled))
        if leftover.size:
            sampled.extend(rng.choice(leftover, min(remaining, leftover.size), replace=False))
    return sampled


p = snakemake.params
signatures = yaml.safe_load(open(p.signatures_file))
adata = sc.read_h5ad(snakemake.input.h5ad)

# 1. Score all signatures on .raw (PFlog1pPF normalized expression)
universe = set(adata.raw.var_names) if adata.raw is not None else set(adata.var_names)
for cat_sigs in signatures.values():
    for name, genes in cat_sigs.items():
        present = [g for g in genes if g in universe]
        if present:
            sc.tl.score_genes(adata, gene_list=present, score_name=f"score_{name}", use_raw=True, random_state=p.seed)

# 2. Build 3-tier diploid reference (immune, stromal, organ-parenchymal)
ref_cfg = p.reference
rng = np.random.default_rng(p.seed)
mal_cols = [f"score_{n}" for n in signatures["malignant"] if f"score_{n}" in adata.obs.columns]
max_mal = adata.obs[mal_cols].max(axis=1)
low_mal = max_mal < ref_cfg["low_malignant_max"]
sig_q = ref_cfg["signature_quantile"]
gate = ref_cfg.get("gate", "relative")


def high_and_clear(sig):
    col = f"score_{sig}"
    if col not in adata.obs.columns:
        return pd.Series(False, index=adata.obs_names)
    is_high = adata.obs[col] > adata.obs[col].quantile(sig_q)
    clears = low_mal if gate == "absolute" else (low_mal | (adata.obs[col] > max_mal))
    return is_high & clears


is_immune = high_and_clear("Immune")
is_stromal = pd.Series(False, index=adata.obs_names)
for sig in ref_cfg["stromal_signatures"]:
    is_stromal |= high_and_clear(sig)

organ_lc = adata.obs[p.organ_key].astype(str).str.lower()
is_parenchymal = {}
for organ, sigs in ref_cfg["organ_parenchymal"].items():
    m = pd.Series(False, index=adata.obs_names)
    for sig in sigs:
        m |= (organ_lc == organ) & high_and_clear(sig)
    is_parenchymal[organ] = m

tier_sizes = [int(is_immune.sum()), int(is_stromal.sum()),
              min((int(m.sum()) for m in is_parenchymal.values()), default=0)]
target = max(min(tier_sizes), ref_cfg["min_per_tier"])

s_immune = stratified_sample(adata, is_immune, target, p.patient_key, rng)
s_stromal = stratified_sample(adata, is_stromal, target, p.patient_key, rng)
per_organ = max(1, target // max(1, len(is_parenchymal)))
s_paren = []
for m in is_parenchymal.values():
    s_paren.extend(stratified_sample(adata, m, per_organ, p.patient_key, rng))

ref_barcodes = list(set(s_immune) | set(s_stromal) | set(s_paren))
adata.obs["is_normal_reference"] = adata.obs_names.isin(ref_barcodes)
adata.obs["reference_tier"] = "none"
adata.obs.loc[adata.obs_names.isin(s_paren), "reference_tier"] = "parenchymal"
adata.obs.loc[adata.obs_names.isin(s_stromal), "reference_tier"] = "stromal"
adata.obs.loc[adata.obs_names.isin(s_immune), "reference_tier"] = "immune"

# 3. Export Matrix Market triplet + metadata + reference barcodes for HoneyBADGER (R)
out_dir = Path(p.input_dir)
out_dir.mkdir(parents=True, exist_ok=True)
if p.hb_input == "counts":
    counts, genes = adata.layers["counts"], adata.var_names
else:
    counts, genes = adata.raw.X, adata.raw.var_names

mtx = counts.T.tocsc() if sp.issparse(counts) else sp.csc_matrix(counts.T)
scipy.io.mmwrite(str(out_dir / "counts.mtx"), mtx)
pd.Series(genes).to_csv(out_dir / "genes.csv", index=False, header=False)
pd.Series(adata.obs_names).to_csv(out_dir / "barcodes.csv", index=False, header=False)

score_cols = [c for c in adata.obs.columns if c.startswith("score_")]
meta_cols = ["is_normal_reference", "reference_tier", p.organ_key, p.sample_key, p.patient_key] + score_cols
adata.obs[[c for c in dict.fromkeys(meta_cols) if c in adata.obs.columns]].to_csv(out_dir / "metadata.csv")

ref_bc = adata.obs_names[adata.obs["is_normal_reference"]]
pd.Series(ref_bc).to_csv(out_dir / "reference_barcodes.csv", index=False, header=False)

adata.write(snakemake.output.h5ad)
print(f"[assess_cnv_ref] {len(ref_bc)} reference cells (immune={len(s_immune)}, stromal={len(s_stromal)}, paren={len(s_paren)})")
