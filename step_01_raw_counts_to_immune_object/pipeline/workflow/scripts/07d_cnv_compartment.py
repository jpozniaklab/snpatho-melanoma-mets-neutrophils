"""Step 07d: Merge per-patient CNV scores and classify malignant/immune/stromal/uncertain compartments."""

import numpy as np
import pandas as pd
import scanpy as sc
import yaml
from sklearn.mixture import GaussianMixture

COMPARTMENTS = ["malignant", "immune", "stromal", "uncertain"]
THREE_CLASS = {"malignant": "malignant", "immune": "normal", "stromal": "normal", "uncertain": "uncertain"}

p = snakemake.params
comp = p.compartment
signatures = yaml.safe_load(open(p.signatures_file))
adata = sc.read_h5ad(snakemake.input.h5ad)

# 1. Merge per-patient HoneyBADGER mean_cnv scores
parts = [pd.read_csv(f) for f in snakemake.input.cnv_csvs]
parts = [d for d in parts if len(d)]
cnv_df = pd.concat(parts, ignore_index=True).set_index("cell_barcode")
adata.obs["mean_cnv"] = cnv_df.reindex(adata.obs_names)["mean_cnv"]
if adata.obs["mean_cnv"].isna().any():
    adata = adata[~adata.obs["mean_cnv"].isna()].copy()

# Validate reference and record max malignant signature score
ref = adata.obs["is_normal_reference"]
ref_cnv = adata.obs.loc[ref, "mean_cnv"]
adata.obs["contaminated_reference"] = ref & (adata.obs["mean_cnv"] > ref_cnv.mean() + p.contam_sd_mult * ref_cnv.std())
mal_cols_all = [f"score_{n}" for n in signatures["malignant"] if f"score_{n}" in adata.obs.columns]
adata.obs["max_malignant_score"] = adata.obs[mal_cols_all].max(axis=1)

# 2. Organ-specific stromal composite score
organ_lc = adata.obs[p.organ_key].astype(str).str.lower()
adata.obs["stromal_score_organspecific"] = np.nan
for organ, sigs in comp["organ_stromal"].items():
    if organ == "shared":
        continue
    cols = [f"score_{s}" for s in sigs if f"score_{s}" in adata.obs.columns]
    mask = organ_lc == organ.lower()
    if cols and mask.any():
        adata.obs.loc[mask, "stromal_score_organspecific"] = adata.obs.loc[mask, cols].max(axis=1)
na_mask = adata.obs["stromal_score_organspecific"].isna()
if na_mask.any():
    cols = [f"score_{s}" for s in comp["organ_stromal"].get("shared", []) if f"score_{s}" in adata.obs.columns]
    if cols:
        adata.obs.loc[na_mask, "stromal_score_organspecific"] = adata.obs.loc[na_mask, cols].max(axis=1)

# 3. Preliminary cluster scaffold (used only to define the GMM training mask)
leiden_key = f"leiden_scvi_r{comp['leiden_resolution']}"
roles = comp["roles"]
mal_cols = [f"score_{s}" for s in comp["malignant_signatures"] if f"score_{s}" in adata.obs.columns]
g = adata.obs.groupby(leiden_key, observed=True)
mal, imm, stro, cnv = g[mal_cols].mean().mean(axis=1), g[roles["immune"]].mean(), g[roles["stromal"]].mean(), g[roles["cnv"]].mean()
mal_m, imm_m, str_m, cnv_m = mal.median(), imm.median(), stro.median(), cnv.median()

prelim = {}
for cl in mal.index:
    mh, ch, ih, sh = mal[cl] > mal_m, cnv[cl] > cnv_m, imm[cl] > imm_m, stro[cl] > str_m
    if mh and ch and not ih:
        prelim[cl] = "malignant"
    elif ih and not mh and not ch:
        prelim[cl] = "immune"
    elif sh and not ih and not mh:
        prelim[cl] = "stromal"
    else:
        prelim[cl] = "unsure"
adata.obs["preliminary_annotation"] = adata.obs[leiden_key].map(prelim).astype(str)

# 4. Per-feature 2-component GMMs
train = (adata.obs["preliminary_annotation"] != "unsure").to_numpy()
gmm_params = {}
for feat, direction in comp["gmm_features"].items():
    x_all = adata.obs[feat].fillna(0).to_numpy().reshape(-1, 1)
    gmm = GaussianMixture(n_components=2, covariance_type="full", random_state=p.seed)
    gmm.fit(x_all[train])
    means = gmm.means_.flatten()
    mal_idx = int(np.argmax(means) if direction == "higher_is_malignant" else np.argmin(means))
    prob = gmm.predict_proba(x_all)[:, mal_idx]
    adata.obs[f"{feat}_GMM_prob_malignant"] = prob

    mu_m, mu_n = float(gmm.means_[mal_idx, 0]), float(gmm.means_[1 - mal_idx, 0])
    s_m, s_n = float(np.sqrt(gmm.covariances_[mal_idx, 0, 0])), float(np.sqrt(gmm.covariances_[1 - mal_idx, 0, 0]))
    rec = {
        "mu_mal": mu_m, "mu_non": mu_n, "sigma_mal": s_m, "sigma_non": s_n,
        "weight_mal": float(gmm.weights_[mal_idx]), "weight_non": float(gmm.weights_[1 - mal_idx]),
        "separation": abs(mu_m - mu_n) / np.mean([s_m, s_n]), "direction": direction,
    }
    order = np.argsort(x_all.flatten())
    xs, ps = x_all.flatten()[order], prob[order]
    for level, p_cut in comp["strictness_levels"].items():
        rec[f"threshold_{level}"] = float(xs[np.argmin(np.abs(ps - p_cut))])
    gmm_params[feat] = rec
adata.uns["gmm_params"] = gmm_params

# 5. Threshold-based and Naive-Bayes posterior fusion compartment calls
o = adata.obs
cnv_f, mp_f, ms_f, imm_f, stro_f = roles["cnv"], roles["malignant_primary"], roles["malignant_secondary"], roles["immune"], roles["stromal"]
p_imm = o[f"{imm_f}_GMM_prob_malignant"].to_numpy()
p_str = o[f"{stro_f}_GMM_prob_malignant"].to_numpy()

for level in comp["strictness_levels"]:
    t_cnv = gmm_params[cnv_f][f"threshold_{level}"]
    t_cnv2 = t_cnv * comp["cnv_multipliers"][level]
    is_mal = ((o[cnv_f] > t_cnv) | (o[mp_f] > gmm_params[mp_f][f"threshold_{level}"])) & (
        (o[ms_f] > gmm_params[ms_f][f"threshold_{level}"]) | (o[cnv_f] > t_cnv2)
    ) & (o[imm_f] < gmm_params[imm_f][f"threshold_{level}"])
    is_imm = (p_imm < 0.3) & (o[cnv_f] < t_cnv) & (o[mp_f] < gmm_params[mp_f][f"threshold_{level}"]) & ~is_mal
    is_str = (p_str < 0.3) & ~is_imm & ~is_mal & (o[cnv_f] < t_cnv) & (o[ms_f] < gmm_params[ms_f][f"threshold_{level}"])
    c_ser = pd.Series("uncertain", index=o.index)
    c_ser[is_mal.to_numpy()] = "malignant"
    c_ser[is_imm.to_numpy()] = "immune"
    c_ser[is_str.to_numpy()] = "stromal"
    adata.obs[f"compartment_threshold_{level}"] = pd.Categorical(c_ser, categories=COMPARTMENTS)

eps = 1e-10
log_odds = np.zeros(adata.n_obs)
for feat in comp["fusion_features"]:
    pr = np.clip(adata.obs[f"{feat}_GMM_prob_malignant"].to_numpy(), eps, 1 - eps)
    log_odds += np.log(pr / (1 - pr))
combined = 1.0 / (1.0 + np.exp(-log_odds / len(comp["fusion_features"])))
adata.obs["combined_GMM_prob_malignant"] = combined

for level, (mal_cut, non_cut) in comp["posterior_cutoffs"].items():
    is_mal, is_non = combined > mal_cut, combined < non_cut
    sub_imm = is_non & (p_imm < 0.3)
    sub_str = is_non & (p_str < 0.3) & ~sub_imm
    c_ser = pd.Series("uncertain", index=adata.obs_names)
    c_ser[is_mal] = "malignant"
    c_ser[sub_imm] = "immune"
    c_ser[sub_str] = "stromal"
    adata.obs[f"compartment_posterior_{level}"] = pd.Categorical(c_ser, categories=COMPARTMENTS)

# 6. Apply chosen decision (posterior / conservative) + Oligodendrocyte/OPC normal override
source_col = f"compartment_{comp['decision']['method']}_{comp['decision']['strictness']}"
adata.obs["compartment_final"] = pd.Categorical(adata.obs[source_col].astype(str), categories=COMPARTMENTS)

ovr_cols = [f"score_{s}" for s in comp["normal_override"]["signatures"] if f"score_{s}" in adata.obs.columns]
best_ovr = adata.obs[ovr_cols].max(axis=1)
ovr_name = adata.obs[ovr_cols].idxmax(axis=1).str.replace("score_", "", regex=False)
best_mal = adata.obs[mal_cols].max(axis=1)
flip = (adata.obs["compartment_final"].astype(str) == "malignant") & (best_ovr > best_mal + comp["normal_override"]["margin"])

ovr_reason = pd.Series("", index=adata.obs_names)
ovr_reason[flip.to_numpy()] = "normal_override:" + ovr_name[flip.to_numpy()]
adata.obs["compartment_override_reason"] = ovr_reason.values

cf = adata.obs["compartment_final"].astype(str).to_numpy()
cf[flip.to_numpy()] = "stromal"
adata.obs["compartment_final"] = pd.Categorical(cf, categories=COMPARTMENTS)
adata.obs["compartment_3class"] = pd.Categorical(
    adata.obs["compartment_final"].map(THREE_CLASS), categories=["malignant", "normal", "uncertain"]
)

# 7. Flag CNV-vs-compartment discordance and residual doublets (no removal at compartment level)
ref_cnv = adata.obs.loc[adata.obs["is_normal_reference"].astype(bool), "mean_cnv"]
hi, lo = ref_cnv.quantile(p.high_cnv_ref_quantile), ref_cnv.median()
comp_str = adata.obs["compartment_final"].astype(str)
reason = pd.Series("", index=adata.obs_names)
reason[(comp_str.isin(["immune", "stromal"]) & (adata.obs["mean_cnv"] > hi) & (adata.obs["max_malignant_score"] > 0)).to_numpy()] += "normal_high_cnv;"
reason[((comp_str == "malignant") & (adata.obs["mean_cnv"] < lo) & (adata.obs["max_malignant_score"] <= 0)).to_numpy()] += "malignant_low_cnv;"
reason[adata.obs["is_doublet"].astype(bool).to_numpy()] += "doublet;"
reason = reason.str.rstrip(";")
adata.obs["compartment_contamination_reason"] = reason.values
adata.obs["compartment_contamination_flag"] = (reason != "").values

adata.write(snakemake.output.h5ad)
print(f"[compartment] {adata.obs['compartment_final'].value_counts().to_dict()} -> {snakemake.output.h5ad}")
