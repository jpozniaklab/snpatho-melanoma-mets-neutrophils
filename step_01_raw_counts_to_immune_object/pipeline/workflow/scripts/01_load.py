"""Step 01: Load and merge 10x CellRanger filtered count matrices from samples.csv."""

from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc

p = snakemake.params
meta = pd.read_csv(p.samples_csv, dtype=str)
raw_dir = Path(p.raw_dir)
obs_cols = [c for c in p.obs_columns if c in meta.columns]

h5_paths = [raw_dir / str(s) / p.matrix_filename for s in meta[p.id_col]]
missing = [str(f) for f in h5_paths if not f.exists()]
if missing:
    raise FileNotFoundError(f"Missing {len(missing)} count matrix file(s), e.g.:\n  " + "\n  ".join(missing[:5]))

adatas = []
for (_, row), h5_path in zip(meta.iterrows(), h5_paths):
    sample_id = str(row[p.id_col])
    a = sc.read_10x_h5(str(h5_path))
    a.var_names_make_unique()
    a.obs["sample_dir"] = sample_id
    for col in obs_cols:
        val = row[col]
        a.obs[col] = str(val) if pd.notna(val) else "unknown"
    print(f"[load] {sample_id}: {a.n_obs} cells x {a.n_vars} genes")
    adatas.append(a)

merged = ad.concat(adatas, join="outer", index_unique="-")
merged.obs_names_make_unique()
merged.write(snakemake.output.h5ad)
print(f"[load] merged {merged.n_obs} cells x {merged.n_vars} genes -> {snakemake.output.h5ad}")
