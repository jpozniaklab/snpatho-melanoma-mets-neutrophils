#!/usr/bin/env python
"""
Env: scpython_snpatho
Input: xlsx files with the original lists of genes
Output: 
    list of only positive, significant markers (avg_log2FC > 0, p_val_adj < 0.05), ranked by avg_log2FC, capped at 100 in variable TOP_N=100.
    results/tables/s2_1_gene_lists.json   (read by s3_1)
    results/tables/s2_1_gene_lists.csv    (one row per list and gene)
"""
import json
import pandas as pd
from pathlib import Path
import sys
# Import constants/configuration 
ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path.cwd()
sys.path.insert(0, str(ROOT))
from config import TABLES, NEUMAP_XLSX, MATUR_XLSX


TOP_N = 100           
LFC_MIN = 0.0         # positive 
PADJ_MAX = 0.05       # significant

def is_symbol(g):
    """Drop ENSG/Ensembl IDs and obvious non-symbols; keep HGNC-style symbols."""
    if not isinstance(g, str):
        return False
    if g.startswith("ENSG") or g.startswith("ENST"):
        return False
    return True

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 1. NeuMap top 100, positive, significant genes by log2FC.

mk = pd.read_excel(NEUMAP_XLSX, sheet_name="hNeuMap_integrated_hub_markers")
mk = mk.rename(columns={"Unnamed: 0": "gene_index"})
print("NeuMap marker table:", mk.shape, "clusters:", sorted(mk['cluster'].unique()))

neumap = {}
for clust, sub in mk.groupby("cluster"):
    pos = sub[(sub["avg_log2FC"] > LFC_MIN) & (sub["p_val_adj"] < PADJ_MAX)].copy()
    pos = pos[pos["gene"].map(is_symbol)]
    pos = pos.sort_values("avg_log2FC", ascending=False)   
    pos = pos.drop_duplicates(subset="gene", keep="first") # de-duplicate genes, keep first (highest log2FC)
    genes = pos["gene"].head(TOP_N).tolist()
    neumap[clust] = {"n_genes": len(genes), "genes": genes}
    print(f"  {clust:30s} pos-sig symbols={len(pos):4d}  -> kept {len(genes)}")

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# 2. Select genes from Maturity signatures — clean curated lists ('Immat and Mature' sheet)

mat = pd.read_excel(MATUR_XLSX, sheet_name="Immat and Mature")
immature = [g for g in mat["Immature_neutrophils"].dropna().tolist() if is_symbol(g)]
mature = [g for g in mat["Mature_neutrophils"].dropna().tolist() if is_symbol(g)]
print(f"\nMaturity: immature={len(immature)} {immature}")
print(f"Maturity: mature  ={len(mature)} {mature}")

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# 3. output 
## 3.1 json
sigs = {
    "metadata": {
        "description": "Neutrophil signatures rebuilt from xlsx files",
        "source_files": [NEUMAP_XLSX.name, MATUR_XLSX.name],
        "neumap_selection": f"avg_log2FC>{LFC_MIN} & p_val_adj<{PADJ_MAX}, top {TOP_N} by log2FC, gene symbols only",
    },
    "maturity_signatures": {
        "source": MATUR_XLSX.name,
        "immature_neutrophils": {"n_genes": len(immature), "genes": immature},
        "mature_neutrophils": {"n_genes": len(mature), "genes": mature},
    },
    "NeuMap_hub_signatures": {"source": NEUMAP_XLSX.name, "clusters": neumap},
}

json_path = TABLES / "s2_1_gene_lists.json"
json_path.write_text(json.dumps(sigs, indent=2))
print(f"\nWrote {json_path}")

## 3.2 csv
rows = []
for g in immature:
    rows.append({"signature": "maturity_immature", "gene": g})
for g in mature:
    rows.append({"signature": "maturity_mature", "gene": g})
for clust, info in neumap.items():
    for g in info["genes"]:
        rows.append({"signature": clust.replace("hub_hs_", "NeuMap_"), "gene": g})
csv_path = TABLES / "s2_1_gene_lists.csv"
pd.DataFrame(rows).to_csv(csv_path, index=False)
print(f"Wrote {csv_path}  ({len(rows)} rows)")


