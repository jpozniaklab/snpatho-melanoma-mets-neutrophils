"""
Add here the paths to use for every step 2-6.
Defaults are relative to this folder (final_publication/):
  data/      inputs  (gene-list xlsx files; the immune object from step 1)
  results/   outputs of steps 2-6 (tables/, figures/, objects/)

To keep data or results elsewhere, set environment variables instead of editing this file:
  NEUT_DATA, NEUT_RESULTS, NEUT_IMMUNE_OBJ
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = Path(os.environ.get("NEUT_DATA", ROOT / "data"))
RESULTS = Path(os.environ.get("NEUT_RESULTS", ROOT / "results"))

# output folders; every output file starts with the script that writes it (e.g. s2_1_gene_lists.csv)
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"
OBJECTS = RESULTS / "objects"  # deposited neutrophil .h5ad object
# inputs
IMMUNE_OBJ = Path(os.environ.get("NEUT_IMMUNE_OBJ", DATA / "09_node_immune_applied.h5ad"))  # step 1 output
NEUMAP_XLSX = DATA / "gene_lists" / "NeuMap_human_neutrophil_subset_genes_v2.xlsx"
MATUR_XLSX = DATA / "gene_lists" / "Neutrophil maturity signature human_v2.xlsx"

# create the output folders on import, so every step can write straight away
for _d in [TABLES, FIGURES, OBJECTS]:
    _d.mkdir(parents=True, exist_ok=True)
