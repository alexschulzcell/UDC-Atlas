"""
00_02_subset_limb_atlas.py
-------------------------------------------------------------------------------
Purpose : Cut the skeletal and mesenchymal lineages out of the human embryonic
          limb atlas (Nature 2023, doi:10.1038/s41586-023-06806-x; 136,311
          cells, 7.6 GB) without loading it into memory (anndata backed mode),
          subsample to at most N cells per author cell type, and write raw
          counts + labels in a portable form for the R reference build.
Inputs  : <external_references>/<params.external_references.limb_zhang2023.file>
Outputs : <objects>/00_references/00_02_limb/counts.mtx   (genes x cells, raw UMI)
          <objects>/00_references/00_02_limb/genes.csv
          <objects>/00_references/00_02_limb/cells.csv    (labels, stage, region, UMAP)
          <results>/00_references/00_02_limb_celltypes.csv
Feeds   : 00_03_build_limb_reference.R
Runtime : ~5-10 min, < 4 GB RAM
"""
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import yaml
import anndata as ad

REPO = Path(__file__).resolve().parents[2]
params = yaml.safe_load(open(REPO / "config" / "params.yaml", encoding="utf8"))
paths_raw = yaml.safe_load(open(REPO / "config" / "paths.yaml", encoding="utf8"))


def resolve(p):
    p = Path(p)
    return p if p.is_absolute() else (REPO / p).resolve()


cfg = params["external_references"]["limb_zhang2023"]
src = resolve(paths_raw["external_references"]) / cfg["file"]
out = resolve(paths_raw["objects"]) / "00_references" / "00_02_limb"
res = resolve(paths_raw["results"]) / "00_references"
out.mkdir(parents=True, exist_ok=True)
res.mkdir(parents=True, exist_ok=True)

a = ad.read_h5ad(src, backed="r")
obs = a.obs.copy()
obs["celltype"] = obs[cfg["label"]].astype(str)

# --- select and subsample ---------------------------------------------------
rng = np.random.default_rng(params["seed"])
counts = obs["celltype"].value_counts()
keep_types = [t for t in cfg["keep_celltypes"]
              if counts.get(t, 0) >= cfg["min_cells_per_type"]]
dropped_small = [t for t in cfg["keep_celltypes"] if t not in keep_types]

idx = []
for t in keep_types:
    ix = np.flatnonzero(obs["celltype"].to_numpy() == t)
    if len(ix) > cfg["max_cells_per_type"]:
        ix = rng.choice(ix, cfg["max_cells_per_type"], replace=False)
    idx.extend(sorted(ix))
idx = np.array(sorted(idx))

# --- read raw counts of the selected cells only ------------------------------
sub = a[idx]
X = sub.layers["counts"]
X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
if not np.allclose(X.data[:1000], np.round(X.data[:1000])):
    raise SystemExit("layers['counts'] does not look like raw counts")

scipy.io.mmwrite(str(out / "counts.mtx"), X.T.tocoo().astype(np.int32), field="integer")
pd.DataFrame({"gene": a.var_names, "gene_id": a.var["gene_ids"].to_numpy()}) \
    .to_csv(out / "genes.csv", index=False)
cells = obs.iloc[idx][["celltype", "adj_stage", "region", "tissue", "batch"]].copy()
um = a.obsm["X_umap"][idx]
cells["atlas_umap_1"], cells["atlas_umap_2"] = um[:, 0], um[:, 1]
cells.index.name = "cell"
cells.to_csv(out / "cells.csv")

summary = pd.DataFrame({
    "celltype": keep_types + dropped_small,
    "n_in_atlas": [int(counts.get(t, 0)) for t in keep_types + dropped_small],
    "n_in_reference": [int((cells["celltype"] == t).sum()) for t in keep_types]
                      + [0] * len(dropped_small),
    "kept": [True] * len(keep_types) + [False] * len(dropped_small)})
summary.to_csv(res / "00_02_limb_celltypes.csv", index=False)
print(f"  kept {len(keep_types)} cell types, {len(idx):,} cells x {a.n_vars:,} genes"
      f" | dropped (too small): {dropped_small}")
