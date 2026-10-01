"""
00_08_pseudobulk_kidney_injury_reference.py
-------------------------------------------------------------------------------
Purpose : Pseudobulk the mouse kidney ischaemia-reperfusion time course of
          Kirita et al. 2020 (snRNA-seq, GEO GSE139107) per time point x author
          cell type, reading the dense per-time-point matrices in chunks, so
          that undifferentiated UDCs can be compared with injured and healthy
          kidney epithelial states (03_04).
Inputs  : <external_references>/<params.kidney_injury.kirita.dir>/kirita_<time>.dge.txt.gz,
          kirita_meta.txt.gz
Outputs : <objects>/00_references/00_08_kirita_pseudobulk.tsv.gz   (mouse genes x time|cell type, UMI sums)
          <results>/00_references/00_08_kirita_nuclei.csv           (nuclei per time point x cell type)
Feeds   : 03_04_compare_kidney_injury_states.R
Runtime : ~10 min, < 2 GB RAM
"""
from pathlib import Path

import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[2]
params = yaml.safe_load(open(REPO / "config" / "params.yaml", encoding="utf8"))
paths_raw = yaml.safe_load(open(REPO / "config" / "paths.yaml", encoding="utf8"))


def resolve(p):
    p = Path(p)
    return p if p.is_absolute() else (REPO / p).resolve()


cfg = params["kidney_injury"]["kirita"]
src = resolve(paths_raw["external_references"]) / cfg["dir"]
out = resolve(paths_raw["objects"]) / "00_references"
res = resolve(paths_raw["results"]) / "00_references"
out.mkdir(parents=True, exist_ok=True)
res.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(src / "kirita_meta.txt.gz", sep="\t", index_col=0)
blocks, nuclei = [], []
for t in cfg["times"]:
    acc = None
    for chunk in pd.read_csv(src / f"kirita_{t}.dge.txt.gz", sep="\t", index_col=0, chunksize=2000):
        ct = meta["celltype"].reindex(chunk.columns).to_numpy()
        part = pd.DataFrame({f"{t}|{c}": chunk.loc[:, ct == c].sum(axis=1)
                             for c in pd.unique(ct[pd.notna(ct)])})
        acc = part if acc is None else pd.concat([acc, part])
    blocks.append(acc)
    cols = pd.read_csv(src / f"kirita_{t}.dge.txt.gz", sep="\t", index_col=0, nrows=0).columns
    nuc = meta["celltype"].reindex(cols).value_counts()
    nuclei.append(pd.DataFrame({"time": t, "celltype": nuc.index, "n_nuclei": nuc.values}))
    print(f"  {t}: {len(cols)} nuclei, {acc.shape[1]} cell types", flush=True)

pb = pd.concat(blocks, axis=1).fillna(0).astype("int64")
pb.index.name = "gene"
pb.to_csv(out / "00_08_kirita_pseudobulk.tsv.gz", sep="\t")
pd.concat(nuclei).to_csv(res / "00_08_kirita_nuclei.csv", index=False)
print(f"  wrote {pb.shape[0]} genes x {pb.shape[1]} pseudobulks")
