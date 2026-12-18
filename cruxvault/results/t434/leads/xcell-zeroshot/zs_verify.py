"""Zero-shot baseline: verify, with the training code's own dataset class, that no library of a
left-out cell type can be a training row, an input, or a member of the cross-cell average.

    python zs_verify.py <kit> <tables_zs dir> <config.json> <cells> <out.json>
"""
import json
import sys
from pathlib import Path

kit, tables, cfgp, cells, out = sys.argv[1:6]
for p in (kit + "/src", kit + "/tools", kit):
    sys.path.insert(0, p)
import h5py
import numpy as np
from minicandi.dataset import OnionDataset

left = set(cells.split(","))
cfg = json.loads(Path(cfgp).read_text())
ds = OnionDataset(tables, "train", cfg, seed=0)
res = {"tables": tables, "left_out": sorted(left)}
res["rows_readable_in_training"] = len(ds.allowed)
res["readable_rows_of_left_out_cells"] = sorted(m for m in ds.allowed if ds.rows[m]["cell"] in left)
res["training_tracks"] = len(ds.train_tracks)
res["training_tracks_of_left_out_cells"] = sorted(f"{c}:{a}" for c, a in ds.train_tracks if c in left)
res["training_cells"] = len(ds.train_cells)
res["left_out_in_training_cells"] = sorted(set(ds.train_cells) & left)
tracks, cl = ds._sampled()
res["sampler_cells_left_out"] = sorted(set(cl) & left)
res["sampler_tracks_left_out"] = sorted(f"{c}:{a}" for c, a in tracks if c in left)
bad = []
with h5py.File(cfg["average_h5"], "r") as f:
    n = 0
    for t in f:
        ids = [x.decode() if isinstance(x, bytes) else str(x) for x in np.atleast_1d(f[t].attrs["measurement_ids"])]
        n += len(ids)
        bad += [m for m in ids if ds.rows.get(m, {"cell": "?"})["cell"] in left or m not in ds.rows]
res["average_members"] = n
res["average_members_of_left_out_cells_or_unreadable"] = bad
rng = np.random.default_rng(0)
seen = set()
for _ in range(20000):
    seen.add(ds.plan(rng)["cell"])
res["cells_drawn_in_20000_plans"] = len(seen)
res["left_out_cells_drawn"] = sorted(seen & left)
res["ok"] = not (res["readable_rows_of_left_out_cells"] or res["training_tracks_of_left_out_cells"]
                 or res["left_out_in_training_cells"] or res["sampler_cells_left_out"]
                 or res["sampler_tracks_left_out"] or bad or res["left_out_cells_drawn"])
Path(out).write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps({k: v for k, v in res.items()}, indent=1))
