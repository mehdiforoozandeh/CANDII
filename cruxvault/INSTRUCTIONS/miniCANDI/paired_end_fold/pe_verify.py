"""Paired-end fold: verify, with the training code's own dataset class, that no left-out library
can be a training row, an input, or a member of the cross-cell average. Adapted from the zero-shot
lead's zs_verify.py (track level instead of cell-type level).

    python pe_verify.py <kit> <tables_pe dir> <config.json> <libs_pe.tsv> <out.json>
"""
import csv
import json
import sys
from pathlib import Path

kit, tables, cfgp, libs, out = sys.argv[1:6]
for p in (kit + "/src", kit + "/tools", kit):
    sys.path.insert(0, p)
import h5py
import numpy as np
from minicandi.dataset import OnionDataset

left = {(l["cell"], l["assay"]) for l in csv.DictReader(open(libs, encoding="utf-8"), delimiter="\t")}
cfg = json.loads(Path(cfgp).read_text())
ds = OnionDataset(tables, "train", cfg, seed=0)
key = lambda m: (ds.rows[m]["cell"], ds.rows[m]["assay"])
res = {"tables": tables, "left_out": sorted(f"{c}:{a}" for c, a in left)}
res["rows_readable_in_training"] = len(ds.allowed)
res["readable_rows_of_left_out_tracks"] = sorted(m for m in ds.allowed if key(m) in left)
res["training_tracks"] = len(ds.train_tracks)
res["left_out_tracks_in_training_tracks"] = sorted(f"{c}:{a}" for c, a in ds.train_tracks if (c, a) in left)
res["training_cells"] = len(ds.train_cells)
res["training_tracks_of_assay"] = {a: sum(1 for _, x in ds.train_tracks if x == a)
                                   for a in sorted({a for _, a in left})}
tracks, cl = ds._sampled()
res["sampler_tracks_left_out"] = sorted(f"{c}:{a}" for c, a in tracks if (c, a) in left)
bad = []
with h5py.File(cfg["average_h5"], "r") as f:
    n = 0
    for t in f:
        ids = [x.decode() if isinstance(x, bytes) else str(x) for x in np.atleast_1d(f[t].attrs["measurement_ids"])]
        n += len(ids)
        bad += [m for m in ids if m not in ds.rows or key(m) in left or ds.rows[m]["in_eic"] != "train"]
res["average_members"] = n
res["average_members_left_out_or_unreadable"] = bad
rng = np.random.default_rng(0)
seen, hit = set(), 0
for _ in range(20000):
    p = ds.plan(rng)
    seen.add(p["cell"])
    for a, v_in, v_out, _kind in p["entries"]:          # (assay, input view, target view, kind)
        hit += (p["cell"], a) in left
        hit += sum(m is not None and key(m) in left for m in (v_in, v_out))
res["cells_drawn_in_20000_plans"] = len(seen)
res["left_out_measurement_ids_named_in_20000_plans"] = hit
res["ok"] = not (res["readable_rows_of_left_out_tracks"] or res["left_out_tracks_in_training_tracks"]
                 or res["sampler_tracks_left_out"] or bad or hit)
Path(out).write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps(res, indent=1))
