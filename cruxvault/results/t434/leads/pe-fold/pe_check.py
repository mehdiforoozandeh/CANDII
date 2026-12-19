"""Paired-end fold: second-method check of one library (Fir, scorer env).

    python pe_check.py <kit> <core.h5> <ridge dir> <tables> <avg control h5> <truth cache> <out.json>

Recomputes, without pe_score.py's statistics code: the mean-match scale and the two blends from the
stored model core and ridge core by the written formula; the rendering at the run-type tag cap; and
r, best slope and squared error over variance with numpy (corrcoef, polyfit, mean) on the rendered
and the official track. The json of pe_score.py must agree.
"""
import dataclasses, json, math, sys
from pathlib import Path
import numpy as np
kit, corep, ridge, tables, avgctl, cache, out = sys.argv[1:8]
for p in (kit + "/src", kit):
    sys.path.insert(0, p)
import h5py
from tools.t406 import common as C
from tools.t434 import fusion as F
from tools.t434 import recipe as R
chroms = ["chr1", "chr8", "chr21"]
attrs, core = R.load_core(corep, chroms)
track = attrs["track"]
row = R.target_row_by_id(tables, json.loads(attrs["request_json"])["measurement_id"])
proc = R.processing_for(row, "recorded")
route = R.route_of(row["assay_class"])
cap = 60e6 if (route == "chip" and proc.run_type == "paired") else {"chip": 30e6, "dnase": 50e6, "atac": 50e6}[route]
proc = dataclasses.replace(proc, tags=min(proc.tags, cap))
avg = h5py.File(avgctl, "r") if proc.control == "mixed" else None
bl = C.blacklist()
d = F.target_d(dict(row, track=track))
vm = {c: np.asarray(core[c][0], np.float64) for c in chroms}
vr = {c: np.asarray(F.ridge_core(Path(ridge) / "pred" / "full" / "counts" / f"{track}.h5", c, d, vm[c].shape[0]), np.float64) for c in chroms}
scale = sum(np.maximum(vm[c], 0).sum() for c in chroms) / sum(np.maximum(vr[c], 0).sum() for c in chroms)
forms = {"model": vm,
         "blend_0.25": {c: np.expm1(0.25 * np.log1p(np.maximum(vm[c], 0)) + 0.75 * np.log1p(np.maximum(vr[c], 0))) for c in chroms},
         "mm_0.25": {c: np.expm1(0.25 * np.log1p(np.maximum(vm[c], 0)) + 0.75 * np.log1p(np.maximum(vr[c] * scale, 0))) for c in chroms}}
res = {"track": track, "mm_scale": float(scale), "tags": proc.tags, "run_type": proc.run_type, "forms": {}}
for name, v in forms.items():
    xs, ys = [], []
    for c in chroms:
        sig = R.render(v[c], core[c][1], core[c][2], proc, math.inf, R._avg_ctl(avg, c, attrs["cell"])).astype(np.float64)
        x, y = C.scorer_bins({c: sig}, {c: np.load(Path(cache) / "truth" / track / f"{c}.npy")}, bl=bl, chroms=[c])
        xs.append(np.asarray(x, np.float64)); ys.append(np.asarray(y, np.float64))
    x, y = np.concatenate(xs), np.concatenate(ys)
    slope = float(np.polyfit(x, y, 1)[0])
    res["forms"][name] = {"n": int(x.size), "r": float(np.corrcoef(x, y)[0, 1]), "best_slope": slope,
                          "mse_over_var": float(np.mean((x - y) ** 2) / np.var(y)),
                          "core_mean": float(np.mean(np.concatenate([v[c] for c in chroms])))}
Path(out).write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps(res, indent=1))
