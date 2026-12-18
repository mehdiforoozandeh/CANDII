"""Pilot-chromosome core views of the validation targets for the board comparison.
usage: board_views.py <kit> <views dir> <track> [<track> ...]
Arms (each <views>/<arm>/base_mm_nd_trainonly/ens_arithmetic/val/<track>.h5, I2 layout):
  model, blend_0.625, blend_0.25 (tools.t434.fusion.blend_v with the stored ridge),
  qm_0.625, qm_0.25 (the blend's rank order with the model's value distribution, pooled over the
  pilot chromosomes; ties broken by the model's value). n and ctl_v are the model's in every arm."""
import csv, sys
from pathlib import Path
import numpy as np
import h5py

KIT, VIEWS, TRACKS = sys.argv[1], Path(sys.argv[2]), sys.argv[3:]
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t434 import core as CO
from tools.t434 import fusion as F
from tools.t434 import recipe as R

T = "/scratch/mforooz/t434"
RUN = "base_mm_nd_trainonly"
RIDGE = Path(f"{T}/valboard/cores_late/_ridge/{RUN}/val/pred/full/counts")
PILOT = ["chr1", "chr8", "chr21"]
with open(f"{T}/valboard/targets.tsv") as fh:
    TROWS = {r["track"]: r for r in csv.DictReader(fh, delimiter="\t")}


def qmatch(vm, vo):
    order = np.lexsort((vm, vo))
    out = np.empty_like(vm)
    out[order] = np.sort(vm)
    return out


for track in TRACKS:
    src = R.core_path(f"{T}/cores", RUN, "arithmetic", "val", track)
    with h5py.File(src, "r") as f:
        attrs = {k: f.attrs[k] for k in f.attrs if k != "chroms"}
        v = {c: f["v"][c][:].astype(np.float64) for c in PILOT}
        extra = {c: {k: f[k][c][:] for k in ("n", "ctl_v") if k in f and c in f[k]} for c in PILOT}
    d = F.target_d(TROWS[track])
    off = np.concatenate([[0], np.cumsum([v[c].shape[0] for c in PILOT])])
    vm = np.concatenate([v[c] for c in PILOT])
    vr = np.concatenate([F.ridge_core(RIDGE / f"{track}.h5", c, d, v[c].shape[0]) for c in PILOT])
    arms = {"model": vm}
    for w in (0.625, 0.25):
        b = F.blend_v(vm, vr, w).astype(np.float64)
        arms[f"blend_{w}"] = b
        arms[f"qm_{w}"] = qmatch(vm, b)
    for arm, x in arms.items():
        dst = VIEWS / arm / RUN / "ens_arithmetic" / "val" / f"{track}.h5"
        for i, c in enumerate(PILOT):
            CO.write_chrom(dst, attrs, c, dict(extra[c], v=x[off[i]:off[i + 1]]))
        CO._mark_done(dst, PILOT)
    print(f"views {track} done", flush=True)
