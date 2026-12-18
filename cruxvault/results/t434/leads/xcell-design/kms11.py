"""The two KMS-11 validation experiments with and without the defective H3K4me3 input of the ridge.
usage: kms11.py <kit> <out dir>
The stored ridge of these two targets read ENCSR539TKY (reads on chr1 to chr4 only; in the run
record's dropped_defective list) as a same-cell input. This refits the ridge on the pilot
chromosomes without any defective experiment (as an input, a fit track or an average member), and
scores the model, the blend and the shape-only blend with each ridge, pooled and per chromosome."""
import csv, dataclasses, json, math, sys, time
from pathlib import Path
import numpy as np
import h5py

KIT, OUT = sys.argv[1], Path(sys.argv[2])
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t406 import xcell_regress as XR
from tools.t406 import common as C
from tools.t406 import conversion as CV
from tools.t434 import fusion as F
from tools.t434 import recipe as R
SE = CV.frozen()[0]
T = "/scratch/mforooz/t434"
RUN = "base_mm_nd_trainonly"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVERAGE = "/scratch/mforooz/onion/aux/eic_v1_3_average.h5"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
STORED = Path(f"{T}/valboard/cores_late/_ridge/{RUN}/val")
CACHE = SE.BOARDS["validation"]["cache"]
assert "blind" not in str(CACHE), CACHE
DEFECT = {"ENCSR539TKY", "ENCSR806XIU"}
PILOT = ["chr1", "chr8", "chr21"]


class Store(XR.Store):
    def members(self, assay):
        return {c: m for c, m in super().members(assay).items() if m.split(".")[0] not in DEFECT}

    def average(self, assay, chrom, exclude_cells):
        keep = [m for c, m in sorted(self.members(assay).items()) if c not in exclude_cells]
        s = np.zeros(self.length(chrom), np.float64)
        for m in keep:
            s += self.counts(m, chrom)
        return s / len(keep) if keep else s


def fin(x, y):
    mx, my = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    cxy = float(np.dot(x - mx, y - my)) / x.size
    return {"r": cxy / math.sqrt(vx * vy), "best_slope": cxy / vx, "height_ratio": math.sqrt(vx / vy),
            "mse": float(np.mean((x - y) ** 2)), "var_truth": float(vy)}


def qmatch(vm, vo):
    order = np.lexsort((vm, vo))
    out = np.empty_like(vm)
    out[order] = np.sort(vm)
    return out


with open(f"{T}/valboard/targets.tsv") as fh:
    TROWS = {r["track"]: r for r in csv.DictReader(fh, delimiter="\t")}
recipe = json.loads(Path(f"{KIT}/cruxvault/results/t434/recipe/recipe_v1.json").read_text())
bl = C.blacklist()
OUT.mkdir(parents=True, exist_ok=True)
for track in ("C25M26", "C25M21"):
    t0 = time.time()
    trow = TROWS[track]
    with open(STORED / "inputs" / track / "assignment.tsv") as fh:
        a = next(csv.DictReader(fh, delimiter="\t"))
    kept_all = [m for m in a["kept_inputs"].split(",") if m]
    kept = [m for m in kept_all if m.split(".")[0] not in DEFECT]
    store = Store(f"{TABLES}/measurements.tsv", AVERAGE, PILOT)
    row = R.target_row_by_id(TABLES, trow["measurement_id"])
    tgt = dict(track=track, cell=row["cell"], assay=row["assay"], measurement_id=trow["measurement_id"],
               depth_reads=XR.COMMON_DEPTH, kept_inputs=kept)
    out, frows = XR.run_target(store, tgt)
    assert not [m for m in set(store.reads) if m.split(".")[0] in DEFECT]
    fixed = OUT / "ridge_fixed" / f"{track}.h5"
    XR.write_counts(fixed, out["full"])
    proc = R.processing_for(row, recipe["processing"]["validation"], None)
    if proc.control != "none":
        proc = dataclasses.replace(proc, control=recipe["control"])
    attrs, core = R.load_core(R.core_path(f"{T}/cores", RUN, "arithmetic", "val", track), PILOT)
    cell = attrs.get("cell", row["cell"])
    d = F.target_d(trow)
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    truth = C.load_truth(CACHE, track)
    off = np.concatenate([[0], np.cumsum([core[c][0].shape[0] for c in PILOT])])
    vm = np.concatenate([np.asarray(core[c][0], np.float64) for c in PILOT])
    res = {"track": track, "assay": row["assay"], "run_type": row["run_type"], "kept_stored": kept_all,
           "kept_fixed": kept, "fit_cells_fixed": [r["cell"] for r in frows if r["role"] == "fit"], "scores": {}}
    for rname, rh5 in (("stored", STORED / "pred" / "full" / "counts" / f"{track}.h5"), ("fixed", fixed)):
        vr = np.concatenate([F.ridge_core(rh5, c, d, core[c][0].shape[0]) for c in PILOT])
        res.setdefault("ridge_core_mean_by_chrom", {})[rname] = {c: float(vr[off[i]:off[i + 1]].mean()) for i, c in enumerate(PILOT)}
        variants = {"model": vm} if rname == "stored" else {}
        for w in (0.625, 0.25, 0.0):
            b = F.blend_v(vm, vr, w).astype(np.float64)
            variants[f"{rname}|blend_{w}"] = b
            variants[f"{rname}|qm_{w}"] = qmatch(vm, b)
        for name, v in variants.items():
            xs, ys = [], []
            for i, c in enumerate(PILOT):
                sig = R.render(v[off[i]:off[i + 1]], core[c][1], core[c][2], proc, math.inf,
                               R._avg_ctl(avg, c, cell)).astype(np.float64)
                keep = np.ones(sig.shape[0], bool)
                ids = bl.get(c)
                if ids is not None and len(ids):
                    keep[ids[ids < sig.shape[0]]] = False
                x = sig[keep]; y = np.asarray(truth[c], np.float64)
                L = min(x.size, y.size)
                xs.append(x[:L]); ys.append(y[:L])
                res["scores"][f"{name}|{c}"] = fin(x[:L], y[:L])
            res["scores"][f"{name}|pooled"] = fin(np.concatenate(xs), np.concatenate(ys))
    (OUT / f"{track}.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"DONE {track} {time.time() - t0:.0f}s", flush=True)
