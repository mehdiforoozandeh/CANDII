"""Shape-and-height split of the ridge blend on validation libraries (no training, no blind data).
usage: shape.py <kit> <out dir> <track> [<track> ...]
Pilot chromosomes only. Variants of the core, each rendered at the experiment's recorded processing
with the frozen recipe's control and no ceiling, then compared with the validation truth:
  model        the three-seed mean core
  blend_w      expm1(w log1p(model) + (1 - w) log1p(ridge)), w = 0.625, 0.25, 0 (ridge alone)
  qm_w         blend_w's rank order with the model's own value distribution (quantile matching over
               the pilot chromosomes; ties broken by the model's value): the cross-cell step moves
               bins, the model sets every height.
Reads only validation cores, the training-fitted ridge and the validation truth cache."""
import csv, dataclasses, json, math, sys, time
from pathlib import Path
import numpy as np
import h5py

KIT, OUT, TRACKS = sys.argv[1], Path(sys.argv[2]), sys.argv[3:]
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t434 import recipe as R
from tools.t434 import fusion as F
from tools.t406 import common as C
from tools.t406 import conversion as CV
SE = CV.frozen()[0]

T = "/scratch/mforooz/t434"
RUN = "base_mm_nd_trainonly"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
RIDGE = Path(f"{T}/valboard/cores_late/_ridge/{RUN}/val/pred/full/counts")
CACHE = SE.BOARDS["validation"]["cache"]
assert "blind" not in str(CACHE), CACHE
PILOT = ["chr1", "chr8", "chr21"]
SHARES = (0.625, 0.25, 0.0)


def fin(x, y):
    n = x.size
    mx, my = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    cxy = float(np.dot(x - mx, y - my)) / n
    mse = float(np.mean((x - y) ** 2))
    return {"n": int(n), "r": cxy / math.sqrt(vx * vy), "height_ratio": math.sqrt(vx / vy),
            "best_slope": cxy / vx, "r2_raw": 1 - mse / vy, "mean_x": float(mx), "mean_y": float(my)}


def qmatch(v_model, v_other):
    order = np.lexsort((v_model, v_other))
    out = np.empty_like(v_model)
    out[order] = np.sort(v_model)
    return out


with open(f"{T}/valboard/targets.tsv") as fh:
    TROWS = {r["track"]: r for r in csv.DictReader(fh, delimiter="\t")}
recipe = json.loads(Path(f"{KIT}/cruxvault/results/t434/recipe/recipe_v1.json").read_text())
bl = C.blacklist()
OUT.mkdir(parents=True, exist_ok=True)
for TRACK in TRACKS:
    t0 = time.time()
    dst = OUT / f"{TRACK}.json"
    if dst.is_file():
        continue
    trow = TROWS[TRACK]
    rh5 = RIDGE / f"{TRACK}.h5"
    if not rh5.is_file():
        dst.write_text(json.dumps({"track": TRACK, "have_ridge": False}) + "\n")
        continue
    row = R.target_row_by_id(TABLES, trow["measurement_id"])
    proc = R.processing_for(row, recipe["processing"]["validation"], None)
    if proc.control != "none":
        proc = dataclasses.replace(proc, control=recipe["control"])
    attrs, core = R.load_core(R.core_path(f"{T}/cores", RUN, "arithmetic", "val", TRACK), PILOT)
    cell = attrs.get("cell", row.get("cell", ""))
    d = F.target_d(trow)
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    truth = C.load_truth(CACHE, TRACK)
    vm = np.concatenate([np.asarray(core[c][0], np.float64) for c in PILOT])
    vr = np.concatenate([F.ridge_core(rh5, c, d, core[c][0].shape[0]) for c in PILOT])
    off = np.concatenate([[0], np.cumsum([core[c][0].shape[0] for c in PILOT])])
    variants = {"model": vm}
    for w in SHARES:
        b = F.blend_v(vm, vr, w).astype(np.float64)
        variants[f"blend_{w}"] = b
        variants[f"qm_{w}"] = qmatch(vm, b)
    res = {"track": TRACK, "have_ridge": True, "assay": row["assay"], "assay_class": row["assay_class"],
           "cell": cell, "run_type": row["run_type"], "depth_reads": row["depth_reads"],
           "core": {}, "moments": {}}
    for name, v in variants.items():
        top = np.sort(v)[-max(1, v.size // 100):]
        res["core"][name] = {"mean": float(v.mean()), "top1pct_mean": float(top.mean()),
                             "max": float(v.max()),
                             "r_log_with_model": float(np.corrcoef(np.log1p(v), np.log1p(vm))[0, 1])}
        xs, ys = [], []
        for i, c in enumerate(PILOT):
            vv, n, ctl = v[off[i]:off[i + 1]], core[c][1], core[c][2]
            sig = R.render(vv, n, ctl, proc, math.inf, R._avg_ctl(avg, c, cell)).astype(np.float64)
            keep = np.ones(sig.shape[0], bool)
            ids = bl.get(c)
            if ids is not None and len(ids):
                keep[ids[ids < sig.shape[0]]] = False
            x = sig[keep]
            y = np.asarray(truth[c], np.float64)
            if abs(x.size - y.size) > 1:
                raise SystemExit(f"{TRACK} {c}: {x.size} vs {y.size} bins")
            L = min(x.size, y.size)
            xs.append(x[:L]); ys.append(y[:L])
        res["moments"][name] = fin(np.concatenate(xs), np.concatenate(ys))
    tmp = OUT / f"{TRACK}.json.tmp"
    tmp.write_text(json.dumps(res, indent=1) + "\n")
    tmp.rename(dst)
    print(f"DONE {TRACK} {time.time() - t0:.0f}s", flush=True)
