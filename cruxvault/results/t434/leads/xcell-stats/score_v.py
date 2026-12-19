"""Rendered validation tracks against the truth, per experiment (cross-cell statistics lead).
usage: score_v.py <kit> <out dir> <track> [<track> ...]
Adapted from the embedding lead's score_v.py (same rendering calls). Chromosomes chr8 and chr21.
Variants, each one model alone (no ridge, no blend):
  base_s0, base_s1, base_s2   the stored cores of the unchanged model, seeds 0, 1, 2
  arm_meanstd                 the mean + standard deviation run, seed 0
  arm_medianiqr               the median + interquartile range run, seed 0
Each core is rendered at the experiment's recorded processing with the frozen recipe's control and no
ceiling, then compared with the validation truth at 25 bp and after averaging both over consecutive
blocks of 40 scored bins (1 kb; blocks are cut per chromosome on the blacklist-deleted grid and the
trailing remainder is dropped). A variant whose core file is absent is skipped. Reads no blind data
and fits nothing."""
import csv, dataclasses, json, math, sys, time
from pathlib import Path
import numpy as np
import h5py

KIT, OUT, TRACKS = sys.argv[1], Path(sys.argv[2]), sys.argv[3:]
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t434 import recipe as R
from tools.t406 import common as C
from tools.t406 import conversion as CV
SE = CV.frozen()[0]

T = "/scratch/mforooz/t434"
W = f"{T}/leads/xcell-stats"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
CACHE = SE.BOARDS["validation"]["cache"]
assert "blind" not in str(CACHE), CACHE
CHROMS = ["chr8", "chr21"]
STORES = {"base_s0": f"{T}/cores/base_mm_nd_trainonly/seed0/val",
          "base_s1": f"{T}/cores/base_mm_nd_trainonly/seed1/val",
          "base_s2": f"{T}/cores/base_mm_nd_trainonly/seed2/val",
          "arm_meanstd": f"{W}/cores/base_mm_nd_xstats_meanstd/seed0/val",
          "arm_medianiqr": f"{W}/cores/base_mm_nd_xstats_medianiqr/seed0/val"}
NEED = [a for a in ("arm_meanstd", "arm_medianiqr") if Path(STORES[a]).is_dir()]
POOL = 40


def pool(a):
    n = a.size // POOL
    return a[: n * POOL].reshape(n, POOL).mean(1)


def fin(x, y):
    n = x.size
    mx, my = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    cxy = float(np.dot(x - mx, y - my)) / n
    mse = float(np.mean((x - y) ** 2))
    return {"n": int(n), "r": cxy / math.sqrt(vx * vy), "mse_over_var": mse / vy,
            "best_slope": cxy / vx, "mean_x": float(mx), "mean_y": float(my)}


def rank(a):
    from scipy.stats import rankdata
    return rankdata(a)


with open(f"{W}/code/targets.tsv") as fh:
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
    row = R.target_row_by_id(TABLES, trow["measurement_id"])
    proc = R.processing_for(row, recipe["processing"]["validation"], None)
    if proc.control != "none":
        proc = dataclasses.replace(proc, control=recipe["control"])
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    truth = C.load_truth(CACHE, TRACK)
    res = {"track": TRACK, "assay": row["assay"], "assay_class": row["assay_class"],
           "run_type": row["run_type"], "chroms": CHROMS, "variants": {}, "core": {}}
    for name, store in STORES.items():
        path = Path(store) / f"{TRACK}.h5"
        if not path.is_file() or not Path(str(path) + ".done").exists():
            continue
        attrs, core = R.load_core(path, CHROMS)
        cell = attrs.get("cell", row.get("cell", ""))
        res["cell"] = cell
        xs, ys, vs, vk = [], [], [], []
        for c in CHROMS:
            v, n, ctl = core[c]
            sig = R.render(np.asarray(v, np.float64), n, ctl, proc, math.inf,
                           R._avg_ctl(avg, c, cell)).astype(np.float64)
            keep = np.ones(sig.shape[0], bool)
            ids = bl.get(c)
            if ids is not None and len(ids):
                keep[ids[ids < sig.shape[0]]] = False
            x = sig[keep]
            y = np.asarray(truth[c], np.float64)
            if abs(x.size - y.size) > 1:
                raise SystemExit(f"{TRACK} {c}: {x.size} vs {y.size} bins")
            L = min(x.size, y.size)
            xs.append(x[:L]); ys.append(y[:L]); vs.append(np.asarray(v, np.float64))
            vk.append(np.asarray(v, np.float64)[keep][:L])
        X, Y = np.concatenate(xs), np.concatenate(ys)
        m = fin(X, Y)
        for c, x, y in zip(CHROMS, xs, ys):
            m["r_" + c] = fin(x, y)["r"]
        # second route, without the rendering code: the unrendered core against the truth
        m["r_core"] = fin(np.concatenate(vk), Y)["r"]
        k = fin(np.concatenate([pool(x) for x in xs]), np.concatenate([pool(y) for y in ys]))
        m["r_1kb"], m["mse_over_var_1kb"] = k["r"], k["mse_over_var"]
        m["mse"] = m["mse_over_var"] * float(Y.var())
        m["spearman"] = fin(rank(X), rank(Y))["r"]
        res["variants"][name] = m
        vv = np.concatenate(vs)
        res["core"][name] = {"mean": float(vv.mean()),
                             "top1pct_mean": float(np.sort(vv)[-max(1, vv.size // 100):].mean())}
    if not NEED or any(a not in res["variants"] for a in NEED + ["base_s0", "base_s1", "base_s2"]):
        print(f"INCOMPLETE {TRACK} {sorted(res['variants'])}: nothing written", flush=True)
        continue
    tmp = OUT / f"{TRACK}.json.tmp"
    tmp.write_text(json.dumps(res, indent=1) + "\n")
    tmp.rename(dst)
    print(f"DONE {TRACK} {sorted(res['variants'])} {time.time() - t0:.0f}s", flush=True)
