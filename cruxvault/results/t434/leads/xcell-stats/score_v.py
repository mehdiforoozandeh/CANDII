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
and fits nothing.

Second comparison (does the new input replace the ridge blend?), same experiments and chromosomes,
rendering at the tag cap of the run type (at most 30 million tags for ChIP-seq, 50 million for
DNase-seq and ATAC-seq), no shrinkage, for every variant:
  model          the model's core alone
  plain          expm1(0.25 log1p(model core) + 0.75 log1p(ridge core))   (tools.t434.fusion.blend_v)
  meanmatched    the same after the ridge core is multiplied by mean(model core) / mean(ridge core)
The ridge of an experiment is the blend-fix lead's refit without the defective library where one
exists (11 experiments), else the stored validation ridge; both are read only. An experiment with no
ridge file gets no blend entry and is named in the output."""
import csv, dataclasses, json, math, os, sys, time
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


BF = f"{T}/leads/xcell-blendfix/ridge_basend/val_pilot"
RSTORE = f"{T}/valboard/cores_late/_ridge/base_mm_nd_trainonly/val"
TAG_CAP = {"chip": 30e6, "dnase": 50e6, "atac": 50e6}
W_MODEL = 0.25
from tools.t434 import fusion as F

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
    capped = dataclasses.replace(proc, tags=min(proc.tags, TAG_CAP[R.route_of(row["assay_class"])]))
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    truth = C.load_truth(CACHE, TRACK)
    res = {"track": TRACK, "assay": row["assay"], "assay_class": row["assay_class"],
           "run_type": row["run_type"], "chroms": CHROMS, "tags_recorded": float(proc.tags),
           "tags_capped": float(capped.tags), "variants": {}, "core": {}, "blend": {}}

    def measure(cell, core, parts, pr):
        """Measures of one core (list of per-chromosome arrays) rendered at processing `pr`."""
        xs, ys_ = [], []
        for c, v in zip(CHROMS, parts):
            _, n, ctl = core[c]
            sig = R.render(np.asarray(v, np.float64), n, ctl, pr, math.inf,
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
            xs.append(x[:L]); ys_.append(y[:L])
        X, Y = np.concatenate(xs), np.concatenate(ys_)
        m = fin(X, Y)
        for c, x, y in zip(CHROMS, xs, ys_):
            m["r_" + c] = fin(x, y)["r"]
        k = fin(np.concatenate([pool(x) for x in xs]), np.concatenate([pool(y) for y in ys_]))
        m["r_1kb"], m["mse_over_var_1kb"] = k["r"], k["mse_over_var"]
        m["mse"] = m["mse_over_var"] * float(Y.var())
        return m, X, Y, [x.size for x in xs]

    rpath = Path(BF) / "pred/full/counts" / f"{TRACK}.h5"
    res["ridge_source"] = "refit without the defective library"
    if not rpath.is_file():
        rpath = Path(RSTORE) / "pred/full/counts" / f"{TRACK}.h5"
        res["ridge_source"] = "stored validation ridge"
    if not rpath.is_file():
        rpath, res["ridge_source"] = None, "missing"
    d = F.target_d(dict(row, track=TRACK))
    for name, store in STORES.items():
        path = Path(store) / f"{TRACK}.h5"
        if not path.is_file() or not Path(str(path) + ".done").exists():
            continue
        attrs, core = R.load_core(path, CHROMS)
        cell = attrs.get("cell", row.get("cell", ""))
        res["cell"] = cell
        parts = [np.asarray(core[c][0], np.float64) for c in CHROMS]
        m, X, Y, lens = measure(cell, core, parts, proc)
        # second route, without the rendering code: the unrendered core against the truth
        vk = []
        for c, v, L in zip(CHROMS, parts, lens):
            keep = np.ones(v.shape[0], bool)
            ids = bl.get(c)
            if ids is not None and len(ids):
                keep[ids[ids < v.shape[0]]] = False
            vk.append(v[keep][:L])
        m["r_core"] = fin(np.concatenate(vk), Y)["r"]
        m["spearman"] = fin(rank(X), rank(Y))["r"]
        res["variants"][name] = m
        vv = np.concatenate(parts)
        res["core"][name] = {"mean": float(vv.mean()),
                             "top1pct_mean": float(np.sort(vv)[-max(1, vv.size // 100):].mean())}
        # second comparison: model alone and the two blends at the tag cap
        cuts = np.cumsum([p.size for p in parts])[:-1]
        vm = np.maximum(vv, 0.0)
        forms = {"model": vm}
        if rpath is not None:
            vr = np.concatenate([F.ridge_core(rpath, c, d, core[c][0].shape[0]) for c in CHROMS])
            forms["plain"] = F.blend_v(vm, vr, W_MODEL).astype(np.float64)
            forms["meanmatched"] = F.blend_v(vm, vr * (vm.mean() / max(vr.mean(), 1e-12)),
                                             W_MODEL).astype(np.float64)
            res["core"][name]["ridge_mean"] = float(vr.mean())
        res["blend"][name] = {}
        for form, v in forms.items():
            mb, _, _, _ = measure(cell, core, np.split(v, cuts), capped)
            res["blend"][name][form] = {k: mb[k] for k in ("n", "r", "mse_over_var", "mse", "r_1kb",
                                                           "mse_over_var_1kb", "mean_x", "mean_y",
                                                           "best_slope")}
    if (not NEED and not os.environ.get("XS_ALLOW_BASE_ONLY")) or any(a not in res["variants"] for a in NEED + ["base_s0", "base_s1", "base_s2"]):
        print(f"INCOMPLETE {TRACK} {sorted(res['variants'])}: nothing written", flush=True)
        continue
    tmp = OUT / f"{TRACK}.json.tmp"
    tmp.write_text(json.dumps(res, indent=1) + "\n")
    tmp.rename(dst)
    print(f"DONE {TRACK} {sorted(res['variants'])} ridge: {res['ridge_source']} {time.time() - t0:.0f}s",
          flush=True)
