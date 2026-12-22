"""The proxy of the no-neighbor lead: rendered validation tracks against the truth, per experiment.
usage: score_v.py <kit> <out dir> <track> [<track> ...]
Adapted from the cross-cell statistics lead's score_v.py (same rendering calls). Chromosomes chr8
and chr21, all bins that the frozen scorer keeps (so the dead start of chr21 is not sampled alone).
Tables eic_v1_3. Reads no blind data and fits nothing.

Models (each a stored core, read only):
  base_s0, base_s1, base_s2   the unchanged model, seeds 0, 1, 2 (the yardstick of the seed noise)
  base_ens                    their arithmetic mean (the recipe's ensemble)
  <arm>_s<seed>               every finished core under <W>/cores/<arm>/seed<seed>/val
Every form is rendered as recipe version 2 renders: the tag cap of the run type, no shrinkage, no
ceiling, the mixed control. Forms:
  model                 the model's core alone
  mm_<ridge>            expm1(0.25 log1p(model) + 0.75 log1p(s x ridge)), s = sum(model) / sum(ridge)
                        (the recipe's mean-matched blend at model share 0.25)
  ridge_<ridge>         s x ridge alone (base_ens only)
Ridges: stored (the validation ridge of the board, fitted genome-wide; the blend-fix refit without
the defective library where one exists), shipped (the same rule refitted here on chr8 and chr21),
sca5 (the shipped fit without its nearest-cell predictors), top5 and all (tools/t434/nn_ridge.py:
no ranking of cell types anywhere), lr3 and lr6 (the rule of `all` with the cross-cell mean replaced
by the low-rank cell code predictor of 3 or 6 directions), meanonly, lr3only and lr6only (the
cross-cell mean, or the low-rank predictor, with no same-cell assay). Arms get model, mm_stored,
mm_shipped and mm_all only.
Check of the proxy (base_ens only): the plain blend with the stored ridge at the recorded
processing for model shares 0, 0.1, 0.25, 0.45, 0.625, 0.8 and 1 (form plain_w<share>), to compare
with the genome-wide boards of cruxvault/results/t434/capsweep/boards_w."""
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
W = f"{T}/next/noneighbour"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
CACHE = SE.BOARDS["validation"]["cache"]
assert "blind" not in str(CACHE), CACHE
CHROMS = ["chr8", "chr21"]
POOL = 40
W_MODEL = 0.25
SHARES = (0.0, 0.1, 0.25, 0.45, 0.625, 0.8, 1.0)
BASE = {f"base_s{s}": f"{T}/cores/base_mm_nd_trainonly/seed{s}/val" for s in (0, 1, 2)}
BASE["base_ens"] = f"{T}/cores/base_mm_nd_trainonly/ens_arithmetic/val"
ARMS = {f"{d.parent.name}_s{d.name[4:]}": str(d / "val")
        for d in sorted(Path(f"{W}/cores").glob("*/seed*")) if (d / "val").is_dir()}
BF = f"{T}/leads/xcell-blendfix/ridge_basend/val_pilot/pred/full/counts"
RSTORE = f"{T}/valboard/cores_late/_ridge/base_mm_nd_trainonly/val/pred/full/counts"
RIDGES = {"shipped": f"{W}/ridge/shipped/pred/full/counts",
          "sca5": f"{W}/ridge/shipped/pred/same_cell_average/counts",
          "top5": f"{W}/ridge/top5/pred/same_cell_average/counts",
          "all": f"{W}/ridge/all/pred/same_cell_average/counts",
          "meanonly": f"{W}/ridge/all/pred/average_only/counts",
          "lr3": f"{W}/ridge/lowrank3/pred/same_cell_average/counts",
          "lr3only": f"{W}/ridge/lowrank3/pred/average_only/counts",
          "lr6": f"{W}/ridge/lowrank6/pred/same_cell_average/counts",
          "lr6only": f"{W}/ridge/lowrank6/pred/average_only/counts"}
ARM_RIDGES = ("stored", "shipped", "all")
KEYS = ("n", "r", "mse_over_var", "mse", "r_1kb", "mse_over_var_1kb", "mean_x", "mean_y",
        "best_slope", "r_chr8", "r_chr21")


def pool(a):
    n = a.size // POOL
    return a[: n * POOL].reshape(n, POOL).mean(1)


def fin(x, y):
    n = x.size
    mx, my = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    cxy = float(np.dot(x - mx, y - my)) / n
    mse = float(np.mean((x - y) ** 2))
    return {"n": int(n), "r": cxy / math.sqrt(vx * vy) if vx > 0 else float("nan"),
            "mse_over_var": mse / vy, "best_slope": cxy / vx if vx > 0 else float("nan"),
            "mean_x": float(mx), "mean_y": float(my)}


with open(f"{W}/code/targets.tsv") as fh:
    TROWS = {r["track"]: r for r in csv.DictReader(fh, delimiter="\t")}
recipe = json.loads(Path(f"{KIT}/cruxvault/results/t434/recipe/recipe_v2.json").read_text())
assert recipe["cross_cell"] == {"mode": "late", "weight": W_MODEL, "mean_match": True, "store": ""}
assert recipe["height"]["rule"] == "none" and recipe["cap"]["rule"] == "none"
bl = C.blacklist()
OUT.mkdir(parents=True, exist_ok=True)
for TRACK in TRACKS:
    t0 = time.time()
    dst = OUT / f"{TRACK}.json"
    if dst.is_file():
        continue
    row = R.target_row_by_id(TABLES, TROWS[TRACK]["measurement_id"])
    proc = R.processing_for(row, recipe["processing"]["validation"], None)
    if proc.control != "none":
        proc = dataclasses.replace(proc, control=recipe["control"])
    capped = R.apply_tag_cap(proc, row["assay_class"])
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    truth = C.load_truth(CACHE, TRACK)
    res = {"track": TRACK, "assay": row["assay"], "assay_class": row["assay_class"],
           "run_type": row["run_type"], "chroms": CHROMS, "tags_recorded": float(proc.tags),
           "tags_capped": float(capped.tags), "models": {}, "ridge_files": {}}

    def measure(cell, core, parts, pr):
        """Measures of one core (list of per-chromosome arrays) rendered at processing `pr`."""
        xs, ys = [], []
        for c, v in zip(CHROMS, parts):
            _, n, ctl = core[c]
            sig = R.render(np.asarray(v, np.float64), n, ctl, pr, math.inf,
                           R._avg_ctl(avg, c, cell)).astype(np.float64)
            keep = np.ones(sig.shape[0], bool)
            ids = bl.get(c)
            if ids is not None and len(ids):
                keep[ids[ids < sig.shape[0]]] = False
            x, y = sig[keep], np.asarray(truth[c], np.float64)
            if abs(x.size - y.size) > 1:
                raise SystemExit(f"{TRACK} {c}: {x.size} vs {y.size} bins")
            L = min(x.size, y.size)
            xs.append(x[:L]); ys.append(y[:L])
        X, Y = np.concatenate(xs), np.concatenate(ys)
        m = fin(X, Y)
        for c, x, y in zip(CHROMS, xs, ys):
            m["r_" + c] = fin(x, y)["r"]
        k = fin(np.concatenate([pool(x) for x in xs]), np.concatenate([pool(y) for y in ys]))
        m["r_1kb"], m["mse_over_var_1kb"] = k["r"], k["mse_over_var"]
        m["mse"] = m["mse_over_var"] * float(Y.var())
        return {k: m[k] for k in KEYS}

    rfiles = {}
    stored = Path(BF) / f"{TRACK}.h5"
    if not stored.is_file():
        stored = Path(RSTORE) / f"{TRACK}.h5"
    if stored.is_file():
        rfiles["stored"] = stored
    for name, d0 in RIDGES.items():
        if (Path(d0) / f"{TRACK}.h5").is_file():
            rfiles[name] = Path(d0) / f"{TRACK}.h5"
    res["ridge_files"] = {k: str(v) for k, v in rfiles.items()}
    d = F.target_d(dict(row, track=TRACK))
    for name, store in {**BASE, **ARMS}.items():
        path = Path(store) / f"{TRACK}.h5"
        if not path.is_file() or not Path(str(path) + ".done").exists():
            continue
        attrs, core = R.load_core(path, CHROMS)
        cell = attrs.get("cell", row.get("cell", ""))
        res["cell"] = cell
        parts = [np.maximum(np.asarray(core[c][0], np.float64), 0.0) for c in CHROMS]
        cuts = np.cumsum([p.size for p in parts])[:-1]
        vm = np.concatenate(parts)
        forms = {"model": (vm, capped)}
        ridges = {}
        for rn, rp in rfiles.items():
            if name in ARMS and rn not in ARM_RIDGES:
                continue
            vr = np.concatenate([F.ridge_core(rp, c, d, core[c][0].shape[0]) for c in CHROMS])
            ridges[rn] = vr
            sc = F.mean_match_scale(F.pos_sum(vm), F.pos_sum(vr))
            forms[f"mm_{rn}"] = (np.asarray(F.blend_v(vm, vr * sc, W_MODEL), np.float64), capped)
            if name == "base_ens":
                forms[f"ridge_{rn}"] = (vr * sc, capped)
        if name == "base_ens" and "stored" in ridges:
            for w in SHARES:
                forms[f"plain_w{w}"] = (np.asarray(F.blend_v(vm, ridges["stored"], w), np.float64), proc)
        res["models"][name] = {"core_mean": float(vm.mean()),
                               "core_top1pct_mean": float(np.sort(vm)[-max(1, vm.size // 100):].mean())}
        for form, (v, pr) in forms.items():
            res["models"][name][form] = measure(cell, core, np.split(v, cuts), pr)
    if any(b not in res["models"] for b in BASE):
        print(f"INCOMPLETE {TRACK} {sorted(res['models'])}: nothing written", flush=True)
        continue
    tmp = OUT / f"{TRACK}.json.tmp"
    tmp.write_text(json.dumps(res, indent=1) + "\n")
    tmp.rename(dst)
    print(f"DONE {TRACK} models {sorted(res['models'])} ridges {sorted(rfiles)} {time.time() - t0:.0f}s",
          flush=True)
