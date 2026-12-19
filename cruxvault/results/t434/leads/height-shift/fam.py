"""Height-shift diagnosis: one scorer for every stored validation core, plus pairwise distances.
usage: fam.py <kit> <out dir> <track> [<track> ...]
For each track and each of chr21, chr8: loads the stored core of every run that has it, renders it
with the frozen recipe (model alone, no ceiling; the calls of the embedding lead's score_v.py), and
writes per-run statistics and pairwise statistics. Reads validation truth only. Fits nothing."""
import csv, dataclasses, itertools, json, math, sys, time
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
L = f"{T}/leads"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
CACHE = SE.BOARDS["validation"]["cache"]
assert "blind" not in str(CACHE), CACHE
CHROMS = ["chr21", "chr8"]
STORES = {
    "base_s0": f"{T}/cores/base_mm_nd_trainonly/seed0/val",
    "base_s1": f"{T}/cores/base_mm_nd_trainonly/seed1/val",
    "base_s2": f"{T}/cores/base_mm_nd_trainonly/seed2/val",
    "embed": f"{L}/xcell-embed/cores/base_mm_nd_cellemb/seed0/val",
    "dna": f"{L}/dna-encoder/cores/base_mm_nd_dnaenc/seed0/val",
    "coarsefx": f"{L}/coarse-loss/store_fixed_pilot/base_mm_nd_trainonly_coarse_fixed/seed0/val",
    "xs_ms": f"{L}/xcell-stats/cores/base_mm_nd_xstats_meanstd/seed0/val",
    "xs_mi": f"{L}/xcell-stats/cores/base_mm_nd_xstats_medianiqr/seed0/val",
    "big": f"{L}/bigger-model/cores/big_p4x/seed0/val",
    "hpo_s0": f"{L}/hpo/cores/r0_1/seed0/val",
    "hpo_s1": f"{L}/hpo/cores/r0_2/seed1/val",
    "hpo_s2": f"{L}/hpo/cores/r0_3/seed2/val",
}
FAMILY = ["base_s0", "base_s1", "base_s2", "embed", "dna", "coarsefx", "xs_ms", "xs_mi", "big"]


def corr(x, y):
    mx, my = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    if vx <= 0 or vy <= 0:
        return float("nan")
    return float(np.dot(x - mx, y - my) / x.size / math.sqrt(vx * vy))


def topmean(a, k):
    return float(np.partition(a, a.size - k)[a.size - k:].mean())


with open(f"{L}/xcell-embed/code/targets.tsv") as fh:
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
           "run_type": row["run_type"], "proc": str(proc), "runs": [], "pairs": []}
    for c in CHROMS:
        y_all = np.asarray(truth[c], np.float64)
        vs = {}
        for name, store in STORES.items():
            path = Path(store) / f"{TRACK}.h5"
            if not path.is_file() or not Path(str(path) + ".done").exists():
                continue
            with h5py.File(path, "r") as f:
                if c not in f["v"]:
                    continue
                v = f["v"][c][:].astype(np.float64)
                n = f["n"][c][:].astype(np.float64)
                ctl = f["ctl_v"][c][:] if "ctl_v" in f and c in f["ctl_v"] else None
                cell = f.attrs.get("cell", row.get("cell", ""))
                cell = cell.decode() if isinstance(cell, bytes) else cell
            sig = R.render(v, n, ctl, proc, math.inf, R._avg_ctl(avg, c, cell)).astype(np.float64)
            keep = np.ones(sig.shape[0], bool)
            ids = bl.get(c)
            if ids is not None and len(ids):
                keep[ids[ids < sig.shape[0]]] = False
            x = sig[keep]
            if abs(x.size - y_all.size) > 1:
                raise SystemExit(f"{TRACK} {c} {name}: {x.size} vs {y_all.size} bins")
            m = min(x.size, y_all.size)
            x, y, vk, nk = x[:m], y_all[:m], v[keep][:m], n[keep][:m]
            k = max(1, m // 100)
            cxy = float(np.dot(x - x.mean(), y - y.mean())) / m
            top_v = np.argpartition(vk, m - k)[m - k:]
            top_y = np.argpartition(y, m - k)[m - k:]
            res["runs"].append({
                "run": name, "chrom": c, "n_bins": int(m),
                "core_mean": float(vk.mean()), "core_top1": float(vk[top_v].mean()),
                "core_q50": float(np.median(vk)), "core_q99": float(np.quantile(vk, 0.99)),
                "core_at_obs_top1": float(vk[top_y].mean()),
                "size_median": float(np.median(nk)), "size_at_core_top1": float(np.median(nk[top_v])),
                "size_at_obs_top1": float(np.median(nk[top_y])),
                "r_core": corr(vk, y), "r_logcore": corr(np.log(vk + 1e-3), y),
                "r": corr(x, y), "best_slope": cxy / x.var() if x.var() > 0 else float("nan"),
                "mse_over_var": float(np.mean((x - y) ** 2)) / y.var(),
                "mean_x": float(x.mean()), "mean_y": float(y.mean()),
                "x_top1": float(topmean(x, k)), "y_top1": float(topmean(y, k)),
                "x_at_obs_top1": float(x[top_y].mean()), "y_at_obs_top1": float(y[top_y].mean())})
            if name in FAMILY:
                vs[name] = vk
        for a, b in itertools.combinations([f for f in FAMILY if f in vs], 2):
            va, vb = vs[a], vs[b]
            m = va.size
            k = max(1, m // 100)
            top = np.argpartition(va * vb, m - k)[m - k:]
            res["pairs"].append({"a": a, "b": b, "chrom": c, "r_lin": corr(va, vb),
                                 "r_log": corr(np.log(va + 1e-3), np.log(vb + 1e-3)),
                                 "log_top_ratio_b_over_a": float(np.log(vb[top].mean() / va[top].mean())),
                                 "rms_log_diff": float(np.sqrt(np.mean((np.log(vb + 1e-3) - np.log(va + 1e-3)) ** 2)))})
    tmp = OUT / f"{TRACK}.json.tmp"
    tmp.write_text(json.dumps(res) + "\n")
    tmp.rename(dst)
    print(f"DONE {TRACK} runs={len(res['runs'])} pairs={len(res['pairs'])} {time.time() - t0:.0f}s", flush=True)
