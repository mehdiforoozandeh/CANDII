"""Height-shift diagnosis, second method: swap the value distribution between two stored cores.
usage: swap.py <kit> <out dir> <track> [<track> ...]
For chr21 and chr8 together. "A_as_B" keeps the rank order of run A (where its peaks are) and takes
the sorted values of run B on the same chromosome (how tall they are); the size and the control of
run A are kept. Each variant is rendered and compared with the validation truth by the calls of
fam.py. Also writes, for baseline seed 0, how much the expected counts at the processing of the
experiment move when the core rises by 30% (the elasticity at the top 1% of core bins).
Reads validation truth only. Fits nothing."""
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
}
OTHERS = [k for k in STORES if k != "base_s0"]


def stats(x, y, vk):
    m = x.size
    cxy = float(np.dot(x - x.mean(), y - y.mean())) / m
    return {"n": int(m), "r": cxy / math.sqrt(x.var() * y.var()), "best_slope": cxy / x.var(),
            "mse_over_var": float(np.mean((x - y) ** 2)) / y.var(),
            "r_core": float(np.corrcoef(vk, y)[0, 1]), "mean_x": float(x.mean())}


def as_other(v_rank, v_values):
    """rank order of v_rank, sorted values of v_values (same length)."""
    out = np.empty_like(v_rank)
    out[np.argsort(v_rank, kind="stable")] = np.sort(v_values)
    return out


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
    have = [k for k in STORES if (Path(STORES[k]) / f"{TRACK}.h5.done").exists()]
    data = {}
    ok = True
    for name in have:
        with h5py.File(Path(STORES[name]) / f"{TRACK}.h5", "r") as f:
            if any(c not in f["v"] for c in CHROMS):
                continue
            cell = f.attrs.get("cell", row.get("cell", ""))
            cell = cell.decode() if isinstance(cell, bytes) else cell
            data[name] = {c: (f["v"][c][:].astype(np.float64), f["n"][c][:].astype(np.float64),
                              f["ctl_v"][c][:] if "ctl_v" in f and c in f["ctl_v"] else None) for c in CHROMS}
    if "base_s0" not in data:
        print(f"SKIP {TRACK}: no baseline seed 0", flush=True)
        continue
    keep, ys = {}, {}
    for c in CHROMS:
        k = np.ones(data["base_s0"][c][0].shape[0], bool)
        ids = bl.get(c)
        if ids is not None and len(ids):
            k[ids[ids < k.size]] = False
        keep[c] = k
        ys[c] = np.asarray(truth[c], np.float64)

    def score(vs, src):
        """vs: {chrom: core}; size and control from run `src`."""
        xs, yy, vv = [], [], []
        for c in CHROMS:
            _, n, ctl = data[src][c]
            sig = R.render(vs[c], n, ctl, proc, math.inf, R._avg_ctl(avg, c, cell)).astype(np.float64)
            x = sig[keep[c]]
            m = min(x.size, ys[c].size)
            xs.append(x[:m]); yy.append(ys[c][:m]); vv.append(vs[c][keep[c]][:m])
        return stats(np.concatenate(xs), np.concatenate(yy), np.concatenate(vv))

    res = {"track": TRACK, "assay": row["assay"], "run_type": row["run_type"], "variants": {}}
    for name in data:
        res["variants"][name] = score({c: data[name][c][0] for c in CHROMS}, name)
    for o in OTHERS:
        if o not in data:
            continue
        res["variants"][f"base_s0_as_{o}"] = score(
            {c: as_other(data["base_s0"][c][0], data[o][c][0]) for c in CHROMS}, "base_s0")
        res["variants"][f"{o}_as_base_s0"] = score(
            {c: as_other(data[o][c][0], data["base_s0"][c][0]) for c in CHROMS}, o)
    # elasticity of the expected counts to the core, baseline seed 0, at the top 1% of core bins
    el = []
    for c in CHROMS:
        v, n, _ = data["base_s0"][c]
        k = max(1, v.size // 100)
        top = np.argpartition(v, v.size - k)[v.size - k:]
        a = R.counts(v[top], n[top], proc)
        b = R.counts(1.3 * v[top], n[top], proc)
        el.append(np.log(b / a) / math.log(1.3))
    el = np.concatenate(el)
    res["elasticity_top1"] = {"median": float(np.median(el)), "q10": float(np.quantile(el, 0.1)),
                              "q90": float(np.quantile(el, 0.9)), "dedup_render": bool(
                                  proc.run_type == "single" and proc.dedup and proc.removal_reads)}
    tmp = OUT / f"{TRACK}.json.tmp"
    tmp.write_text(json.dumps(res) + "\n")
    tmp.rename(dst)
    print(f"DONE {TRACK} variants={len(res['variants'])} {time.time() - t0:.0f}s", flush=True)
