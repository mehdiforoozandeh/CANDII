"""Processing test of the neighbor-cell ridge on paired-end or mixed TRAINING libraries (no model, no
blind data). usage: ptest.py <kit> <out dir> <task index | list>
For one library X (cell c, assay a): the ridge of tools/t406/xcell_regress.py is fitted with X in the
target's place (X's cell is left out of every average, pool and fit; X is never read by the fit), on
the pilot chromosomes. Two input arms: `base` (the cell's training base views) and `seinputs` (every
paired-end or mixed input replaced by the single-end deduplicated view of the same reads; run only
when it differs). Each prediction is rendered twice and compared with X's own reads in two views:
  pe   rendered at the base row's recorded processing, against the base view's counts
  se   rendered at the `se` row's processing, against the single-end deduplicated view's counts
The "truth" of a view is its observed counts passed through the same frozen conversion and the same
class-average control as the prediction. Defective experiments (run.json dropped_defective) are
never a target, an input, a fit track or an average member."""
import csv, dataclasses, json, math, sys, time
from pathlib import Path
import numpy as np
import h5py

KIT, OUT, TASK = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t406 import xcell_regress as XR
from tools.t406 import common as C
from tools.t434 import fusion as F
from tools.t434 import recipe as R

TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
MEAS = f"{TABLES}/measurements.tsv"
AVERAGE = "/scratch/mforooz/onion/aux/eic_v1_3_average.h5"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
DEFECT = {"ENCSR539TKY", "ENCSR806XIU"}
PILOT = ["chr1", "chr8", "chr21"]

rows = XR.read_tsv(MEAS)
by = {r["measurement_id"]: r for r in rows}


def is_base(r):
    return (r["in_eic"] == "train" and r["unit"] == "pooled" and r["layer"] == "uniform"
            and not r["arm_knob"] and "ontrol" not in r["assay"])


se_of = {r["experiment"]: r["measurement_id"] for r in rows
         if r["in_eic"] == "train" and r["unit"] == "pooled" and r["layer"] == "uniform" and r["arm_knob"] == "se"}
targets = sorted((r for r in rows if is_base(r) and not r["run_type"].startswith("single")
                  and r["experiment"] not in DEFECT), key=lambda r: r["measurement_id"])
if TASK == "list":
    for i, r in enumerate(targets):
        print(i, r["measurement_id"], r["assay"], r["cell"], r["run_type"], se_of.get(r["experiment"]))
    sys.exit(0)
t = targets[int(TASK)]
exp = t["experiment"]
OUT.mkdir(parents=True, exist_ok=True)
dst = OUT / f"{exp}.json"
if dst.is_file():
    sys.exit(0)
t0 = time.time()


class Store(XR.Store):
    def members(self, assay):
        return {c: m for c, m in super().members(assay).items() if m.split(".")[0] not in DEFECT}

    def average(self, assay, chrom, exclude_cells):
        keep = [m for c, m in sorted(self.members(assay).items()) if c not in exclude_cells]
        s = np.zeros(self.length(chrom), np.float64)
        if not keep:
            return s
        for m in keep:
            s += self.counts(m, chrom)
        return s / len(keep)


def fin(x, y):
    mx, my = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    cxy = float(np.dot(x - mx, y - my)) / x.size
    return {"n": int(x.size), "r": cxy / math.sqrt(vx * vy), "height_ratio": math.sqrt(vx / vy),
            "best_slope": cxy / vx, "r2_raw": 1 - float(np.mean((x - y) ** 2)) / vy}


kept0 = [m for m in F.kept_inputs(by, AVERAGE, {"cell": t["cell"], "assay": t["assay"], "experiment": exp,
                                                "measurement_id": t["measurement_id"]})
         if m.split(".")[0] not in DEFECT]
kept_se = [se_of[by[m]["experiment"]] if (not by[m]["run_type"].startswith("single")
                                          and by[m]["experiment"] in se_of) else m for m in kept0]
arms = {"base": kept0}
if kept_se != kept0:
    arms["seinputs"] = kept_se
res = {"experiment": exp, "assay": t["assay"], "assay_class": t["assay_class"], "cell": t["cell"],
       "run_type": t["run_type"], "depth_reads": t["depth_reads"], "se_view": se_of.get(exp),
       "se_view_depth_reads": by[se_of[exp]]["depth_reads"], "inputs": {}, "views": {}, "scores": {}, "fit": {}}
bl = C.blacklist()
views = {"pe": t["measurement_id"], "se": se_of[exp]}
route = R.route_of(t["assay_class"])
avg = h5py.File(AVGCTL, "r") if route == "chip" else None
truth, procs, ctls = {}, {}, {}
for vname, mid in views.items():
    row = R.target_row_by_id(TABLES, mid)
    assert row["in_eic"] == "train", row["in_eic"]
    proc = R.processing_for(row, "recorded")
    if proc.control != "none":
        proc = dataclasses.replace(proc, control="mixed")
    d = F.target_d(dict(row, track=exp))
    ptruth = dataclasses.replace(proc, dedup=False, removal_reads=None)
    ys = []
    with h5py.File(row["counts_path"][3:], "r") as f:       # proves the view file opens and reads
        for c in PILOT:
            x = f[c][:].astype(np.float64)
            a_c = R._avg_ctl(avg, c, t["cell"]) if avg is not None else None
            ctl_v = None if a_c is None else np.asarray(a_c, np.float64) * R.G_BP / (R.FAIR_DEPTH * R.AVG_EXT)
            L = x.shape[0] if a_c is None else min(x.shape[0], len(a_c))
            ctls[(vname, c)] = (None if a_c is None else np.asarray(a_c)[:L], None if ctl_v is None else ctl_v[:L], L)
            v_obs = x[:L] * R.G_BP / (float(row["depth_reads"]) * d)
            ys.append(R.render(v_obs, None, ctls[(vname, c)][1], ptruth, math.inf, ctls[(vname, c)][0]).astype(np.float64))
    truth[vname], procs[vname] = ys, (proc, d)
    res["views"][vname] = {"measurement_id": mid, "processing": {k: (x if isinstance(x, (int, float, str, type(None))) else str(x))
                                                                 for k, x in vars(proc).items()}, "d": d,
                           "counts_sum_pilot": float(sum(float(y.sum()) for y in ys))}


def keepmask(c, L):
    k = np.ones(L, bool)
    ids = bl.get(c)
    if ids is not None and len(ids):
        k[ids[ids < L]] = False
    return k


Lc = {c: min(len(truth["pe"][i]), len(truth["se"][i])) for i, c in enumerate(PILOT)}
tp = np.concatenate([truth["pe"][i][:Lc[c]][keepmask(c, Lc[c])] for i, c in enumerate(PILOT)])
ts = np.concatenate([truth["se"][i][:Lc[c]][keepmask(c, Lc[c])] for i, c in enumerate(PILOT)])
res["truth_pe_on_truth_se"] = fin(ts, tp)       # best_slope: multiplier of the se truth that fits the pe truth
for arm, kept in arms.items():
    store = Store(MEAS, AVERAGE, PILOT)
    tgt = dict(track=exp, cell=t["cell"], assay=t["assay"], measurement_id=t["measurement_id"],
               depth_reads=XR.COMMON_DEPTH, kept_inputs=kept)
    res["inputs"][arm] = [(m, by[m]["assay"], by[m]["run_type"]) for m in kept]
    try:
        out, frows = XR.run_target(store, tgt)
    except SystemExit as e:
        res["fit"][arm] = {"fail": str(e.code)}
        continue
    bad = [m for m in set(store.reads) if m.split(".")[0] in DEFECT | {exp}]
    if bad:
        raise SystemExit(f"{exp}: the fit read {bad}")
    res["fit"][arm] = {"fit_cells": [r["cell"] for r in frows if r["role"] == "fit"],
                       "fit_run_types": [by[store.members(t["assay"])[r["cell"]]]["run_type"] for r in frows if r["role"] == "fit"],
                       "r_fit_full": [r.get("r_fit_full") for r in frows if r["role"] == "fit"]}
    mu = out["full"]
    for vname in views:
        proc, d = procs[vname]
        xs = []
        for i, c in enumerate(PILOT):
            L = Lc[c]
            m = np.zeros(L); k = min(L, mu[c].shape[0]); m[:k] = mu[c][:k]
            v_r = m * R.G_BP / (XR.COMMON_DEPTH * d)
            a_c, ctl_v, _ = ctls[(vname, c)]
            sig = R.render(v_r, None, None if ctl_v is None else ctl_v[:L], proc, math.inf,
                           None if a_c is None else a_c[:L]).astype(np.float64)
            xs.append(sig[keepmask(c, L)])
        res["scores"][f"{arm}|{vname}"] = fin(np.concatenate(xs), tp if vname == "pe" else ts)
    print(f"{exp} arm {arm} done {time.time() - t0:.0f}s", flush=True)
tmp = OUT / f"{exp}.json.tmp"
tmp.write_text(json.dumps(res, indent=1, default=str) + "\n")
tmp.rename(dst)
print(f"DONE {exp} {time.time() - t0:.0f}s", flush=True)
