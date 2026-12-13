"""t406 E1: three re-scoring-only correlation leads against the fair-protocol baseline, on
validation data only (sparse validation set, 43 targets; paired-end hold-out fold, 14 targets of
the fold-0 model). No training, no prediction, no blind data.

Arms (all post-processing of predictions that already exist; rules fixed in this file before any
job ran):
  1. scale   conversion fix: the plug-in -log10 p of k x (mu + eps) instead of (mu + eps), k fixed
             per assay class from the earlier validation conversion table
             (cruxvault/results/t406/conversion/variants_val.tsv, S1 entry): the k in {1, 2, 4}
             with the largest class median gwcorr gain; a class with fewer than 5 tracks keeps k 1.
             Result: SCALE_K below. Scored against the official truth.
  2. qn      our quantile normalization of the entry: the raw track quantile-normalized to the
             assay's training reference (pavg/<assay>/qref.npy of the PE fold truths: the mean of
             the sorted official training bigWig values outside the fold, 1,000,000 bins, seed 0;
             pe_truth.qnorm), against the raw track, both scored against the normalized-truth
             analog. PE fold: the fold's pinned analog (truth/pefold_norm). Sparse set: the
             official validation truth quantile-normalized to the same reference.
  3. recal   peak-height recalibration: one monotone map per assay class, picked from RECAL_GRID
             on training tracks only (the PE fold targets that are training experiments,
             predicted out of fold by the fold-0 model): the map with the largest median gwcorr
             gain over the fit tracks, identity when none gains. PE fold targets: leave the
             scored target out of the fit. Sparse targets: fit on all fold training tracks. A
             class with no fit track keeps the identity. Scored against the official truth.

Gate (one rule for every arm): pass when the 95 % paired-bootstrap interval (common.
paired_bootstrap, 10,000 resamples, seed 0) of the median per-target gwcorr difference candidate -
baseline is above 0 on the sparse set AND its lower bound is >= -0.005 on the PE fold; partial
when only one of the two holds; fail when neither holds.

    python -m tools.t406.corrfix tasks --sparse tracks_sparse.tsv --fold fold_members.tsv \
        --out tasks.tsv
    python -m tools.t406.corrfix job --tasks tasks.tsv --task I --out <rows dir>   (cluster)
    python -m tools.t406.corrfix collect --rows rows.tsv --checks checks.tsv \
        --fair-table fair_val_per_target.tsv --proxy-table proxy_per_target.tsv --out <dir>
"""
from __future__ import annotations

import argparse
import csv
import math
import statistics
import sys
import time
from pathlib import Path

import numpy as np

from tools.t406 import common as C

EPS = 1e-6
SCALES = (2.0, 4.0)
SCALE_K = {"broad_histone": 4.0, "narrow_histone": 2.0}          # other classes: 1 (no change)
POWERS = (0.5, 0.75, 1.5, 2.0)
CLIPS = (99.0, 99.9, 99.99)
RECAL_GRID = tuple(f"pow_{g:g}" for g in POWERS) + tuple(f"clip_{q:g}" for q in CLIPS)
VARIANTS_OFFICIAL = ("base",) + tuple(f"scale_{k:g}" for k in SCALES) + ("qn",) + RECAL_GRID
VARIANTS_NORMALIZED = ("base", "qn")
GATE_PE_LO = -0.005
ARMS = ("scale", "qn", "recal")
MEASURES = ("gwcorr", "mse", "top1_ratio")

ENTRY = {"sparse": "/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair",
         "pefold": "/scratch/mforooz/t406/entry/pefold_pf0_seed0"}
COUNTS = {"sparse": "/scratch/mforooz/t406/FP/pred/counts",
          "pefold": "/scratch/mforooz/t406/pefold/PF2/pred/counts"}
TRUTH = {"sparse": "/scratch/mforooz/eicx/val/score_cache",
         "pefold": "/scratch/mforooz/t406/pefold/truth/pefold"}
NORM_TRUTH_PEFOLD = "/scratch/mforooz/t406/pefold/truth/pefold_norm"
PAVG = "/scratch/mforooz/t406/pefold/pavg"

TASK_COLS = ("set", "track", "cell", "assay", "assay_class", "in_eic", "raw", "counts", "cov",
             "truth", "norm_truth", "qref")
ROW_COLS = ("set", "track", "cell", "assay", "assay_class", "in_eic", "variant", "truth_kind",
            "n_bins", "gwcorr", "mse", "top1_ratio")
CHECK_COLS = ("set", "track", "n_bins", "recompute_max_abs", "seconds")


def log(msg):
    print(f"[corrfix {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def _g(v) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        return "" if math.isnan(v) else f"{v:.10g}"
    return str(v)


def read_tsv(path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([_g(r.get(c)) for c in cols])
    tmp.replace(path)


def _f(v) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


# ---------------------------------------------------------------------------- tasks
def cmd_tasks(a):
    rows = []
    for r in read_tsv(a.sparse):
        t = r["track"]
        rows.append({"set": "sparse", "track": t, "cell": r["cell"], "assay": r["assay_name"],
                     "assay_class": r["assay_class"], "in_eic": "val",
                     "raw": f"{ENTRY['sparse']}/raw/{t}/{t}.npy",
                     "counts": f"{COUNTS['sparse']}/{t}.h5", "cov": f"{ENTRY['sparse']}/covariates.tsv",
                     "truth": TRUTH["sparse"], "norm_truth": "",
                     "qref": f"{PAVG}/{r['assay_name']}/qref.npy"})
    for r in read_tsv(a.fold):
        if r["scored"] != "1":
            continue
        t = r["track"]
        rows.append({"set": "pefold", "track": t, "cell": r["cell"], "assay": r["assay"],
                     "assay_class": r["assay_class"], "in_eic": r["in_eic_v132"],
                     "raw": f"{ENTRY['pefold']}/raw/{t}/{t}.npy",
                     "counts": f"{COUNTS['pefold']}/{t}.h5", "cov": f"{ENTRY['pefold']}/covariates.tsv",
                     "truth": TRUTH["pefold"], "norm_truth": NORM_TRUTH_PEFOLD,
                     "qref": f"{PAVG}/{r['assay']}/qref.npy"})
    write_tsv(a.out, TASK_COLS, rows)
    log(f"{a.out}: {len(rows)} tasks")
    return 0


# ---------------------------------------------------------------------------- maps
def recal(x, name) -> np.ndarray:
    """A candidate peak-height map of RECAL_GRID applied to the scorer bins x (>= 0)."""
    kind, p = name.split("_", 1)
    p = float(p)
    if kind == "pow":
        return np.power(np.maximum(x, 0.0), p)
    if kind == "clip":
        return np.minimum(x, np.percentile(x, p))
    raise ValueError(name)


def measures(x, y, top) -> dict:
    d = y - x
    ty = float(np.mean(y[top]))
    return {"gwcorr": C.pearson(x, y), "mse": float(np.dot(d, d) / d.shape[0]),
            "top1_ratio": float(np.mean(x[top])) / ty if ty != 0 else float("nan")}


def top1(y) -> np.ndarray:
    from tools.t406.anatomy import top_idx
    return top_idx(np.asarray(y), frac=0.01)


# ---------------------------------------------------------------------------- job
def scaled_tracks(task, grid) -> tuple[dict, float]:
    """{scale_k: {chrom: float32 raw-grid track}} and the max abs difference of the k = 1
    recomputation against the stored raw track (the frozen convert of conversion.py)."""
    from tools.t406 import conversion as CV
    SE, sfc = CV.frozen()
    row = SE.read_cov(task["cov"], task["track"])
    route = row["route"]
    label = SE._control(row["control"], "chr21")[1] if route == "chip" else None
    cov = CV.covariates(row, label)
    log(f"{task['track']} route {route} control {label} covariates {cov}")
    out = {f"scale_{k:g}": {} for k in SCALES}
    rec = 0.0
    raw = C.load_signal(task["raw"])
    for c in C.CHROMS23:
        mu = C.load_counts(task["counts"], "mu", chroms=[c])[c] + EPS
        ctl = SE._control(row["control"], c)[0] if route == "chip" else None
        ent = CV.on_grid(CV.convert(mu, ctl, cov, route, sfc, SE.ROUTE_CLASS), grid[c])
        rec = max(rec, float(np.max(np.abs(ent.astype(np.float64) - raw[c]))))
        for k in SCALES:
            out[f"scale_{k:g}"][c] = CV.on_grid(CV.convert(mu * k, ctl, cov, route, sfc,
                                                           SE.ROUTE_CLASS), grid[c])
    return out, rec


def cmd_job(a):
    from tools.t406.pe_truth import qnorm
    tasks = read_tsv(a.tasks)
    i = a.task if a.task is not None else int(__import__("os").environ["SLURM_ARRAY_TASK_ID"])
    t = tasks[i]
    tr, out = t["track"], Path(a.out)
    dst = out / f"{t['set']}_{tr}.tsv"
    if dst.is_file():
        log(f"skip: {dst} exists")
        return 0
    t0 = time.time()
    bl = C.blacklist()
    raw = C.load_signal(t["raw"])
    grid = {c: raw[c].shape[0] for c in C.CHROMS23}
    truth = C.load_truth(t["truth"], tr)
    x, y = C.scorer_bins(raw, truth, bl=bl)
    del raw
    top = top1(y)
    meta = {k: t[k] for k in ("set", "track", "cell", "assay", "assay_class", "in_eic")}
    rows = []

    def add(variant, kind, xv, yv, tp):
        m = measures(xv, yv, tp)
        rows.append({**meta, "variant": variant, "truth_kind": kind, "n_bins": int(xv.shape[0]), **m})
        log(f"{tr} {kind:10s} {variant:10s} gwcorr {m['gwcorr']:.6f} mse {m['mse']:.4f} "
            f"top1_ratio {m['top1_ratio']:.4f}")

    add("base", "official", x, y, top)
    for v in RECAL_GRID:
        add(v, "official", recal(x, v), y, top)
    qref = np.load(t["qref"])
    xq = qnorm(x, qref)
    add("qn", "official", xq, y, top)
    # normalized-truth analog
    if t["norm_truth"]:
        _, yn = C.scorer_bins({c: np.zeros(grid[c], np.float32) for c in C.CHROMS23},
                              C.load_truth(t["norm_truth"], tr), bl=bl)
        if yn.shape[0] != y.shape[0]:
            raise SystemExit(f"{tr}: normalized truth {yn.shape[0]} vs official {y.shape[0]} bins")
    else:
        yn = qnorm(y, qref)
    topn = top1(yn)
    add("base", "normalized", x, yn, topn)
    add("qn", "normalized", xq, yn, topn)
    del xq, yn, topn
    sc, rec = scaled_tracks(t, grid)
    for v, d in sc.items():
        xs, _ = C.scorer_bins(d, truth, bl=bl)
        add(v, "official", xs, y, top)
        del xs
    write_tsv(out / f"{t['set']}_{tr}.check.tsv", CHECK_COLS,
              [{"set": t["set"], "track": tr, "n_bins": int(y.shape[0]), "recompute_max_abs": rec,
                "seconds": time.time() - t0}])
    write_tsv(dst, ROW_COLS, rows)
    log(f"{tr} done in {time.time() - t0:.0f}s; k=1 recompute vs stored raw max abs {rec:.3g}")
    return 0


# ---------------------------------------------------------------------------- arms
def _key(r):
    return (r["set"], r["track"])


def index(rows) -> dict:
    """{(set, track): {(variant, truth_kind): row}}."""
    out = {}
    for r in rows:
        out.setdefault(_key(r), {})[(r["variant"], r["truth_kind"])] = r
    return out


def scale_variant(cls) -> str:
    k = SCALE_K.get(cls)
    return "base" if k is None else f"scale_{k:g}"


def select_recal(fit: list[dict], idx: dict) -> str:
    """The RECAL_GRID map with the largest median gwcorr gain over the fit targets; 'base' when
    none has a median gain above 0 or there is no fit target."""
    if not fit:
        return "base"
    best, best_gain = "base", 0.0
    for v in RECAL_GRID:
        d = [_f(idx[_key(r)][(v, "official")]["gwcorr"])
             - _f(idx[_key(r)][("base", "official")]["gwcorr"]) for r in fit]
        g = float(statistics.median(d))
        if g > best_gain:
            best, best_gain = v, g
    return best


def recal_fit_set(rows_base, target) -> list[dict]:
    """Training tracks of the PE fold, same class, the target itself left out."""
    return [r for r in rows_base if r["set"] == "pefold" and r["in_eic"] == "train"
            and r["assay_class"] == target["assay_class"] and _key(r) != _key(target)]


def arm_rows(rows) -> tuple[dict, list[dict]]:
    """{arm: (candidate rows, reference rows)} with truth_kind set, and the recal selections."""
    idx = index(rows)
    base = [r for r in rows if r["variant"] == "base" and r["truth_kind"] == "official"]
    out = {a: ([], []) for a in ARMS}
    sel = []
    for b in sorted(base, key=_key):
        k = _key(b)
        v1 = scale_variant(b["assay_class"])
        out["scale"][0].append(idx[k][(v1, "official")])
        out["scale"][1].append(b)
        out["qn"][0].append(idx[k][("qn", "normalized")])
        out["qn"][1].append(idx[k][("base", "normalized")])
        fit = recal_fit_set(base, b)
        v3 = select_recal(fit, idx)
        sel.append({"set": b["set"], "track": b["track"], "assay_class": b["assay_class"],
                    "n_fit": len(fit), "selected": v3,
                    "fit_tracks": ",".join(r["track"] for r in fit)})
        out["recal"][0].append(idx[k][(v3, "official")])
        out["recal"][1].append(b)
    return out, sel


def verdict(eff) -> dict:
    """The gate on the all-target gwcorr effects of one arm."""
    g = {e["set"]: e for e in eff if e["group_kind"] == "all" and e["measure"] == "gwcorr"}
    sp = g.get("sparse")
    pe = g.get("pefold")
    s_ok = sp is not None and _f(sp["boot_lo"]) > 0
    p_ok = pe is not None and _f(pe["boot_lo"]) >= GATE_PE_LO
    word = {2: "pass", 1: "partial", 0: "fail"}[int(s_ok) + int(p_ok)]
    return {"sparse_ok": s_ok, "pefold_ok": p_ok, "verdict": word}


def effects(cand, ref, members):
    from tools.t406 import pefold_score as S
    tk = cand[0]["truth_kind"] if cand else "official"
    c = [dict(r, truth_kind=tk) for r in cand]
    r = [dict(x, truth_kind=tk) for x in ref]
    return S.effects(c, r, members, measures=MEASURES, truth_kind=tk)


# ---------------------------------------------------------------------------- collect
EFF_COLS = ("arm", "set", "group_kind", "group", "n", "measure", "median_delta", "boot_lo",
            "boot_hi", "reads_as")
VAR_EFF_COLS = ("variant", "truth_kind") + EFF_COLS[1:]
PER_TARGET_COLS = ("arm", "set", "track", "assay", "assay_class", "candidate", "truth_kind",
                   "gwcorr_base", "gwcorr_cand", "delta_gwcorr", "mse_base", "mse_cand",
                   "top1_ratio_base", "top1_ratio_cand")
VERDICT_COLS = ("arm", "sparse_median", "sparse_lo", "sparse_hi", "sparse_n", "pefold_median",
                "pefold_lo", "pefold_hi", "pefold_n", "sparse_ok", "pefold_ok", "verdict")
BASE_COLS = ("set", "n", "median_gwcorr", "reference_median", "max_abs_diff_vs_reference",
             "reference", "max_recompute_abs")


def baseline_check(rows, checks, fair, proxy) -> list[dict]:
    """Our base gwcorr against the fair board (sparse) and the PF2 rows (PE fold)."""
    out = []
    refs = {"sparse": ({r["track"]: _f(r["gwcorr_fair"]) for r in fair},
                       "fair/fair_val_per_target.tsv gwcorr_fair"),
            "pefold": ({r["track"]: _f(r["gwcorr"]) for r in proxy
                        if r["truth_kind"] == "official"},
                       "pefold_run/proxy_per_target.tsv gwcorr (official)")}
    for s, (ref, name) in refs.items():
        b = {r["track"]: _f(r["gwcorr"]) for r in rows if r["set"] == s and r["variant"] == "base"
             and r["truth_kind"] == "official"}
        common = sorted(set(b) & set(ref))
        rc = [_f(c["recompute_max_abs"]) for c in checks if c["set"] == s]
        out.append({"set": s, "n": len(b),
                    "median_gwcorr": float(np.median(list(b.values()))) if b else float("nan"),
                    "reference_median": float(np.median([ref[t] for t in common])) if common
                    else float("nan"),
                    "max_abs_diff_vs_reference": max((abs(b[t] - ref[t]) for t in common),
                                                     default=float("nan")),
                    "reference": name, "max_recompute_abs": max(rc) if rc else float("nan")})
    return out


def cmd_collect(a):
    rows = read_tsv(a.rows)
    checks = read_tsv(a.checks)
    members = {r["track"]: r for r in rows}
    out = Path(a.out)
    arms, sel = arm_rows(rows)
    eff_all, ver, per = [], [], []
    for arm in ARMS:
        cand, ref = arms[arm]
        eff = effects(cand, ref, members)
        eff_all += [dict(e, arm=arm) for e in eff]
        v = verdict(eff)
        g = {e["set"]: e for e in eff if e["group_kind"] == "all" and e["measure"] == "gwcorr"}
        ver.append({"arm": arm, **{f"{s}_{k}": g.get(s, {}).get(kk) for s in ("sparse", "pefold")
                                   for k, kk in (("median", "median_delta"), ("lo", "boot_lo"),
                                                 ("hi", "boot_hi"), ("n", "n"))},
                    "sparse_ok": "yes" if v["sparse_ok"] else "no",
                    "pefold_ok": "yes" if v["pefold_ok"] else "no", "verdict": v["verdict"]})
        for c, r in zip(cand, ref):
            per.append({"arm": arm, "set": r["set"], "track": r["track"], "assay": r["assay"],
                        "assay_class": r["assay_class"], "candidate": c["variant"],
                        "truth_kind": r["truth_kind"], "gwcorr_base": r["gwcorr"],
                        "gwcorr_cand": c["gwcorr"],
                        "delta_gwcorr": _f(c["gwcorr"]) - _f(r["gwcorr"]),
                        "mse_base": r["mse"], "mse_cand": c["mse"],
                        "top1_ratio_base": r["top1_ratio"], "top1_ratio_cand": c["top1_ratio"]})
    # every single variant against base, report only (arm 1 alternatives, arm 3 grid, qn on both)
    idx = index(rows)
    var_eff = []
    for kind, vs in (("official", VARIANTS_OFFICIAL[1:]), ("normalized", VARIANTS_NORMALIZED[1:])):
        for v in vs:
            cand = [d[(v, kind)] for d in idx.values() if (v, kind) in d]
            ref = [idx[_key(c)][("base", kind)] for c in cand]
            var_eff += [dict(e, variant=v, truth_kind=kind) for e in effects(cand, ref, members)
                        if e["group_kind"] in ("all", "assay_class") and e["measure"] == "gwcorr"]
    base = baseline_check(rows, checks, read_tsv(a.fair_table), read_tsv(a.proxy_table))
    write_tsv(out / "arm_effects.tsv", EFF_COLS, eff_all)
    write_tsv(out / "arm_per_target.tsv", PER_TARGET_COLS, per)
    write_tsv(out / "arm_verdicts.tsv", VERDICT_COLS, ver)
    write_tsv(out / "recal_selection.tsv", ("set", "track", "assay_class", "n_fit", "selected",
                                            "fit_tracks"), sel)
    write_tsv(out / "variant_effects.tsv", VAR_EFF_COLS, var_eff)
    write_tsv(out / "baseline_check.tsv", BASE_COLS, base)
    log("verdicts: " + ", ".join(f"{v['arm']} {v['verdict']}" for v in ver))
    return 0


# ---------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("tasks")
    for k in ("sparse", "fold", "out"):
        p.add_argument(f"--{k}", required=True)
    p.set_defaults(fn=cmd_tasks)
    p = sp.add_parser("job")
    p.add_argument("--tasks", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--task", type=int, default=None)
    p.set_defaults(fn=cmd_job)
    p = sp.add_parser("collect")
    for k in ("rows", "checks", "fair-table", "proxy-table", "out"):
        p.add_argument(f"--{k}", required=True)
    p.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
