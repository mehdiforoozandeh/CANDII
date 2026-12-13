"""Realism QC of a synthetic tables dir against real training tracks of the same assays
(`cruxvault/INSTRUCTIONS/synthetic_data/QUALITY.md`, checks 1 to 4). CPU only; runs before
every GPU training.

    python tools/t412/realism.py --real <tables dir> --synthetic <tables dir> \
        --features <covstudy features h5> --exclude tools/t412/pefold_exclude.txt --out <dir> \
        [--chroms chr21] [--max-real 12] [--max-syn 24] [--workers N] [--seed 0]

Writes `<out>/realism.json` and `<out>/REALISM.md` (rows `| assay | check | status | value |
real range |`).

Reference tracks (real): base rows (`arm_knob` empty) of `in_eic = train` experiments, every
fold experiment removed (same rule as `t412.covfx.common.load_rows`), one row per (cell, assay)
(pooled before replicate units, uniform before native layer), at most `--max-real` per assay
(seeded sample). Synthetic tracks: base rows of the synthetic table, at most `--max-syn` per
assay. All statistics use the valid bins of `--chroms` only; CPM = counts x 1e6 / sum over valid
bins; 1 kb = sums of 40 bins that are all valid.

Checks per assay (`value` = synthetic statistic, `lo`/`hi` = real reference range):
  1  ks_cpm_25bp, ks_cpm_1kb: median KS distance over (synthetic, real) track pairs; range =
     10th to 90th percentile of the real-vs-real KS distances (pairs of different cells);
     pass if value <= hi. Pairs from one cell are skipped. real_track_copies counts
     (synthetic, sampled real) pairs with byte-identical counts: such pairs are skipped, and any
     copy makes the assay warn ("real track in synthetic set").
     Reported only: zero_frac, q50/q90/q99/q999 of the 25 bp CPM.
  2  acf_<lag> (autocorrelation of log1p CPM at 25 bp, 100 bp, 1 kb, 10 kb, 100 kb),
     top1_share (fraction of counts in the top 1 % of bins), gc_slope (least-squares slope of
     log(mean CPM per GC decile / mean CPM) against the decile median GC), map_slope (the same
     over the 9 map strata against the stratum index): median over synthetic tracks; range =
     10th to 90th percentile over real tracks; pass if inside.
  3  pearson_log1p_cpm_1kb: median Pearson over (synthetic, real) pairs; range as in check 1;
     pass if inside. Above the range: too close to the Average. Below: signal destroyed.
  4  contrasts, per assay class: for pairs (from, to) of one library that differ in one
     covariate, map = mean over map strata 1-7 of the change of (log stratum mean - log stratum 0
     mean; strata 1-8), sharp = log(top-1 % share to / from). Real pairs: knob views of training
     experiments and their parents (`crop` -> readlen, `se` -> runtype, else `<knob><value>`).
     Synthetic pairs: the same knob views, plus two views of one (cell, assay) that differ only in
     read length (readlen, from the longer) or only in run type (runtype, from paired-end).
     readlen map contrasts are scaled to a 76 -> 36 bp step: x (1/36 - 1/76) / (1/L_to -
     1/L_from). Range = 10th to 90th percentile over real pairs (>= 3 needed, else `n/a`); pass
     if the synthetic median is inside. Only keys that have real pairs in the class are shown.
A value is `nan` (status warn) when the statistic is undefined, e.g. for a constant track.
Gate: `pass` when every high-weight assay (>= 10 training cells in the real table) has
synthetic tracks and passes checks 1-3; a high-weight assay with no synthetic track is a warn. The EIC blind assays are not known to this tool.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import multiprocessing as mp
import os
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from t412.covfx import common as CM  # noqa: E402

BLOCK = 40                                   # 1 kb in 25 bp bins
ACF_LAGS = {"25bp": 1, "100bp": 4, "1kb": 40, "10kb": 400, "100kb": 4000}
QUANTS = {"q50_cpm": 0.5, "q90_cpm": 0.9, "q99_cpm": 0.99, "q999_cpm": 0.999}
CONTRAST_STRATA = range(1, CM.N_MAP)       # every map stratum against stratum 0
HIGH_WEIGHT_CELLS = 10
MIN_REAL = 3
CHECK1 = ("ks_cpm_25bp", "ks_cpm_1kb")
CHECK2 = tuple(f"acf_{k}" for k in ACF_LAGS) + ("top1_share", "gc_slope", "map_slope")
CHECK3 = ("pearson_log1p_cpm_1kb",)
REPORT = ("zero_frac",) + tuple(QUANTS)
LEAK = "real_track_copies"                   # synthetic tracks byte-identical to a real one
CHECK_NO = {LEAK: 1, **{c: 1 for c in CHECK1 + REPORT}, **{c: 2 for c in CHECK2},
            **{c: 3 for c in CHECK3}}

_F: dict = {}                                # features of the chosen chromosomes (fork-shared)


# ----------------------------------------------------------------------------- rows

def read_tsv(path) -> list:
    with open(path, newline="", encoding="utf-8") as fh:
        return [dict(r) for r in csv.DictReader(fh, delimiter="\t")]


def excluded(r: dict, xids: set) -> bool:
    """The rule of common.load_rows: experiment, measurement id, parent or subset source."""
    keys = (r.get("experiment"), r.get("measurement_id"), r.get("parent_measurement_id"),
            r.get("reads_subset_of"))
    return any((v or "").split(".", 1)[0] in xids for v in keys)


def counts_path(r: dict, tables: Path) -> str:
    """The row's counts h5; falls back to ROOT/measurements/<mid>/counts.h5 (ROOT = the tables
    dir's grandparent), as synth_gate.py does for a set written with another cluster's paths."""
    p = CM._strip(r.get("counts_path") or "")
    if p and os.path.exists(p):
        return p
    alt = tables.parent.parent / "measurements" / r["measurement_id"] / "counts.h5"
    if alt.exists():
        return str(alt)
    raise FileNotFoundError(f"{r['measurement_id']}: no counts file ({p or 'empty'}, {alt})")


def _is_base(r: dict) -> bool:
    return not (r.get("arm_knob") or "").strip()


def _rank(r: dict) -> tuple:
    return (r.get("unit") != "pooled", r.get("layer") != "uniform", r["measurement_id"])


def _sample(rows: list, k: int, rng) -> list:
    rows = sorted(rows, key=lambda r: r["measurement_id"])
    if len(rows) <= k:
        return rows
    return [rows[i] for i in sorted(rng.choice(len(rows), size=k, replace=False).tolist())]


def real_tracks(rows: list, max_real: int, rng) -> tuple:
    """(assay -> sampled rows, assay -> number of distinct training cells)."""
    best: dict = {}
    for r in rows:
        if not _is_base(r) or r.get("in_eic") != "train":
            continue
        k = (r.get("cell", ""), r["assay"])
        if k not in best or _rank(r) < _rank(best[k]):
            best[k] = r
    by = defaultdict(list)
    for r in best.values():
        by[r["assay"]].append(r)
    cells = {a: len({r.get("cell", "") for r in v}) for a, v in by.items()}
    return {a: _sample(v, max_real, rng) for a, v in sorted(by.items())}, cells


def _view(r: dict) -> int:
    m = re.search(r"V(\d+)$", r.get("experiment", ""))
    return int(m.group(1)) if m else 0


def contrast_key(frm: dict, to: dict) -> tuple:
    """(key, factor) of a pair from -> to of one library, or (None, 0.0)."""
    knob, val = (to.get("arm_knob") or "").strip(), (to.get("arm_value") or "").strip()
    try:
        lf = int(float(frm.get("read_length") or 0))
        lt = int(float(val)) if knob == "crop" else int(float(to.get("read_length") or 0))
    except ValueError:
        lf = lt = 0
    if knob == "se":
        return "runtype", 1.0
    if knob and knob != "crop":
        return f"{knob}{val}", 1.0
    same_rt = frm.get("run_type") == to.get("run_type")
    if (knob == "crop" or same_rt) and 0 < lt < lf:
        return "readlen", (1 / 36 - 1 / 76) / (1 / lt - 1 / lf)
    if not knob and lf == lt and not same_rt and frm.get("run_type") == "paired-ended":
        return "runtype", 1.0
    return None, 0.0


def knob_pairs(rows: list) -> list:
    """(class, key, factor, from_row, to_row) for knob views of training experiments whose
    parent row is present."""
    by = {r["measurement_id"]: r for r in rows}
    out = []
    for r in rows:
        if _is_base(r) or r.get("in_eic") != "train":
            continue
        p = by.get(r.get("parent_measurement_id"))
        if p is None:
            continue
        key, f = contrast_key(p, r)
        if key:
            out.append((r.get("assay_class", ""), key, f, p, r))
    return out


def syn_pairs(rows: list) -> list:
    """Synthetic knob views (any split) and setup contrasts between base views of one track."""
    out = knob_pairs([dict(r, in_eic="train") for r in rows])
    views = defaultdict(list)
    for r in rows:
        if _is_base(r):
            views[(r.get("cell", ""), r["assay"])].append(r)
    for k in sorted(views):
        v = sorted(views[k], key=_view)
        for i in range(len(v)):
            for j in range(len(v)):
                if i != j:
                    key, f = contrast_key(v[i], v[j])
                    if key in ("readlen", "runtype"):
                        out.append((v[j].get("assay_class", ""), key, f, v[i], v[j]))
    return out


def _cap(pairs: list, k: int, rng) -> list:
    g = defaultdict(list)
    for p in pairs:
        g[(p[0], p[1])].append(p)
    out = []
    for key in sorted(g):
        lst = sorted(g[key], key=lambda p: (p[3]["measurement_id"], p[4]["measurement_id"]))
        if len(lst) > k:
            lst = [lst[i] for i in sorted(rng.choice(len(lst), size=k, replace=False).tolist())]
        out += lst
    return out


# ----------------------------------------------------------------------------- per track

def load_features(features, chroms) -> dict:
    vs, gcs, ms, lens = [], [], [], []
    for c in chroms:
        valid, gc, mapcls = CM._feat(str(features), c)
        vs.append(valid)
        gcs.append(gc)
        ms.append(mapcls)
        lens.append(valid.shape[0])
    valid, gc, mapcls = np.concatenate(vs), np.concatenate(gcs), np.concatenate(ms)
    cuts = np.quantile(gc[valid], np.arange(1, CM.N_GC) / CM.N_GC)
    gcbin = np.searchsorted(cuts, gc, side="right").astype(np.int64)
    cent = np.array([float(np.median(gc[valid & (gcbin == b)])) if (valid & (gcbin == b)).any()
                     else np.nan for b in range(CM.N_GC)])
    return {"chroms": tuple(chroms), "lens": lens, "valid": valid, "gcbin": gcbin,
            "gc_cent": cent, "mapcls": mapcls.astype(np.int64)}


def load_counts(path: str, F: dict) -> np.ndarray:
    """float64 counts of the chosen chromosomes, cut to the features length; a shorter track
    raises."""
    parts = []
    with h5py.File(path, "r") as f:
        for c, n in zip(F["chroms"], F["lens"]):
            if c not in f:
                raise KeyError(f"{path}: no {c}")
            v = f[c][:n]
            if v.shape[0] < n:
                raise ValueError(f"{path}: {c} has {v.shape[0]} bins, features have {n}")
            parts.append(v.astype(np.float64))
    return np.concatenate(parts)


def _ecdf(a: np.ndarray) -> tuple:
    u, c = np.unique(a, return_counts=True)
    return u, np.cumsum(c) / max(a.size, 1)


def ks_ecdf(ea: tuple, eb: tuple) -> float:
    """KS distance between two compressed ECDFs (unique values, cumulative fractions)."""
    grid = np.union1d(ea[0], eb[0])
    if grid.size == 0:
        return float("nan")
    out = []
    for u, cdf in (ea, eb):
        i = np.searchsorted(u, grid, side="right") - 1
        out.append(np.where(i >= 0, cdf[np.maximum(i, 0)], 0.0))
    return float(np.max(np.abs(out[0] - out[1])))


def _acf(y: np.ndarray, v: np.ndarray, lag: int) -> float:
    if lag >= y.size:
        return float("nan")
    w = v[:-lag] & v[lag:]
    a, b = y[:-lag][w], y[lag:][w]
    if a.size < 2:
        return float("nan")
    return CM._pearson(a, b)


def _curve(c25: np.ndarray, cls: np.ndarray, n: int) -> np.ndarray:
    """log(mean CPM per class / mean CPM); NaN for an empty class or a zero mean."""
    cnt = np.bincount(cls, minlength=n)[:n]
    sm = np.bincount(cls, weights=c25, minlength=n)[:n]
    m = sm / np.maximum(cnt, 1)
    tot = float(c25.mean()) if c25.size else 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((cnt > 0) & (m > 0) & (tot > 0), np.log(m / tot), np.nan)


def _slope(y: np.ndarray, x: np.ndarray) -> float:
    ok = np.isfinite(y) & np.isfinite(x)
    if ok.sum() < 2 or np.ptp(x[ok]) == 0:
        return float("nan")
    return float(np.polyfit(x[ok], y[ok], 1)[0])


def track_stats(x: np.ndarray, F: dict) -> dict:
    v = F["valid"]
    tot = float(x[v].sum())
    full = np.zeros_like(x)
    if tot > 0:
        full[v] = x[v] * (1e6 / tot)
    c25 = full[v]
    b = CM._blocks(full, v, BLOCK)
    y = np.log1p(full)
    gcc = _curve(c25, F["gcbin"][v], CM.N_GC)
    mc = _curve(c25, F["mapcls"][v], CM.N_MAP)
    s = {"sha1": hashlib.sha1(np.ascontiguousarray(x).tobytes()).hexdigest(),
         "ecdf25": _ecdf(c25), "ecdf1k": _ecdf(b), "l1k": np.log1p(b),
         "zero_frac": float(np.mean(c25 == 0)) if c25.size else float("nan"),
         "top1_share": CM._top1_share(x[v]) if tot > 0 else float("nan"),
         "map_curve": mc, "gc_slope": _slope(gcc, F["gc_cent"]),
         "map_slope": _slope(mc, np.arange(CM.N_MAP, dtype=float))}
    for k, q in QUANTS.items():
        s[k] = float(np.quantile(c25, q)) if c25.size else float("nan")
    for k, lag in ACF_LAGS.items():
        s[f"acf_{k}"] = _acf(y, v, lag)
    return s


def _work(task):
    key, path = task
    return key, track_stats(load_counts(path, _F), _F)


# ----------------------------------------------------------------------------- comparison

def _pct(vals, q) -> float:
    a = np.asarray([x for x in vals if np.isfinite(x)], float)
    return float(np.percentile(a, q)) if a.size else float("nan")


def _med(vals) -> float:
    """Median; NaN if empty or if any value is NaN (an undefined statistic is not dropped)."""
    a = np.asarray(vals, float)
    return float(np.median(a)) if a.size and np.isfinite(a).all() else float("nan")


def cell(value, lo, hi, kind, n_ref) -> dict:
    """kind: "upper" (pass if value <= hi), "range" (lo <= value <= hi) or "report"."""
    e = {"value": value, "lo": lo, "hi": hi, "status": "report", "note": "", "n_ref": n_ref}
    if kind == "report":
        return e
    if n_ref < MIN_REAL or not (np.isfinite(lo) and np.isfinite(hi)):
        e.update(status="n/a", note="real range undefined")
    elif not np.isfinite(value):
        e.update(status="warn", note="undefined")
    elif value > hi:
        e.update(status="warn", note="above range")
    elif kind == "range" and value < lo:
        e.update(status="warn", note="below range")
    else:
        e["status"] = "pass"
    return e


def compare_assay(R: list, S: list) -> dict:
    """R, S: lists of (row, stats) of real and synthetic tracks of one assay. Checks 1-3 and
    the reported CDF quantiles; result[check] = {value, lo, hi, status, note, n_ref, check}."""
    pk = {"ks_cpm_25bp": lambda a, b: ks_ecdf(a["ecdf25"], b["ecdf25"]),
          "ks_cpm_1kb": lambda a, b: ks_ecdf(a["ecdf1k"], b["ecdf1k"]),
          "pearson_log1p_cpm_1kb": lambda a, b: CM._pearson(a["l1k"], b["l1k"])}
    rr = {k: [] for k in pk}
    for i in range(len(R)):
        for j in range(i + 1, len(R)):
            if R[i][0].get("cell") == R[j][0].get("cell"):
                continue
            for k, fn in pk.items():
                rr[k].append(fn(R[i][1], R[j][1]))
    sr = {k: [] for k in pk}
    leaks = 0
    for rs, ss in S:
        for rx, sx in R:
            if ss["sha1"] == sx["sha1"]:
                leaks += 1                     # a real track in the synthetic set
                continue
            if rs.get("cell") == rx.get("cell"):
                continue
            for k, fn in pk.items():
                sr[k].append(fn(ss, sx))
    out = {}
    for k in CHECK1:
        out[k] = cell(_med(sr[k]), _pct(rr[k], 10), _pct(rr[k], 90), "upper", len(rr[k]))
    for k in CHECK2 + REPORT:
        rv = [s[k] for _, s in R]
        out[k] = cell(_med([s[k] for _, s in S]), _pct(rv, 10), _pct(rv, 90),
                      "report" if k in REPORT else "range", len(R))
    k = CHECK3[0]
    e = cell(_med(sr[k]), _pct(rr[k], 10), _pct(rr[k], 90), "range", len(rr[k]))
    if e["note"] == "above range":
        e["note"] = "above range: too close to the Average"
    elif e["note"] == "below range":
        e["note"] = "below range: signal destroyed"
    out[k] = e
    e = cell(float(leaks), 0.0, 0.0, "upper", MIN_REAL)
    e["note"] = "real track in synthetic set" if leaks else ""
    out[LEAK] = e
    for k, e in out.items():
        e["check"] = CHECK_NO[k]
    return out


def contrast_values(pairs: list, stats: dict, tag: str) -> dict:
    """(class, key) -> {"map": [...], "sharp": [...]}, one value per pair."""
    out = defaultdict(lambda: {"map": [], "sharp": []})
    for cls, key, f, a, b in pairs:
        sa, sb = stats[tag + a["measurement_id"]], stats[tag + b["measurement_id"]]
        ma, mb = sa["map_curve"], sb["map_curve"]
        d = [(mb[s] - mb[0]) - (ma[s] - ma[0]) for s in CONTRAST_STRATA]
        d = [x for x in d if np.isfinite(x)]
        out[(cls, key)]["map"].append(f * float(np.mean(d)) if d else float("nan"))
        ta, tb = sa["top1_share"], sb["top1_share"]
        out[(cls, key)]["sharp"].append(math.log(tb / ta) if ta > 0 and tb > 0 else float("nan"))
    return out


def compare_contrasts(real: dict, syn: dict) -> dict:
    out = defaultdict(dict)
    for cls, key in sorted(syn):
        rv = real.get((cls, key), {"map": [], "sharp": []})
        for m in ("map", "sharp"):
            sv = [x for x in syn[(cls, key)][m] if np.isfinite(x)]
            r = [x for x in rv[m] if np.isfinite(x)]
            e = cell(float(np.median(sv)) if sv else float("nan"), _pct(r, 10), _pct(r, 90),
                     "range", len(r))
            e.update(check=4, n_syn=len(syn[(cls, key)][m]))
            out[cls][f"contrast_{key}_{m}"] = e
    return dict(out)


# ----------------------------------------------------------------------------- run

def run(real_dir, syn_dir, features, exclude, out, chroms=("chr21",), max_real=12,
        max_syn=24, workers=1, seed=0) -> dict:
    """result["assays"][assay][check] = {"value", "lo", "hi", "status", ...}; also writes
    `out/realism.json` and `out/REALISM.md`."""
    global _F
    t0 = time.time()
    real_dir, syn_dir, out = Path(real_dir), Path(syn_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    chroms = tuple(chroms)
    xids = CM._exclude_ids(str(exclude))
    rng = np.random.default_rng(seed)
    rrows = [r for r in read_tsv(real_dir / "measurements.tsv") if not excluded(r, xids)]
    srows = [r for r in read_tsv(syn_dir / "measurements.tsv") if not excluded(r, xids)]
    real_by, n_cells = real_tracks(rrows, max_real, rng)
    sb = defaultdict(list)
    for r in srows:
        if _is_base(r):
            sb[r["assay"]].append(r)
    syn_by = {a: _sample(v, max_syn, rng) for a, v in sorted(sb.items())}
    rpairs = _cap(knob_pairs(rrows), max_real, rng)
    have = {(p[0], p[1]) for p in rpairs}
    spairs = _cap([p for p in syn_pairs(srows) if (p[0], p[1]) in have], max_syn, rng)

    tasks = {}
    for tag, root, rows in (("R", real_dir, [r for v in real_by.values() for r in v]
                             + [r for p in rpairs for r in p[3:]]),
                            ("S", syn_dir, [r for v in syn_by.values() for r in v]
                             + [r for p in spairs for r in p[3:]])):
        for r in rows:
            tasks[tag + r["measurement_id"]] = counts_path(r, root)
    _F = load_features(features, chroms)
    items = sorted(tasks.items())
    if workers > 1:
        with mp.get_context("fork").Pool(workers) as pool:
            stats = dict(pool.map(_work, items, chunksize=1))
    else:
        stats = dict(map(_work, items))

    assays, meta = {}, {}
    for a in sorted(syn_by):
        R = [(r, stats["R" + r["measurement_id"]]) for r in real_by.get(a, [])]
        S = [(r, stats["S" + r["measurement_id"]]) for r in syn_by[a]]
        assays[a] = compare_assay(R, S)
        meta[a] = {"n_real": len(R), "n_syn": len(S), "n_real_cells_train": n_cells.get(a, 0),
                   "high_weight": n_cells.get(a, 0) >= HIGH_WEIGHT_CELLS,
                   "real_ids": [r["measurement_id"] for r, _ in R],
                   "pass_1_3": all(e["status"] == "pass" for e in assays[a].values()
                                   if e["status"] != "report")}
    contrasts = compare_contrasts(contrast_values(rpairs, stats, "R"),
                                  contrast_values(spairs, stats, "S"))
    hw = sorted(a for a, n in n_cells.items() if n >= HIGH_WEIGHT_CELLS)
    hw_missing = [a for a in hw if a not in assays]
    res = {"real": str(real_dir), "synthetic": str(syn_dir), "features": str(features),
           "exclude": str(exclude), "n_excluded_experiments": len(xids), "chroms": list(chroms),
           "max_real": max_real, "max_syn": max_syn, "seed": seed, "workers": workers,
           "n_tracks_loaded": len(tasks), "assays": assays, "contrasts": contrasts,
           "meta": meta,
           "summary": {"assays_pass_1_3": [a for a in assays if meta[a]["pass_1_3"]],
                       "assays_warn_1_3": [a for a in assays if not meta[a]["pass_1_3"]],
                       "high_weight": hw, "high_weight_missing": hw_missing,
                       "gate": "pass" if all(a in assays and meta[a]["pass_1_3"] for a in hw)
                       else "warn"},
           "seconds": round(time.time() - t0, 1)}
    (out / "realism.json").write_text(json.dumps(_clean(res), indent=1), encoding="utf-8")
    (out / "REALISM.md").write_text(markdown(res), encoding="utf-8")
    return res


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def _f(x) -> str:
    return "nan" if x is None or not np.isfinite(x) else f"{x:.4g}"


def _row(name, check, e) -> str:
    rng = f"<= {_f(e['hi'])}" if check in CHECK1 else f"[{_f(e['lo'])}, {_f(e['hi'])}]"
    val = _f(e["value"]) + (f" ({e['note']})" if e.get("note") else "")
    return f"| {name} | {check} | {e['status']} | {val} | {rng} |"


def markdown(res: dict) -> str:
    s = res["summary"]
    L = ["# Realism checks", "",
         f"Synthetic `{res['synthetic']}` against real `{res['real']}` (fold of "
         f"{res['n_excluded_experiments']} experiments excluded), chromosomes "
         f"{', '.join(res['chroms'])}, at most {res['max_real']} real and {res['max_syn']} "
         f"synthetic tracks per assay, {res['n_tracks_loaded']} tracks loaded, "
         f"{res['seconds']} s on {res['workers']} workers.", "",
         f"Gate: {s['gate']}. Assays passing checks 1-3: {len(s['assays_pass_1_3'])} of "
         f"{len(res['assays'])}. High-weight assays (>= {HIGH_WEIGHT_CELLS} training cells): "
         f"{', '.join(s['high_weight']) or 'none'}; without synthetic tracks (gate warn): "
         f"{', '.join(s['high_weight_missing']) or 'none'}. The EIC blind assays are not known to "
         f"this tool.", "",
         "| assay | check | status | value | real range |", "|---|---|---|---|---|"]
    for a, checks in res["assays"].items():
        m = res["meta"][a]
        for k in (LEAK,) + CHECK1 + CHECK2 + CHECK3 + REPORT:
            L.append(_row(f"{a} (n {m['n_syn']}/{m['n_real']})", k, checks[k]))
    for cls, checks in res["contrasts"].items():
        for k, e in checks.items():
            L.append(_row(f"{cls} (n {e['n_syn']}/{e['n_ref']})", k, e))
    L += ["", "n = synthetic / real tracks (pairs for contrast rows). KS rows pass at or below "
          "the real-real 90th percentile; other rows pass inside the real 10th to 90th "
          "percentile; `report` rows are not checks.", ""]
    return "\n".join(L)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--real", required=True, help="real tables dir (measurements.tsv)")
    ap.add_argument("--synthetic", required=True, help="synthetic tables dir")
    ap.add_argument("--features", required=True,
                    help="covstudy features h5 (valid, gc225, mapproxy)")
    ap.add_argument("--exclude", required=True, help="fold experiment ids, never opened")
    ap.add_argument("--out", required=True, help="output dir")
    ap.add_argument("--chroms", default="chr21", help="comma list")
    ap.add_argument("--max-real", type=int, default=12)
    ap.add_argument("--max-syn", type=int, default=24)
    ap.add_argument("--workers", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    run(a.real, a.synthetic, a.features, a.exclude, a.out,
        tuple(c for c in a.chroms.split(",") if c), a.max_real, a.max_syn, a.workers, a.seed)
    print((Path(a.out) / "REALISM.md").read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
