"""QC v2: covariate-aware realism check of a synthetic tables dir (plan_v6 C13a; D11, D13-D15).

    python tools/t412/realism2.py calibrate --real <tables dir> --features <h5> \
        --exclude tools/t412/pefold_exclude.txt --out <dir> [--chroms chr21] [--seed 0] \
        [--workers N]
        -> <out>/qc2_calibration.json, <out>/CALIBRATION.md
    python tools/t412/realism2.py run --real <tables dir> --synthetic <tables dir> \
        --features <h5> --exclude <txt> --calibration qc2_calibration.json --out <dir> \
        [--average <h5>] [--allocation allocation.json] [--count-model countmodel.json] \
        [--effects effects.json] [--unwired depth,...]
        -> <out>/qc2.json, <out>/qc2_tracks.tsv, <out>/QC2.md
    python tools/t412/realism2.py gate --qc2 <out>/qc2.json --count-model countmodel.json \
        --effects effects.json [--unwired ...]
        -> rewrites qc2.json and the last three lines of QC2.md; exit 0 only on `Gate: pass`

Real rows: the uniform layer only (A6), every fold experiment removed (rule of
`common.load_rows`), never opened. Reference tracks: `in_eic = train`, unit `pooled`, base rows
and their knob views. Scored synthetic tracks: base rows (`arm_knob` empty) of the synthetic table.

Layers per assay (statistics on the valid bins of `--chroms`; CPM over valid bins):
  validity     integer, non-negative, finite counts; every chromosome at least the features
               length; categorical covariates in the real `covariates.json` vocabulary; run type,
               read length, depth, dedup and MAPQ well formed; no byte copy of a loaded real track.
  marginals    structure statistics (`ref` = adjusted): acf_{25bp,100bp,1kb,10kb,100kb},
               top1_share, gc_slope, map_slope of `realism.track_stats`. Interval = least-squares
               prediction at the track's covariates (assay fixed effect, log2 depth, 1 / read
               length, paired-end, dedup, MAPQ 0; one fit per assay class over reference rows)
               + leave-one-experiment-out residual quantiles of the class, scaled by a
               log-linear residual scale in log2 depth (shallow tracks are noisier).
               Matched marginals (`ref` = thinned): Wasserstein-1 of log1p CPM at 25 bp and 1 kb
               (gate); KS at 25 bp and 1 kb, zero fraction, CPM quantiles (report). Reference = real
               base tracks of the assay thinned per bin, Binomial(count, 2^(L - log2 D)), to one
               of at most 6 log2-depth levels L of the class (levels cover the scored depths; a
               track at depth d uses the highest L <= d within 0.25 log2, only real D >= L). The
               scored track is thinned to the same L, so both sides sit at exactly depth L (a
               0.25 log2 depth gap moves the 25 bp W1 by more than its real range). Distance
               value = median over reference tracks; real range = the same median for each
               reference track against the other cells. Distances use quantile vectors on a
               2000-point probability grid (W1 and KS within 1/2000 of the exact values).
  correlation  Pearson of log1p CPM at 1 kb against real tracks of other cells, each cell at its
               version (base row or 0.50 / 0.25 / 0.125 depth view) nearest the track's depth,
               within 0.5 log2 (`ref` = depth_view). Real range = the same median between the
               reference cells. A track with fewer than 3 such cells is extrapolated.
  diversity    report: SD across tracks of log mean CPM over 1 kb peak bins (top 5 % of the
               Average) and background bins (below the Average median); real cells at the
               nearest depth level to the median synthetic depth. Needs `--average`.
  count_model  status copied from `noisefit.py check` output (`countmodel.json`); else "not run".

Intervals are 90 % (two-sided 5-95 %, distances one-sided at 90 %), then widened or narrowed
about their median by a tuned factor per statistic (`inflate`). Statistic rule: statistic j
passes when k_j >= need(n_j, m) (m = gate statistics evaluated for the assay). Real support,
gated tracks, the gate rule and the `QC2.md` tail follow plan_v6 "Pinned for every chunk". An
assay `pass`es when validity, marginals and correlation pass and count_model is "pass" (or
"not run"; the gate is then `incomplete`).

`calibrate`: phase 1 loads training reference tracks only, scores every training cell's pooled
base track against the other 4 of 5 cell folds, and `tune` sets the factor of each statistic to
the CV quantile, at a common per-track coverage c, of the track's distance from the median in
half-widths; c is the value of COVER_GRID whose CV assay-level pass rate is closest to 0.90 (one
event per assay: all its training tracks, each scored while its fold is held out, >= 3 tracks).
One common c keeps every statistic at the same coverage. Phase 2, after tuning, loads the
`in_eic = val` pooled base tracks and scores them once against the full training reference; its
assay pass rate (assays with >= 3 val tracks) against band [0.80, 0.97] is the status.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import multiprocessing as mp
import os
import sys
import time
import zlib
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from t412 import realism as RZ  # noqa: E402
from t412.covfx import common as CM  # noqa: E402

NOMINAL = 0.9
ALPHA = 0.10
BAND = (0.80, 0.97)
HIGH_WEIGHT_CELLS = 10
MIN_GATED = 16
MIN_SHARE = 0.80
MIN_SUPPORT_ROWS = 3
MIN_REF = 3
STRUCT = RZ.CHECK2                                   # 5 acf, top1_share, gc_slope, map_slope
MARG_GATE = ("w1_log1p_cpm_25bp", "w1_log1p_cpm_1kb")
MARG_DIST_REPORT = ("ks_cpm_25bp", "ks_cpm_1kb")
MARG_SCALAR = ("zero_frac",) + tuple(RZ.QUANTS)
CORR = "pearson_log1p_cpm_1kb"
GATE_STATS = STRUCT + MARG_GATE + (CORR,)
MARG_LAYER = STRUCT + MARG_GATE
REPORT_STATS = MARG_DIST_REPORT + MARG_SCALAR
REG_COVS = ("log2_depth", "inv_read_length", "run_type_pe", "dedup", "mapq0")
COVER_GRID = (0.80, 0.82, 0.84, 0.86, 0.88, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99)
DEFAULT_INTERVAL = {"level": NOMINAL, "inflate": {}, "marg_tol_log2": 0.25,
                    "corr_tol_log2": 0.5, "max_levels": 6, "min_cal_tracks": 3,
                    "ref_unit": "pooled", "reg_covariates": list(REG_COVS), "folds": 5,
                    "corr_model": "pooled_n",
                    "event_size": MIN_GATED, "event_draws": 2000, "event_sizes_report": [3, 8]}
COMPONENTS = {"depth": ("depth0.50", "depth0.25", "depth0.125"), "dedup": ("nodedup",),
              "mapq": ("mapq0",), "readlen": ("readlen",)}
EFFECT_KEYS = ("depth0.50", "depth0.25", "depth0.125", "nodedup", "mapq0", "readlen", "runtype")
VOCAB_FIELDS = ("pipeline", "pipeline_version", "lab", "platform", "antibody")
RUN_TYPES = ("single-ended", "paired-ended")

_F: dict = {}
_SEED = 0


# ----------------------------------------------------------------------------- small math

def need(n: int, m: int, nominal: float = NOMINAL, alpha: float = ALPHA) -> int:
    """Largest c with P(Binomial(n, nominal) >= c) >= 1 - alpha / m."""
    if n <= 0:
        return 0
    thr = 1 - alpha / max(m, 1)
    tail = 0.0
    for c in range(n, -1, -1):
        tail += math.comb(n, c) * nominal ** c * (1 - nominal) ** (n - c)
        if tail >= thr - 1e-12:
            return c
    return 0


def _cdf_at(e: tuple, grid: np.ndarray) -> np.ndarray:
    i = np.searchsorted(e[0], grid, side="right") - 1
    return np.where(i >= 0, e[1][np.maximum(i, 0)], 0.0)


def w1_ecdf(ea: tuple, eb: tuple) -> float:
    """Wasserstein-1 between two compressed ECDFs (sorted unique values, cumulative fractions):
    the integral of |F_a - F_b|."""
    grid = np.union1d(ea[0], eb[0])
    if grid.size == 0:
        return float("nan")
    if grid.size == 1:
        return 0.0
    d = np.abs(_cdf_at(ea, grid) - _cdf_at(eb, grid))
    return float(np.sum(d[:-1] * np.diff(grid)))


QGRID = (np.arange(2000) + 0.5) / 2000        # probability midpoints of the quantile grid


def qfun(e: tuple) -> np.ndarray:
    """Quantile function of a compressed ECDF at QGRID (inverted CDF)."""
    i = np.minimum(np.searchsorted(e[1], QGRID - 1e-12, side="left"), e[0].size - 1)
    return e[0][i]


def w1_q(qa: np.ndarray, qb: np.ndarray) -> float:
    """Wasserstein-1 from quantile vectors on QGRID: mean |Q_a - Q_b| (equals w1_ecdf up to
    the grid resolution of 1/2000 in probability)."""
    return float(np.mean(np.abs(qa - qb)))


def ks_q(a: dict, b: dict, key: str) -> float:
    """KS distance evaluated at the QGRID quantiles of both tracks (error <= 1/2000)."""
    g = np.concatenate([a["q" + key], b["q" + key]])
    return float(np.max(np.abs(_cdf_at(a["e" + key], g) - _cdf_at(b["e" + key], g))))


def _q(vals, q) -> float:
    a = np.asarray([v for v in vals if v is not None and np.isfinite(v)], float)
    return float(np.quantile(a, q)) if a.size else float("nan")


def _float(s) -> float:
    try:
        return float(s)
    except (TypeError, ValueError):
        return float("nan")


def depth_levels(vals, max_levels: int = 6, tol: float = 0.25) -> list:
    """At most `max_levels` log2-depth levels L, placed greedily at the value whose window
    [L, L + tol] covers the most remaining values."""
    v = np.sort(np.asarray([x for x in vals if np.isfinite(x)], float))
    out = []
    while v.size and len(out) < max_levels:
        cnt = np.searchsorted(v, v + tol + 1e-9, "right") - np.arange(v.size)
        c = float(v[int(np.argmax(cnt))])
        out.append(math.floor(c * 1e4) / 1e4)
        v = v[(v < c) | (v > c + tol + 1e-9)]
    return sorted(out)


def level_below(levels, x, tol):
    """The highest level L <= x with x - L <= tol, or None."""
    if not levels or not np.isfinite(x):
        return None
    lv = [L for L in levels if L <= x + 1e-9 and x - L <= tol + 1e-9]
    return max(lv) if lv else None


# ----------------------------------------------------------------------------- rows

def _knob(r):
    return (r.get("arm_knob") or "").strip()


def covs(r: dict, by: dict) -> dict:
    """Covariates of a row: log2_depth, read_length, run_type, run_type_pe, dedup, mapq0."""
    knob, val = _knob(r), (r.get("arm_value") or "").strip()
    d = _float(r.get("depth_reads"))
    if not d > 0 and knob == "depth":
        p = by.get(r.get("parent_measurement_id")) or {}
        d = _float(p.get("depth_reads")) * _float(val)
    rl = _float(val) if knob == "crop" else _float(r.get("read_length"))
    rt = "single-ended" if knob == "se" else (r.get("run_type") or "")
    dd = 0.0 if knob == "nodedup" else float(_float(r.get("dedup") or 1) == 1)
    mq = 1.0 if knob == "mapq" else float((r.get("mapq_threshold") or "").strip() == "0")
    return {"log2_depth": math.log2(d) if d > 0 else float("nan"), "read_length": rl,
            "run_type": rt, "run_type_pe": float(rt == "paired-ended"), "dedup": dd,
            "mapq0": mq}


def read_rows(tables, xids) -> list:
    """Uniform-layer rows outside the fold."""
    return [r for r in RZ.read_tsv(Path(tables) / "measurements.tsv")
            if not RZ.excluded(r, xids) and (r.get("layer") or "uniform") == "uniform"]


def high_weight(rows) -> tuple:
    """(sorted assays with >= 10 training cells, assay -> cells) over pooled train base rows."""
    cells = defaultdict(set)
    for r in rows:
        if r.get("in_eic") == "train" and r.get("unit") == "pooled" and not _knob(r):
            cells[r["assay"]].add(r.get("cell", ""))
    n = {a: len(c) for a, c in cells.items()}
    return sorted(a for a, k in n.items() if k >= HIGH_WEIGHT_CELLS), n


def support(rows) -> dict:
    """class -> run-type counts, read-length and log2-depth ranges over train rows (all units,
    base rows and knob views)."""
    by = {r["measurement_id"]: r for r in rows}
    s = {}
    for r in rows:
        if r.get("in_eic") != "train":
            continue
        c = covs(r, by)
        e = s.setdefault(r.get("assay_class", ""), {"run_types": Counter(), "rl": [], "ld": []})
        e["run_types"][c["run_type"]] += 1
        if np.isfinite(c["read_length"]):
            e["rl"].append(c["read_length"])
        if np.isfinite(c["log2_depth"]):
            e["ld"].append(c["log2_depth"])
    return {k: {"run_types": dict(v["run_types"]),
                "read_length": [min(v["rl"]), max(v["rl"])] if v["rl"] else None,
                "log2_depth": [min(v["ld"]), max(v["ld"])] if v["ld"] else None}
            for k, v in s.items()}


def in_support(cls: str, c: dict, sup: dict) -> str:
    """'' when inside the real support of the class, else the first failing reason."""
    s = sup.get(cls)
    if not s:
        return "class"
    if s["run_types"].get(c["run_type"], 0) < MIN_SUPPORT_ROWS:
        return "run type"
    rl, ld = s["read_length"], s["log2_depth"]
    if rl is None or not rl[0] <= c["read_length"] <= rl[1]:
        return "read length"
    if ld is None or not ld[0] <= c["log2_depth"] <= ld[1]:
        return "depth"
    return ""


def nearest_cov(cls: str, c: dict, sup: dict) -> tuple:
    """Nearest real settings of a track (D27): (covariates for the reference, relaxed axes,
    reason it stays ungated or ''). A run type with fewer than MIN_SUPPORT_ROWS training rows in
    the class is replaced by the class's most common run type; a read length outside the class
    range is moved to the nearest end. Depth is never relaxed here: it is matched by thinning
    the track before scoring (`depth_match`), so a depth outside the range stays ungated."""
    s = sup.get(cls)
    if not s:
        return dict(c), [], "class"
    cr, relaxed = dict(c), []
    if s["run_types"].get(c["run_type"], 0) < MIN_SUPPORT_ROWS:
        ok = sorted(((n, rt) for rt, n in s["run_types"].items()
                     if rt in RUN_TYPES and n >= MIN_SUPPORT_ROWS), reverse=True)
        if not ok:
            return cr, relaxed, "run type"
        cr.update(run_type=ok[0][1], run_type_pe=float(ok[0][1] == "paired-ended"))
        relaxed.append("run type")
    rl = s["read_length"]
    if rl is None or not np.isfinite(c["read_length"]):
        return cr, relaxed, "read length"
    if not rl[0] <= c["read_length"] <= rl[1]:
        cr["read_length"] = float(min(max(c["read_length"], rl[0]), rl[1]))
        relaxed.append("read length")
    ld = s["log2_depth"]
    if ld is None or not ld[0] <= c["log2_depth"] <= ld[1]:
        return cr, relaxed, "depth"
    return cr, relaxed, ""


def ref_versions(rows, by) -> dict:
    """assay -> cell -> log2 depths of its correlation reference versions (pooled base rows and
    their depth views), from metadata only."""
    out = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if _knob(r) in ("", "depth"):
            out[r["assay"]][r.get("cell", "")].append(covs(r, by)["log2_depth"])
    return out


def depth_match(row, by, sup, versions, P, steps=16, step=0.25) -> tuple:
    """(keep rate, matched log2 depth) of a scored track (D27). Rate 1 when the track's own depth
    is inside the class depth range and at least MIN_REF reference cells of the assay have a
    version within corr_tol_log2; else the highest depth d - k * step (k = 1..steps) that is,
    reached by keeping each read at a fixed rate 2^(-k step) (Binomial thinning per bin).
    (1.0, d) when no such depth exists (the track stays ungated)."""
    c = covs(row, by)
    d = c["log2_depth"]
    s = sup.get(row.get("assay_class", ""))
    if not np.isfinite(d) or not s or s["log2_depth"] is None:
        return 1.0, d
    lo, hi = s["log2_depth"]
    cells = versions.get(row["assay"], {})
    tol = P["corr_tol_log2"] + 1e-9

    def ok(x):
        n = sum(1 for cl, vs in cells.items() if cl != row.get("cell", "")
                and any(abs(v - x) <= tol for v in vs if np.isfinite(v)))
        return lo <= x <= hi and n >= MIN_REF

    if ok(d):
        return 1.0, d
    for k in range(1, steps + 1):
        x = d - k * step
        if ok(x):
            return 2.0 ** (-k * step), x
    return 1.0, d


# ----------------------------------------------------------------------------- loading

load_features = RZ.load_features


def load_track(path: str, F: dict) -> tuple:
    """(float64 counts of F's chromosomes cut to the features length, length_ok). A missing or
    short chromosome is zero-padded and makes length_ok False."""
    parts, ok = [], True
    with h5py.File(path, "r") as f:
        for c, n in zip(F["chroms"], F["lens"]):
            v = f[c][:n].astype(np.float64) if c in f else np.zeros(0)
            if v.shape[0] < n:
                ok = False
                v = np.concatenate([v, np.zeros(n - v.shape[0])])
            parts.append(v)
    return np.concatenate(parts), ok


def _marg(s: dict) -> dict:
    out = {"e25": (np.log1p(s["ecdf25"][0]), s["ecdf25"][1]),
           "e1k": (np.log1p(s["ecdf1k"][0]), s["ecdf1k"][1]),
           **{k: s[k] for k in MARG_SCALAR}}
    out["q25"], out["q1k"] = qfun(out["e25"]), qfun(out["e1k"])
    return out


def _work(task):
    key, path, thin = task[:3]
    match = task[3] if len(task) > 3 else 1.0
    x, len_ok = load_track(path, _F)
    finite = bool(np.isfinite(x).all())
    x = np.where(np.isfinite(x), x, 0.0)
    val = {"length": len_ok, "finite": finite, "nonneg": bool((x >= 0).all()),
           "integer": bool(np.all(x == np.round(x)))}
    if match < 1.0:                                   # depth match (D27): keep reads at a rate
        rng = np.random.default_rng([_SEED, zlib.crc32(key.encode()), 7])
        x = rng.binomial(np.round(np.maximum(x, 0.0)).astype(np.int64), match).astype(np.float64)
    s = RZ.track_stats(np.maximum(x, 0.0), _F)
    rec = {"valid": val, "sha1": s["sha1"], "struct": {k: s[k] for k in STRUCT},
           "marg": _marg(s), "l1k": s["l1k"].astype(np.float32), "thin": {}}
    if thin:
        xi = np.round(np.maximum(x, 0.0)).astype(np.int64)
        for L, p in thin:
            rng = np.random.default_rng([_SEED, zlib.crc32(key.encode()), int(round(L * 1e4))])
            y = rng.binomial(xi, min(max(p, 0.0), 1.0)).astype(np.float64)
            rec["thin"][L] = _marg(RZ.track_stats(y, _F))
    return key, rec


def load_all(tasks: dict, workers: int, seed: int) -> dict:
    """tasks: key -> (path, [(level, keep probability)][, depth-match keep rate]). Returns
    key -> loaded record."""
    global _SEED
    _SEED = seed
    items = [(k,) + tuple(v) for k, v in sorted(tasks.items())]
    if workers > 1 and len(items) > 1:
        with mp.get_context("fork").Pool(workers) as pool:
            return dict(pool.map(_work, items, chunksize=1))
    return dict(map(_work, items))


def _rec(row, by, loaded, tag="", match=None) -> dict:
    """match: measurement id -> (keep rate, matched log2 depth) of depth-matched tracks."""
    out = dict(loaded[tag + row["measurement_id"]])
    out.update(row=row, mid=row["measurement_id"], assay=row["assay"],
               cls=row.get("assay_class", ""), cell=row.get("cell", ""),
               exp=row.get("experiment", ""), cov=covs(row, by), nearest=[], match_rate=1.0)
    m = (match or {}).get(row["measurement_id"])
    if m and m[0] < 1.0:
        out["cov"]["log2_depth"] = m[1]
        out.update(nearest=["depth"], match_rate=m[0])
    return out


# ----------------------------------------------------------------------------- reference

def _xvec(assays, a, c):
    if a not in assays:
        return None
    v = np.zeros(len(assays) + len(REG_COVS))
    v[assays.index(a)] = 1.0
    v[len(assays):] = [c["log2_depth"], 1.0 / c["read_length"] if c["read_length"] > 0
                       else float("nan"), c["run_type_pe"], c["dedup"], c["mapq0"]]
    return v


def fit_regression(recs, level=NOMINAL) -> dict:
    """class -> {"assays", "stats": {stat: {"coef", "scale", "resid_q05", "resid_q95",
    "resid_med", "n"}}}: least squares of each structure statistic on assay + REG_COVS over
    `recs`. Leave-one-experiment-out residuals r get a log-linear scale in log2 depth,
    s(d) = exp(scale[0] + scale[1] d) (least squares of log |r|), since a statistic of a
    shallow track is noisier; the resid_* quantiles are those of r / s(d)."""
    lo_q, hi_q = (1 - level) / 2, 1 - (1 - level) / 2
    by_cls = defaultdict(list)
    for r in recs:
        by_cls[r["cls"]].append(r)
    out = {}
    for cls, rs in sorted(by_cls.items()):
        assays = sorted({r["assay"] for r in rs})
        X = np.array([_xvec(assays, r["assay"], r["cov"]) for r in rs])
        exps = np.array([r["exp"] for r in rs])
        okx = np.isfinite(X).all(1)
        st = {}
        for k in STRUCT:
            y = np.array([r["struct"][k] for r in rs], float)
            ok = okx & np.isfinite(y)
            if ok.sum() < 2:
                continue
            coef = np.linalg.lstsq(X[ok], y[ok], rcond=None)[0]
            res, lds = [], []
            for e in sorted(set(exps[ok])):
                tr, te = ok & (exps != e), ok & (exps == e)
                if tr.sum() < 2:
                    continue
                b = np.linalg.lstsq(X[tr], y[tr], rcond=None)[0]
                res += (y[te] - X[te] @ b).tolist()
                lds += X[te, len(assays)].tolist()
            if len(res) < MIN_REF:
                continue
            res, lds = np.array(res), np.array(lds)
            a = np.abs(res)
            fl = 0.01 * float(np.median(a)) + 1e-12
            D = np.column_stack([np.ones_like(lds), lds])
            sc = np.linalg.lstsq(D, np.log(a + fl), rcond=None)[0] if np.ptp(lds) > 0 \
                else np.array([float(np.log(a + fl).mean()), 0.0])
            z = res / np.exp(D @ sc)
            st[k] = {"coef": coef, "scale": sc, "resid_q05": float(np.quantile(z, lo_q)),
                     "resid_q95": float(np.quantile(z, hi_q)),
                     "resid_med": float(np.median(z)), "n": int(ok.sum())}
        out[cls] = {"assays": assays, "stats": st}
    return out


def reg_to_json(reg) -> dict:
    out = {}
    for k in STRUCT:
        for cls, e in reg.items():
            if k not in e["stats"]:
                continue
            s = e["stats"][k]
            names = [f"assay:{a}" for a in e["assays"]] + list(REG_COVS)
            out.setdefault(k, {})[cls] = {
                "coef": {n: float(v) for n, v in zip(names, s["coef"])},
                "scale": [float(v) for v in s["scale"]],
                "resid_q05": s["resid_q05"], "resid_q95": s["resid_q95"],
                "resid_med": s["resid_med"], "n": s["n"]}
    return out


def reg_from_json(js) -> dict:
    out = {}
    for k, by in js.items():
        for cls, s in by.items():
            assays = sorted(n[6:] for n in s["coef"] if n.startswith("assay:"))
            names = [f"assay:{a}" for a in assays] + list(REG_COVS)
            e = out.setdefault(cls, {"assays": assays, "stats": {}})
            e["stats"][k] = {"coef": np.array([s["coef"][n] for n in names]),
                             "scale": np.array(s["scale"], float),
                             **{q: s[q] for q in ("resid_q05", "resid_q95", "resid_med", "n")}}
    return out


def build_reference(base, views, P, reg=None) -> dict:
    """base: pooled base reference records (with `thin`); views: their knob-view records.
    reg: a frozen regression (else fitted on base + views)."""
    thin = defaultdict(lambda: defaultdict(list))
    for r in base:
        for L, m in r["thin"].items():
            thin[r["assay"]][L].append((r["cell"], m))
    corr = defaultdict(lambda: defaultdict(list))
    l1k = {}
    for r in list(base) + [v for v in views if _knob(v["row"]) == "depth"]:
        corr[r["assay"]][r["cell"]].append((r["cov"]["log2_depth"], r["mid"]))
        l1k[r["mid"]] = r["l1k"]
    if reg is None:
        reg = fit_regression(list(base) + list(views), P["level"])
    return {"reg": reg, "thin": thin, "corr": corr, "l1k": l1k, "cache": {},
            "sha1": {r["sha1"] for r in base}}


def _entry(v, c, lo, hi, kind, ref) -> dict:
    return {"value": v, "center": c, "lo": lo, "hi": hi, "kind": kind, "ref": ref}


_DIST = {"w1_log1p_cpm_25bp": lambda a, b: w1_q(a["q25"], b["q25"]),
         "w1_log1p_cpm_1kb": lambda a, b: w1_q(a["q1k"], b["q1k"]),
         "ks_cpm_25bp": lambda a, b: ks_q(a, b, "25"),
         "ks_cpm_1kb": lambda a, b: ks_q(a, b, "1k")}


def _marg_range(ref, assay, L, P):
    key = ("m", assay, L)
    if key not in ref["cache"]:
        R = ref["thin"][assay][L]
        lv = P["level"]
        out = {}
        if len(R) >= MIN_REF:
            for k, fn in _DIST.items():
                meds = []
                for i in range(len(R)):
                    d = [fn(R[i][1], R[j][1]) for j in range(len(R)) if R[j][0] != R[i][0]]
                    if d:
                        meds.append(float(np.median(d)))
                out[k] = (_q(meds, 0.5), _q(meds, lv))
            for k in MARG_SCALAR:
                vals = [m[k] for _, m in R]
                out[k] = (_q(vals, 0.5), _q(vals, (1 - lv) / 2), _q(vals, 1 - (1 - lv) / 2))
        ref["cache"][key] = out
    return ref["cache"][key]


def _pear(ref, a, b, la, lb):
    key = ("p",) + tuple(sorted((a, b)))
    if key not in ref["cache"]:
        ref["cache"][key] = CM._pearson(la.astype(np.float64), lb.astype(np.float64))
    return ref["cache"][key]


def _corr_choice(ref, assay, ld, cell, tol):
    """cell -> the measurement id of its version nearest log2 depth `ld` (within tol)."""
    out = {}
    if not np.isfinite(ld):
        return out
    for c, vs in ref["corr"].get(assay, {}).items():
        if c == cell:
            continue
        d, mid = min(vs, key=lambda t: (abs(t[0] - ld), t[1]))
        if abs(d - ld) <= tol + 1e-9:
            out[c] = mid
    return out


def _corr_range(ref, ch, P):
    key = ("c",) + tuple(sorted(ch.items()))
    if key not in ref["cache"]:
        cells = sorted(ch)
        meds = [float(np.median([_pear(ref, ch[c], ch[d], ref["l1k"][ch[c]], ref["l1k"][ch[d]])
                                 for d in cells if d != c])) for c in cells]
        lv = P["level"]
        ref["cache"][key] = (_q(meds, 0.5), _q(meds, (1 - lv) / 2), _q(meds, 1 - (1 - lv) / 2))
    return ref["cache"][key]


def score_track(t, ref, sup, levels, P) -> dict:
    """Raw (uninflated) interval entries of every statistic of one track, its gating, and the
    marginal depth level it used."""
    c, a = t["cov"], t["assay"]
    cr, relaxed, reason = nearest_cov(t["cls"], c, sup)
    relaxed = list(t.get("nearest", [])) + relaxed
    st = {}
    reg = ref["reg"].get(t["cls"])
    x = _xvec(reg["assays"], a, cr) if reg else None
    for k in STRUCT:
        s = reg["stats"].get(k) if reg else None
        if s is None or x is None or not np.isfinite(x).all():
            st[k] = None
            continue
        pred = float(x @ s["coef"])
        w = math.exp(s["scale"][0] + s["scale"][1] * c["log2_depth"])
        st[k] = _entry(t["struct"][k], pred + w * s["resid_med"], pred + w * s["resid_q05"],
                       pred + w * s["resid_q95"], "two", "adjusted")
    L = level_below(levels.get(t["cls"], []), c["log2_depth"], P["marg_tol_log2"])
    tm = t["thin"].get(L)                              # the track itself thinned to L
    R = [(cl, m) for cl, m in ref["thin"].get(a, {}).get(L, []) if cl != t["cell"]] \
        if L is not None and tm is not None else []
    rng = _marg_range(ref, a, L, P) if len(R) >= MIN_REF else {}
    for k, fn in _DIST.items():
        if k not in rng:
            st[k] = None
            continue
        v = float(np.median([fn(tm, m) for _, m in R]))
        st[k] = _entry(v, rng[k][0], float("-inf"), rng[k][1], "upper", "thinned")
    for k in MARG_SCALAR:
        st[k] = _entry(tm[k], *rng[k], "two", "thinned") if k in rng else None
    ch = _corr_choice(ref, a, c["log2_depth"], t["cell"], P["corr_tol_log2"])
    if len(ch) >= MIN_REF:
        v = float(np.median([_pear(ref, "T:" + t["mid"], m, t["l1k"], ref["l1k"][m])
                             for m in ch.values()]))
        st[CORR] = dict(_entry(v, *_corr_range(ref, ch, P), "two", "depth_view"), n_ref=len(ch))
    else:
        st[CORR] = None
        reason = reason or "no depth level within 0.5 log2"
    return {"gated": not reason, "reason": reason, "nearest": relaxed if not reason else [],
            "level_marg": L, "stats": st}


Z_CLIP = 0.999


def _z(r):
    return math.atanh(min(max(r, -Z_CLIP), Z_CLIP))


def fit_corr_resid(entries, level=NOMINAL) -> dict | None:
    """Pooled correlation residual model (C13r repair) from correlation entries of held-out
    training tracks: d = atanh(value) - atanh(center), center = the median of the reference
    cells' medians. The spread of d falls with the number N of reference cells (an empirical
    5-95 % range of N medians covers a new cell far less than 90 % when N is 3 or 4), so d gets a
    log-linear scale s(N) = exp(a + b log N) (least squares of log |d|) and the interval uses
    the pooled quantiles of d / s(N). None with fewer than 10 entries."""
    es = [e for e in entries if e is not None and e.get("n_ref")
          and np.isfinite(e["value"]) and np.isfinite(e["center"])]
    if len(es) < 10:
        return None
    d = np.array([_z(e["value"]) - _z(e.get("center_ref", e["center"])) for e in es])
    ln = np.log([e["n_ref"] for e in es])
    a = np.abs(d)
    fl = 0.01 * float(np.median(a)) + 1e-12
    D = np.column_stack([np.ones_like(ln), ln])
    sc = np.linalg.lstsq(D, np.log(a + fl), rcond=None)[0] if np.ptp(ln) > 0 \
        else np.array([float(np.log(a + fl).mean()), 0.0])
    zz = d / np.exp(D @ sc)
    lo_q, hi_q = (1 - level) / 2, 1 - (1 - level) / 2
    return {"scale": [float(sc[0]), float(sc[1])], "q05": float(np.quantile(zz, lo_q)),
            "q95": float(np.quantile(zz, hi_q)), "med": float(np.median(zz)), "n": len(es)}


def corr_interval(e, cr) -> dict:
    """The correlation entry e with its interval from the pooled residual model cr (keeps the
    raw reference center as `center_ref`)."""
    if e is None or cr is None or not e.get("n_ref") or not np.isfinite(e["center"]):
        return e
    cz = _z(e.get("center_ref", e["center"]))
    w = math.exp(cr["scale"][0] + cr["scale"][1] * math.log(e["n_ref"]))
    return dict(e, center_ref=e.get("center_ref", e["center"]),
                center=math.tanh(cz + w * cr["med"]), lo=math.tanh(cz + w * cr["q05"]),
                hi=math.tanh(cz + w * cr["q95"]))


def finish_corr(by_assay, P) -> None:
    """Apply the frozen pooled correlation model P["corr_resid"] to scores (in place); scores
    stay on the raw reference range when the interval has no such model."""
    cr = P.get("corr_resid")
    if not cr:
        return
    for sc in by_assay.values():
        for x in sc:
            x["stats"][CORR] = corr_interval(x["stats"].get(CORR), cr)


def u_score(e) -> float:
    """Distance of the value from the interval median in half-widths of its side (0 below the
    median of a one-sided interval); inf for an undefined value. None without a reference."""
    if e is None or not (np.isfinite(e["center"]) and np.isfinite(e["hi"])):
        return None
    v, c = e["value"], e["center"]
    if v is None or not np.isfinite(v):
        return float("inf")
    if v > c:
        w = e["hi"] - c
    elif e["kind"] == "upper":
        return 0.0
    else:
        w = c - e["lo"]
    if v == c:
        return 0.0
    return abs(v - c) / w if w > 0 else float("inf")


def _fi(inflate, k) -> float:
    return float(inflate.get(k, 1.0)) if isinstance(inflate, dict) else float(inflate)


def bounds(e, f) -> tuple:
    c = e["center"]
    lo = c - f * (c - e["lo"]) if e["kind"] == "two" else float("-inf")
    return lo, c + f * (e["hi"] - c)


def inside(e, f):
    """True / False at factor f, or None when the statistic has no reference."""
    u = u_score(e)
    return None if u is None else bool(u <= f + 1e-12)


def assay_rule(scores, inflate, nominal=NOMINAL) -> dict:
    """Statistic rule over the gated tracks of one assay: {stat: {n, k_in, need, status, ...}},
    with the layer statuses under "_marginals" and "_correlation"."""
    g = [s for s in scores if s["gated"]]
    res = {}
    for k in GATE_STATS + REPORT_STATS:
        es = [s["stats"][k] for s in g if s["stats"].get(k) is not None]
        f = _fi(inflate, k)
        ev = [i for i in (inside(e, f) for e in es) if i is not None]
        z = []
        for e in es:
            c = e["center"]
            sc = (e["hi"] - c) if e["kind"] == "upper" else (e["hi"] - e["lo"]) / 2
            z.append((e["value"] - c) / sc if sc and np.isfinite(sc) else float("nan"))
        res[k] = {"n": len(ev), "k_in": int(sum(ev)),
                  "value": _q([e["value"] for e in es], 0.5),
                  "lo": _q([bounds(e, f)[0] for e in es], 0.5),
                  "hi": _q([bounds(e, f)[1] for e in es], 0.5),
                  "median_z": _q(z, 0.5), "ref": es[0]["ref"] if es else None}
    m = sum(1 for k in GATE_STATS if res[k]["n"] > 0)
    for k in GATE_STATS + REPORT_STATS:
        e = res[k]
        e["need"] = need(e["n"], m, nominal)
        if k in REPORT_STATS:
            e["status"] = "report"
        else:
            e["status"] = "not run" if e["n"] == 0 else (
                "pass" if e["k_in"] >= e["need"] else "fail")
    for layer, ks in (("_marginals", MARG_LAYER), ("_correlation", (CORR,))):
        sts = [res[k]["status"] for k in ks]
        res[layer] = "not run" if "not run" in sts else ("fail" if "fail" in sts else "pass")
    return res


def coverage_n(scores) -> dict:
    """Per gate statistic: number of gated tracks with a reference."""
    return {k: sum(1 for s in scores if s["gated"] and u_score(s["stats"].get(k)) is not None)
            for k in GATE_STATS}


def coverage_se(p, n):
    """Binomial standard error of a coverage share."""
    return None if p is None or not n else math.sqrt(p * (1 - p) / n)


def coverage(scores, inflate) -> dict:
    """Per gate statistic: share of gated tracks inside their interval."""
    out = {}
    for k in GATE_STATS:
        ev = [inside(s["stats"].get(k), _fi(inflate, k)) for s in scores if s["gated"]]
        ev = [i for i in ev if i is not None]
        out[k] = float(np.mean(ev)) if ev else None
    return out


def pass_events(by_assay, inflate, min_tracks) -> dict:
    """assay -> True/False (one event per assay with >= min_tracks gated scored tracks)."""
    out = {}
    for a, sc in sorted(by_assay.items()):
        if sum(s["gated"] for s in sc) < min_tracks:
            continue
        r = assay_rule(sc, inflate)
        if "not run" in (r["_marginals"], r["_correlation"]):
            continue
        out[a] = r["_marginals"] == "pass" and r["_correlation"] == "pass"
    return out


def _status(rate) -> str:
    """Band verdict of a pass rate; "not measurable" when the rate could not be measured (a
    missing rate is never read as a verdict)."""
    if rate is None or not np.isfinite(rate):
        return "not measurable"
    return "too strict" if rate < BAND[0] else ("too lax" if rate > BAND[1] else "calibrated")


def resampled_events(by_assay, inflate, size, draws, seed=0) -> dict:
    """Assay events built like the gate's own unit: `draws` random subsets of `size` gated tracks
    (without replacement), pooled over assays, each judged by the statistic rule over all gate
    statistics (pass = the marginals and correlation layers pass). The calibration rows are too
    few per assay (at most 3 val tracks) to form a within-assay event of the gate's size, so
    tracks are pooled; this drops the dependence between tracks of one cell (reported).
    Returns {"size", "n_pool", "n_events", "pass_rate"}; pass_rate None when n_pool < size."""
    pool = [s for v in by_assay.values() for s in v if s["gated"]]
    out = {"size": int(size), "n_pool": len(pool), "n_events": 0, "pass_rate": None}
    if size < 1 or len(pool) < size:
        return out
    rng = np.random.default_rng([seed, int(size)])
    ok = []
    for _ in range(int(draws)):
        sub = [pool[i] for i in rng.choice(len(pool), int(size), replace=False)]
        r = assay_rule(sub, inflate)
        if "not run" in (r["_marginals"], r["_correlation"]):
            continue
        ok.append(r["_marginals"] == "pass" and r["_correlation"] == "pass")
    out.update(n_events=len(ok), pass_rate=float(np.mean(ok)) if ok else None)
    return out


def tune(cv_by_assay, P) -> dict:
    """Set the factor of each gate and report statistic from the CV scores only (see the module
    docstring); ties of the pass rate go to the coverage closest to 0.90."""
    allsc = [s for v in cv_by_assay.values() for s in v if s["gated"]]
    u = {k: np.array([x for x in (u_score(s["stats"].get(k)) for s in allsc) if x is not None])
         for k in GATE_STATS + REPORT_STATS}
    grid = {}
    for c in COVER_GRID:
        infl = {k: float(np.quantile(v, c, method="higher")) for k, v in u.items() if v.size}
        infl = {k: (x if np.isfinite(x) else 1e6) for k, x in infl.items()}
        ev = resampled_events(cv_by_assay, infl, P["event_size"], P["event_draws"])
        r = ev["pass_rate"]
        grid[c] = (float("nan") if r is None else r, ev["n_events"], infl)
    ok = [c for c in COVER_GRID if np.isfinite(grid[c][0])]
    if not ok:
        raise ValueError("calibrate: too few scored training tracks for one event")
    best = min(ok, key=lambda c: (round(abs(grid[c][0] - NOMINAL), 9), abs(c - NOMINAL)))
    return {"coverage_target": best, "inflate": grid[best][2],
            "assay_pass_rate": grid[best][0], "n_events": grid[best][1],
            "status": _status(grid[best][0]),
            "grid": {str(c): {"assay_pass_rate": r, "n_events": n} for c, (r, n, _) in
                     grid.items()},
            "per_stat_coverage": coverage(allsc, grid[best][2])}


# ----------------------------------------------------------------------------- calibrate

def _ref_rows(rows, P):
    by = {r["measurement_id"]: r for r in rows}
    base = [r for r in rows if r.get("in_eic") == "train" and r.get("unit") == P["ref_unit"]
            and not _knob(r)]
    bids = {r["measurement_id"] for r in base}
    views = [r for r in rows if _knob(r) and r.get("parent_measurement_id") in bids]
    return by, base, views


def _thin_tasks(rows, by, root, levels, P, tag="", own=False, match=None):
    """Load tasks that thin each row to every class level below its depth (reference rows) or,
    with own=True, to its own level only (scored rows). match: measurement id -> (keep rate,
    matched log2 depth) of depth-matched scored rows (D27)."""
    tasks = {}
    match = match or {}
    for r in rows:
        m = match.get(r["measurement_id"], (1.0, None))
        ld = covs(r, by)["log2_depth"] if m[0] >= 1.0 else m[1]
        lv = levels.get(r.get("assay_class", ""), []) if np.isfinite(ld) else []
        if own:
            lv = [L for L in [level_below(lv, ld, P["marg_tol_log2"])] if L is not None]
        tasks[tag + r["measurement_id"]] = (
            RZ.counts_path(r, root), [(L, 2.0 ** (L - ld)) for L in lv if L <= ld + 1e-9], m[0])
    return tasks


def _levels(rows, by, P, match=None):
    g = defaultdict(list)
    for r in rows:
        m = (match or {}).get(r["measurement_id"], (1.0, None))
        g[r.get("assay_class", "")].append(covs(r, by)["log2_depth"] if m[0] >= 1.0 else m[1])
    return {c: depth_levels(v, P["max_levels"], P["marg_tol_log2"]) for c, v in g.items()}


def calibrate(real_dir, features, exclude, out, chroms=("chr21",), seed=0, workers=1,
              expect_high_weight=8, interval=None) -> dict:
    global _F
    t0 = time.time()
    real_dir, out = Path(real_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    P = dict(DEFAULT_INTERVAL, **(interval or {}))
    xids = CM._exclude_ids(str(exclude))
    rows = read_rows(real_dir, xids)
    hw, ncell = high_weight(rows)
    if expect_high_weight and len(hw) != expect_high_weight:
        raise AssertionError(f"high-weight assays: {len(hw)} ({hw}), expected {expect_high_weight}")
    by, base, views = _ref_rows(rows, P)
    _F = load_features(features, chroms)

    # phase 1: training rows only
    cells = sorted({r.get("cell", "") for r in base})
    perm = np.random.default_rng(seed).permutation(len(cells))
    fold = {cells[i]: int(k % P["folds"]) for k, i in enumerate(perm)}
    lv_cv = _levels(base, by, P)
    tasks = _thin_tasks(base, by, real_dir, lv_cv, P)
    tasks.update({r["measurement_id"]: (RZ.counts_path(r, real_dir), []) for r in views})
    loaded = load_all(tasks, workers, seed)
    B = [_rec(r, by, loaded) for r in base]
    V = [_rec(r, by, loaded) for r in views]
    del loaded
    cv = defaultdict(list)
    for f in range(P["folds"]):
        ref = build_reference([r for r in B if fold[r["cell"]] != f],
                              [r for r in V if fold[r["cell"]] != f], P)
        sup = support([r for r in rows if fold.get(r.get("cell", "")) != f])
        for t in B:
            if fold[t["cell"]] == f:
                cv[t["assay"]].append(dict(score_track(t, ref, sup, lv_cv, P), fold=f))
    cv = dict(cv)
    allcv = [x for v in cv.values() for x in v]
    if P.get("corr_model", "pooled_n") == "pooled_n":
        # each CV track gets the model fitted on the other folds' tracks (honest CV coverage);
        # the model frozen for val and `run` is fitted on every CV track
        for f in range(P["folds"]):
            cr = fit_corr_resid([x["stats"].get(CORR) for x in allcv if x["fold"] != f],
                                P["level"])
            for x in allcv:
                if x["fold"] == f:
                    x["stats"][CORR] = corr_interval(x["stats"].get(CORR), cr)
        P["corr_resid"] = fit_corr_resid([x["stats"].get(CORR) for x in allcv], P["level"])
    tuned = tune(cv, P)
    P["inflate"] = tuned["inflate"]

    # phase 2: val, once, against the full training reference
    val = [r for r in rows if r.get("in_eic") == "val" and r.get("unit") == P["ref_unit"]
           and not _knob(r)]
    sup = support(rows)
    vers = ref_versions(base + [r for r in views if _knob(r) == "depth"], by)
    match = {r["measurement_id"]: depth_match(r, by, sup, vers, P) for r in val}
    lv_val = _levels(val, by, P, match)
    t2 = _thin_tasks(base, by, real_dir, lv_val, P)
    t2.update(_thin_tasks(val, by, real_dir, lv_val, P, "VAL:", own=True, match=match))
    l2 = load_all(t2, workers, seed)
    reg = fit_regression(B + V, P["level"])
    ref = build_reference([_rec(r, by, l2) for r in base], V, P, reg)
    vs = defaultdict(list)
    for r in val:
        vs[r["assay"]].append(score_track(_rec(r, by, l2, "VAL:", match), ref, sup, lv_val, P))
    vs = dict(vs)
    finish_corr(vs, P)
    exact = pass_events(vs, P["inflate"], P["min_cal_tracks"])
    events = {str(n): resampled_events(vs, P["inflate"], n, P["event_draws"], seed)
              for n in sorted({P["event_size"], *P["event_sizes_report"]})}
    rate = events[str(P["event_size"])]["pass_rate"]
    val_scores = [x for v in vs.values() for x in v]
    res = {"schema": "t412.qc2cal.v1", "git_sha": CM._git_sha(), "real": str(real_dir),
           "table": real_dir.name, "layer": "uniform", "exclude": str(exclude),
           "n_excluded_experiments": len(xids), "chroms": list(chroms), "seed": seed,
           "high_weight": hw, "n_real_cells_train": ncell, "interval": P,
           "levels_cv": lv_cv, "levels_val": lv_val, "regression": reg_to_json(reg),
           "tuning_cv": {"folds": P["folds"], "n_scored": sum(len(v) for v in cv.values()),
                         **tuned},
           "calibration": {"n_heldout_real": len(val),
                           "n_gated": sum(x["gated"] for x in val_scores),
                           "n_nearest": sum(bool(x["nearest"]) for x in val_scores),
                           "event_size": P["event_size"], "events": events,
                           "assay_pass_rate": rate, "n_assays": len(exact),
                           "assays_exact": exact,
                           "per_stat_coverage": coverage(val_scores, P["inflate"]),
                           "per_stat_n": coverage_n(val_scores),
                           "band": list(BAND), "status": _status(rate)},
           "seconds": round(time.time() - t0, 1)}
    res = CM._jsonable(res)
    (out / "qc2_calibration.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    (out / "CALIBRATION.md").write_text(cal_markdown(res), encoding="utf-8")
    return res


def _f(x, nd=3) -> str:
    return "n/a" if x is None or not np.isfinite(x) else f"{x:.{nd}f}"


def cal_markdown(res) -> str:
    tc, ca = res["tuning_cv"], res["calibration"]
    n_ev = res["interval"]["event_size"]
    L = ["# QC v2 calibration", "",
         f"Real `{res['real']}`, uniform layer, fold of {res['n_excluded_experiments']} "
         f"experiments excluded, chromosomes {', '.join(res['chroms'])}, seed {res['seed']}. "
         f"High-weight assays ({len(res['high_weight'])}): {', '.join(res['high_weight'])}.", "",
         f"An event is a random subset of {n_ev} gated tracks pooled over assays, judged by the "
         f"statistic rule over all gate statistics ({res['interval']['event_draws']} subsets).", "",
         f"## Tuning ({tc['folds']} cell folds, training rows only)", "",
         f"Chosen per-track coverage {tc['coverage_target']}: CV event pass rate "
         f"{_f(tc['assay_pass_rate'])} over {tc['n_events']} events ({tc['n_scored']} scored "
         f"tracks).", "",
         "| per-track coverage | CV event pass rate | events |", "|---|---|---|"]
    L += [f"| {k} | {_f(v['assay_pass_rate'])} | {v['n_events']} |" for k, v in tc["grid"].items()]
    L += ["", "## Held-out val result (one pass, frozen interval)", "",
          f"{ca['n_heldout_real']} val tracks, {ca['n_gated']} gated ({ca['n_nearest']} at the "
          "nearest settings).", "",
          "| statistic | factor | CV coverage | val coverage | val n | val SE |",
          "|---|---|---|---|---|---|"]
    for k in GATE_STATS:
        p, n = ca["per_stat_coverage"][k], ca["per_stat_n"][k]
        L.append(f"| {k} | {_f(tc['inflate'].get(k))} | {_f(tc['per_stat_coverage'][k])} | "
                 f"{_f(p)} | {n} | {_f(coverage_se(p, n))} |")
    L += ["", "| event size | gated val tracks | events | pass rate |", "|---|---|---|---|"]
    L += [f"| {k} | {e['n_pool']} | {e['n_events']} | {_f(e['pass_rate'])} |"
          for k, e in ca["events"].items()]
    L += ["", f"Band {ca['band']} (nominal {NOMINAL}); the verdict uses event size {n_ev}.", "",
          f"Calibration: {ca['status']} (held-out real event pass rate "
          f"{_f(ca['assay_pass_rate'])}, event size {n_ev}, {ca['n_gated']} gated val tracks of "
          f"{ca['n_heldout_real']})", ""]
    return "\n".join(L)


# ----------------------------------------------------------------------------- run

def validity(t, vocab) -> list:
    """Failed validity checks of one synthetic track (empty = valid)."""
    bad = [k for k, ok in t["valid"].items() if not ok]
    r, c = t["row"], t["cov"]
    for fld in VOCAB_FIELDS:
        v = r.get(fld, "")
        if vocab and v and v not in vocab.get(fld, []):
            bad.append(f"vocab:{fld}")
    if c["run_type"] not in RUN_TYPES:
        bad.append("run_type")
    if not c["read_length"] > 0:
        bad.append("read_length")
    if not np.isfinite(c["log2_depth"]):
        bad.append("depth")
    if (r.get("dedup") or "1") not in ("0", "1"):
        bad.append("dedup")
    if not _float(r.get("mapq_threshold") or 0) >= 0:
        bad.append("mapq")
    return bad


def _cells(tracks, alloc, sup):
    """Allocation cells (or, for tracks outside every allocation cell, cells of their own setup)
    with n_syn, n_gated and gated_share."""
    out = [dict(c, n_syn=0, n_gated=0) for c in (alloc or {}).get("cells", [])]
    extra = {}
    for t in tracks:
        c, r = t["cov"], t["row"]
        hit = None
        for e in out:
            if (e["assay"] == t["assay"] and e["run_type"] == c["run_type"]
                    and _float(e["read_length"]) == c["read_length"]
                    and e["lab"] == r.get("lab", "") and e["platform"] == r.get("platform", "")
                    and e["depth_log2"][0] <= c["log2_depth"] <= e["depth_log2"][1]):
                hit = e
                break
        if hit is None:
            k = (t["assay"], c["run_type"], c["read_length"], r.get("lab", ""),
                 r.get("platform", ""))
            hit = extra.setdefault(k, {"assay": k[0], "assay_class": t["cls"], "run_type": k[1],
                                       "read_length": k[2], "lab": k[3], "platform": k[4],
                                       "depth_log2": [], "n_blind_targets": None,
                                       "n_train_rows": None, "weight": None, "n_syn": 0,
                                       "n_gated": 0, "_ld": []})
            hit["_ld"].append(c["log2_depth"])
        hit["n_syn"] += 1
        hit["n_gated"] += int(t["score"]["gated"])
        hit["n_nearest"] = hit.get("n_nearest", 0) + int(bool(t["score"]["nearest"]))
    for e in extra.values():
        ld = e.pop("_ld")
        e["depth_log2"] = [min(ld), max(ld)]
        cv = {"run_type": e["run_type"], "read_length": e["read_length"],
              "log2_depth": float(np.median(ld))}
        e["in_real_support"] = not in_support(e["assay_class"], cv, sup)
        out.append(e)
    for e in out:
        e["gated_share"] = e["n_gated"] / e["n_syn"] if e["n_syn"] else None
        e.setdefault("n_nearest", 0)
        e["nearest_settings"] = e["n_nearest"] > 0
    return out


def _diversity(ts, ref, assay, average, features, F, P):
    e = {"status": "report", "syn_logsd_peak": None, "real_logsd_peak": None,
         "syn_logsd_bg": None, "real_logsd_bg": None}
    if not average or not ts:
        return e
    full = np.concatenate([CM._eta(str(average), str(features), assay, c)[:n]
                           for c, n in zip(F["chroms"], F["lens"])]).astype(np.float64)
    ab = CM._blocks(full, F["valid"], RZ.BLOCK)
    pk, bg = ab >= np.quantile(ab, 0.95), ab <= np.median(ab)

    def lg(l1k):
        x = np.expm1(l1k.astype(np.float64))
        return [math.log(m) if m > 0 else float("nan") for m in (x[pk].mean(), x[bg].mean())]

    def sd(a):
        return float(np.std(a, ddof=1)) if a.shape[0] >= 2 else None

    s = np.array([lg(t["l1k"]) for t in ts])
    md = float(np.median([t["cov"]["log2_depth"] for t in ts]))
    ch = _corr_choice(ref, assay, md, None, P["corr_tol_log2"])
    e.update(syn_logsd_peak=sd(s[:, 0]), syn_logsd_bg=sd(s[:, 1]))
    if ch:
        r = np.array([lg(ref["l1k"][m]) for m in ch.values()])
        e.update(real_logsd_peak=sd(r[:, 0]), real_logsd_bg=sd(r[:, 1]))
    return e


def run(real_dir, syn_dir, features, exclude, calibration, out, chroms=("chr21",), seed=0,
        workers=1, average=None, allocation=None, count_model=None, effects=None, unwired=(),
        max_syn=0, expect_high_weight=8) -> dict:
    global _F
    t0 = time.time()
    real_dir, syn_dir, out = Path(real_dir), Path(syn_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    cal_path = Path(calibration)
    cal = json.loads(cal_path.read_text(encoding="utf-8"))
    P = dict(DEFAULT_INTERVAL, **cal["interval"])
    xids = CM._exclude_ids(str(exclude))
    if list(cal["chroms"]) != list(chroms) or cal["n_excluded_experiments"] != len(xids):
        raise ValueError(f"calibration {cal_path} is for chroms {cal['chroms']} and "
                         f"{cal['n_excluded_experiments']} fold experiments")
    rows = read_rows(real_dir, xids)
    hw, ncell = high_weight(rows)
    if expect_high_weight and len(hw) != expect_high_weight:
        raise AssertionError(f"high-weight assays: {len(hw)} ({hw}), expected {expect_high_weight}")
    by, base, views = _ref_rows(rows, P)
    g = defaultdict(list)
    for r in RZ.read_tsv(syn_dir / "measurements.tsv"):
        if not RZ.excluded(r, xids) and not _knob(r):
            g[r["assay"]].append(r)
    rng = np.random.default_rng(seed)
    srows = [r for a in sorted(g) for r in (RZ._sample(g[a], max_syn, rng) if max_syn else
                                            sorted(g[a], key=lambda r: r["measurement_id"]))]
    sby = {r["measurement_id"]: r for r in srows}
    base = [r for r in base if r["assay"] in g]
    bids = {r["measurement_id"] for r in base}
    views = [r for r in views if r.get("parent_measurement_id") in bids and _knob(r) == "depth"]
    sup = support(rows)
    vers = ref_versions(base + views, by)
    match = {r["measurement_id"]: depth_match(r, sby, sup, vers, P) for r in srows}
    levels = _levels(srows, sby, P, match)
    tasks = _thin_tasks(base, by, real_dir, levels, P)
    tasks.update({r["measurement_id"]: (RZ.counts_path(r, real_dir), []) for r in views})
    tasks.update(_thin_tasks(srows, sby, syn_dir, levels, P, "S:", own=True, match=match))
    _F = load_features(features, chroms)
    loaded = load_all(tasks, workers, seed)
    ref = build_reference([_rec(r, by, loaded) for r in base],
                          [_rec(r, by, loaded) for r in views], P, reg_from_json(cal["regression"]))
    vpath = real_dir / "covariates.json"
    vocab = json.loads(vpath.read_text(encoding="utf-8"))["vocab"] if vpath.exists() else {}
    tracks = []
    for r in srows:
        t = _rec(r, sby, loaded, "S:", match)
        t["score"] = score_track(t, ref, sup, levels, P)
        finish_corr({"_": [t["score"]]}, P)
        t["invalid"] = validity(t, vocab) + (["real_copy"] if t["sha1"] in ref["sha1"] else [])
        tracks.append(t)
    A = {}
    for a in sorted(g):
        ts = [t for t in tracks if t["assay"] == a]
        rule = assay_rule([t["score"] for t in ts], P["inflate"])
        gated = [t for t in ts if t["score"]["gated"]]
        corr = dict(rule[CORR], status=rule["_correlation"])
        if corr["status"] == "fail" and corr["value"] > corr["hi"]:
            corr["note"] = "above range: too close to the Average"
        elif corr["status"] == "fail" and corr["value"] < corr["lo"]:
            corr["note"] = "below range: signal destroyed"
        A[a] = {"n_syn": len(ts), "n_syn_gated": len(gated),
                "n_syn_extrapolated": len(ts) - len(gated),
                "n_syn_nearest": sum(bool(t["score"]["nearest"]) for t in gated),
                "n_real": len(ref["corr"].get(a, {})), "n_real_cells_train": ncell.get(a, 0),
                "high_weight": a in hw,
                "layers": {
                    "validity": {"status": "fail" if any(t["invalid"] for t in ts) else "pass",
                                 "invalid": sorted({b for t in ts for b in t["invalid"]})},
                    "marginals": {"status": rule["_marginals"],
                                  "stats": {k: rule[k] for k in MARG_LAYER + REPORT_STATS}},
                    "correlation": corr,
                    "diversity": _diversity(gated, ref, a, average, features, _F, P),
                    "count_model": {"status": "not run"}},
                "pass": False}
    alloc = json.loads(Path(allocation).read_text(encoding="utf-8")) if allocation else None
    n_gated = sum(t["score"]["gated"] for t in tracks)
    q = {"schema": "t412.qc2.v1", "git_sha": CM._git_sha(), "real": str(real_dir),
         "synthetic": str(syn_dir), "exclude": str(exclude), "n_excluded_experiments": len(xids),
         "chroms": list(chroms), "seed": seed, "nominal": NOMINAL,
         "calibration_file": str(cal_path),
         "calibration_sha256": hashlib.sha256(cal_path.read_bytes()).hexdigest(),
         "inflate": P["inflate"], "coverage_target": cal["tuning_cv"].get("coverage_target"),
         "levels": levels, "high_weight": hw, "assays": A,
         "cells": _cells(tracks, alloc, sup),
         "ungated_share": 1 - n_gated / len(tracks) if tracks else None,
         "nearest_share": (sum(bool(t["score"]["nearest"]) for t in tracks) / len(tracks)
                           if tracks else None),
         "nearest_axes": dict(Counter(x for t in tracks for x in t["score"]["nearest"])),
         "effects": {}, "calibration": {"qc2": cal["calibration"]["status"],
                                        "count_model": "not run", "effects": "not run"},
         "gate": {}}
    cm = json.loads(Path(count_model).read_text(encoding="utf-8")) if count_model else None
    ef = json.loads(Path(effects).read_text(encoding="utf-8")) if effects else None
    apply_gate(q, cm, ef, unwired)
    q["seconds"] = round(time.time() - t0, 1)
    q = CM._jsonable(q)
    (out / "qc2.json").write_text(json.dumps(q, indent=1), encoding="utf-8")
    write_tracks(out / "qc2_tracks.tsv", tracks, P["inflate"])
    (out / "QC2.md").write_text(qc2_markdown(q), encoding="utf-8")
    return q


def write_tracks(path, tracks, inflate):
    cols = ["measurement_id", "assay", "assay_class", "cell", "log2_depth", "read_length",
            "run_type", "gated", "reason", "nearest", "match_rate", "invalid"]
    for k in GATE_STATS + REPORT_STATS:
        cols += [k, f"{k}_lo", f"{k}_hi", f"{k}_in"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for t in tracks:
            c, s = t["cov"], t["score"]
            row = [t["mid"], t["assay"], t["cls"], t["cell"], f"{c['log2_depth']:.4f}",
                   f"{c['read_length']:g}", c["run_type"], int(s["gated"]), s["reason"],
                   ",".join(s["nearest"]), f"{t.get('match_rate', 1.0):g}", ",".join(t["invalid"])]
            for k in GATE_STATS + REPORT_STATS:
                e = s["stats"].get(k)
                if e is None:
                    row += ["", "", "", ""]
                    continue
                lo, hi = bounds(e, _fi(inflate, k))
                i = inside(e, _fi(inflate, k))
                row += [f"{e['value']:.6g}", f"{lo:.6g}", f"{hi:.6g}", "" if i is None else int(i)]
            w.writerow(row)


# ----------------------------------------------------------------------------- gate

def component_status(eff: dict, comp: str) -> str:
    """fail if any of its effects keys fails; else not run / not testable / pass."""
    sts = [eff.get(k, "not run") for k in COMPONENTS[comp]]
    if "fail" in sts:
        return "fail"
    if "not run" in sts:
        return "not run"
    if "not testable" in sts:
        return "not testable"
    return "pass"


def apply_gate(q: dict, cm=None, ef=None, unwired=()) -> dict:
    """Fill count_model, effects, calibration, assay `pass` and `gate` of a qc2 dict (in place)."""
    unwired = [u for u in unwired if u]
    for a, e in q["assays"].items():
        L = e["layers"]
        L["count_model"]["status"] = (cm["assays"].get(a, {}).get("status", "not run")
                                      if cm else "not run")
        e["pass"] = (all(L[k]["status"] == "pass" for k in ("validity", "marginals",
                                                            "correlation"))
                     and L["count_model"]["status"] in ("pass", "not run"))
    q["effects"] = {k: (ef["covariates"].get(k, {}).get("status", "not run") if ef else "not run")
                    for k in EFFECT_KEYS}
    q["calibration"]["count_model"] = cm["calibration"]["status"] if cm else "not run"
    q["calibration"]["effects"] = ef["calibration"]["status"] if ef else "not run"
    hw = q["high_weight"]
    layers = ("validity", "marginals", "correlation", "count_model")
    failing = [a for a in hw if a in q["assays"]
               and any(q["assays"][a]["layers"][k]["status"] == "fail" for k in layers)]
    not_run = [a for a in hw if a in q["assays"]
               and any(q["assays"][a]["layers"][k]["status"] == "not run" for k in layers)]
    missing = [a for a in hw if q["assays"].get(a, {}).get("n_syn_gated", 0) < MIN_GATED]
    short = [c for c in q["cells"] if c.get("in_real_support") and c["n_syn"]
             and c["gated_share"] < MIN_SHARE]
    wired = [c for c in COMPONENTS if c not in unwired]
    comp = {c: component_status(q["effects"], c) for c in wired}
    failed = [c for c in wired if comp[c] == "fail"]
    untested = [c for c in wired if comp[c] == "not testable"]
    cal = q["calibration"]
    if any(v in ("too strict", "too lax", "not measurable") for v in cal.values()):
        st = "uncalibrated"
    elif ("not run" in cal.values() or not_run or missing or short
          or any(comp[c] == "not run" for c in wired)):
        st = "incomplete"
    elif not failing and not failed:
        st = "pass"
    else:
        st = "fail"
    q["gate"] = {"status": st, "failing_assays": failing, "missing_high_weight": missing,
                 "short_cells": [{k: c.get(k) for k in ("assay", "run_type", "read_length", "lab",
                                                        "platform", "gated_share")}
                                 for c in short],
                 "failed_components": failed, "untested_components": untested,
                 "not_run_assays": not_run, "unwired": unwired, "components": comp}
    return q


def tail_lines(q) -> list:
    """The four last lines of QC2.md."""
    cal = q["calibration"]
    bad = [s for s in (cal["qc2"], cal["count_model"], cal["effects"])
           if s in ("too strict", "too lax", "not measurable")]
    hw = q["high_weight"]
    n_ext = sum(1 for c in q["cells"] if not c.get("in_real_support"))
    return [f"Ungated share: {_f(q['ungated_share'])} ({n_ext} extrapolation cells)",
            f"Calibration: {bad[0] if bad else 'calibrated'} (qc2 {cal['qc2']}, count model "
            f"{cal['count_model']}, effects {cal['effects']})",
            f"Assays passing: {sum(q['assays'].get(a, {}).get('pass', False) for a in hw)} of "
            f"{len(hw)} high-weight; {sum(e['pass'] for e in q['assays'].values())} of "
            f"{len(q['assays'])} all",
            f"Gate: {q['gate']['status']}"]


def qc2_markdown(q) -> str:
    L = ["# QC v2", "",
         f"Synthetic `{q['synthetic']}` against real `{q['real']}` (uniform layer, fold of "
         f"{q['n_excluded_experiments']} experiments excluded), chromosomes "
         f"{', '.join(q['chroms'])}, seed {q['seed']}, calibration `{q['calibration_file']}` "
         f"(per-track coverage {q.get('coverage_target')}).", "",
         "| assay | high-weight | syn | gated | validity | marginals | correlation | count model "
         "| pass |", "|---|---|---|---|---|---|---|---|---|"]
    for a, e in q["assays"].items():
        ly = e["layers"]
        L.append(f"| {a} | {'yes' if e['high_weight'] else 'no'} | {e['n_syn']} | "
                 f"{e['n_syn_gated']} | {ly['validity']['status']} | "
                 f"{ly['marginals']['status']} | {ly['correlation']['status']} | "
                 f"{ly['count_model']['status']} | {'pass' if e['pass'] else 'fail'} |")
    L += ["", "| assay | statistic | ref | n | k_in | need | status | median | interval |",
          "|---|---|---|---|---|---|---|---|---|"]
    for a, e in q["assays"].items():
        st = dict(e["layers"]["marginals"]["stats"], **{CORR: e["layers"]["correlation"]})
        for k in GATE_STATS + REPORT_STATS:
            s = st[k]
            L.append(f"| {a} | {k} | {s.get('ref')} | {s['n']} | {s['k_in']} | {s['need']} | "
                     f"{s['status']} | {_f(s['value'], 4)} | [{_f(s['lo'], 4)}, "
                     f"{_f(s['hi'], 4)}] |")
    L += ["", "| assay | syn peak log SD | real peak log SD | syn background log SD | "
          "real background log SD |", "|---|---|---|---|---|"]
    for a, e in q["assays"].items():
        d = e["layers"]["diversity"]
        L.append(f"| {a} | {_f(d['syn_logsd_peak'])} | {_f(d['real_logsd_peak'])} | "
                 f"{_f(d['syn_logsd_bg'])} | {_f(d['real_logsd_bg'])} |")
    L += ["", "| cell (assay, run type, read length, lab, platform) | support | syn | gated "
          "share | checked by nearest settings |", "|---|---|---|---|---|"]
    for c in q["cells"]:
        L.append(f"| {c['assay']}, {c['run_type']}, {c['read_length']}, {c['lab']}, "
                 f"{c['platform']} | {'in' if c.get('in_real_support') else 'extrapolation'} | "
                 f"{c['n_syn']} | {_f(c['gated_share'])} | "
                 f"{'nearest settings' if c.get('nearest_settings') else 'exact'} |")
    g = q["gate"]
    L += ["", f"Effects: {', '.join(f'{k} {v}' for k, v in q['effects'].items())}.",
          f"Gate detail: failing assays {g['failing_assays'] or 'none'}; missing high-weight "
          f"{g['missing_high_weight'] or 'none'}; short cells {len(g['short_cells'])}; failed "
          f"components {g['failed_components'] or 'none'}; untested components "
          f"{g['untested_components'] or 'none'}; unwired {g['unwired'] or 'none'}.",
          f"Nearest settings (D27): {_f(q.get('nearest_share'))} of tracks gated against real "
          f"tracks at the nearest settings ({sum(1 for c in q['cells'] if c.get('nearest_settings'))}"
          f" cells; relaxed axes {q.get('nearest_axes') or 'none'}).", ""]
    return "\n".join(L + tail_lines(q)) + "\n"


def gate_cmd(qc2_path, count_model=None, effects=None, unwired=(), md=None) -> str:
    """Recompute the gate of a qc2.json; rewrite it and the last three lines of QC2.md."""
    qp = Path(qc2_path)
    q = json.loads(qp.read_text(encoding="utf-8"))
    cm = json.loads(Path(count_model).read_text(encoding="utf-8")) if count_model else None
    ef = json.loads(Path(effects).read_text(encoding="utf-8")) if effects else None
    apply_gate(q, cm, ef, unwired)
    qp.write_text(json.dumps(CM._jsonable(q), indent=1), encoding="utf-8")
    mdp = Path(md) if md else qp.parent / "QC2.md"
    lines = mdp.read_text(encoding="utf-8").splitlines()[:-3] if mdp.exists() \
        else [tail_lines(q)[0]]
    mdp.write_text("\n".join(lines + tail_lines(q)[1:]) + "\n", encoding="utf-8")
    return q["gate"]["status"]


# ----------------------------------------------------------------------------- CLI

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    workers = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    for name in ("calibrate", "run"):
        p = sub.add_parser(name)
        p.add_argument("--real", required=True)
        p.add_argument("--features", required=True)
        p.add_argument("--exclude", required=True)
        p.add_argument("--out", required=True)
        p.add_argument("--chroms", default="chr21")
        p.add_argument("--seed", type=int, default=0)
        p.add_argument("--workers", type=int, default=workers)
        p.add_argument("--expect-high-weight", type=int, default=8, help="0 disables the check")
        if name == "run":
            p.add_argument("--synthetic", required=True)
            p.add_argument("--calibration", required=True)
            p.add_argument("--average", default=None)
            p.add_argument("--allocation", default=None)
            p.add_argument("--count-model", default=None)
            p.add_argument("--effects", default=None)
            p.add_argument("--unwired", default="")
            p.add_argument("--max-syn", type=int, default=0, help="0 = every base row")
    g = sub.add_parser("gate")
    g.add_argument("--qc2", required=True)
    g.add_argument("--count-model", default=None)
    g.add_argument("--effects", default=None)
    g.add_argument("--unwired", default="")
    g.add_argument("--md", default=None)
    a = ap.parse_args(argv)
    if a.cmd == "gate":
        st = gate_cmd(a.qc2, a.count_model, a.effects, a.unwired.split(","), a.md)
        print(f"Gate: {st}")
        return 0 if st == "pass" else 1
    chroms = tuple(c for c in a.chroms.split(",") if c)
    if a.cmd == "calibrate":
        res = calibrate(a.real, a.features, a.exclude, a.out, chroms, a.seed, a.workers,
                        a.expect_high_weight)
        print(f"Calibration: {res['calibration']['status']}")
        return 0
    q = run(a.real, a.synthetic, a.features, a.exclude, a.calibration, a.out, chroms, a.seed,
            a.workers, a.average, a.allocation, a.count_model, a.effects,
            a.unwired.split(","), a.max_syn, a.expect_high_weight)
    print(f"Gate: {q['gate']['status']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
