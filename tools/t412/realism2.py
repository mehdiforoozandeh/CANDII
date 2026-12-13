"""QC v2: realism check of a synthetic tables dir, set-level rule (plan_v6 C13s; D11, D27, D30).

    python tools/t412/realism2.py calibrate --real <tables dir> --features <h5> \
        --exclude tools/t412/pefold_exclude.txt --out <dir> [--chroms chr21] [--seed 0] \
        [--workers N]
        -> <out>/qc2_calibration.json, <out>/CALIBRATION.md
    python tools/t412/realism2.py run --real <tables dir> --synthetic <tables dir> \
        --features <h5> --exclude <txt> --calibration qc2_calibration.json --out <dir> \
        [--average <h5>] [--allocation allocation.json] [--count-model countmodel.json] \
        [--effects effects.json] [--unwired depth,...]
        -> <out>/qc2.json, <out>/qc2_tracks.tsv, <out>/QC2.md
    python tools/t412/realism2.py refloor --calibration qc2_calibration.json --out <dir>
        -> <dir>/qc2_calibration.json, <dir>/CALIBRATION.md with the D37 floor quantile
    python tools/t412/realism2.py gate --qc2 <out>/qc2.json --count-model countmodel.json \
        --effects effects.json [--unwired ...]
        -> rewrites qc2.json and the last three lines of QC2.md; exit 0 only on `Gate: pass`

Real rows: the uniform layer only (A6), every fold experiment removed (rule of
`common.load_rows`), never opened. Reference tracks: `in_eic = train`, unit `pooled`, base rows
(one per cell). Scored synthetic tracks: base rows (`arm_knob` empty) of the synthetic table.

Rule (D30, PI 2026-12-10: real data must pass at 0.90; the synthetic and real distributions of
each measurement must not be meaningfully different). Per assay, the SET of synthetic tracks is
compared with the SET of real training tracks:

  set depth   Every track of both sets is thinned (each read kept with a fixed probability,
              Binomial per bin) to one log2 depth L = min(L0, floor(min synthetic depth)), on a
              0.25 log2 grid; L0 = the 10 % quantile of the assay's real training depths, floored
              to the grid. Real tracks shallower than L leave the real set (about 10 %).
  measurement Per track, at depth L, the 11 gate statistics: acf at 25 bp, 100 bp, 1 kb, 10 kb,
              100 kb; top1_share; gc_slope; map_slope (`realism.track_stats`); Wasserstein-1 of
              log1p CPM at 25 bp and at 1 kb and Pearson of log1p CPM at 1 kb, each the median
              over the real tracks of other cells (a real track: over the other real tracks).
              These three are relational: in every split of the null below they are recomputed
              from the pooled pair matrix against that split's real side, so the test statistic
              is a function of the pooled tracks only (a fixed reference set would otherwise make
              real tracks look farther apart than a fresh draw).
  test        Per statistic, the distance between the two sets is the Wasserstein-1 between the
              empirical distributions of their per-track values (it sees a shift and a change of
              spread, in the statistic's own units). The null is the real-vs-real variation at the
              same set sizes: the pooled tracks are split at random into two sets of sizes m and
              n (2000 splits, or every split when there are fewer), and the observed split is one
              of them. The p value of a statistic is the share of splits at least as far apart.
              Over the 11 statistics, a single-step min-p adjustment (Westfall-Young) holds the
              chance that a real set fails ANY statistic at alpha (0.10, nominal pass 0.90).
              A statistic fails when its adjusted p <= alpha. Exchangeable real sets pass at
              >= 1 - alpha for every m and n, so the rate does not depend on the number of
              reference cells (the cause of the per-track rule's failure, C13r).
  testable    A set whose most extreme split still has adjusted p > alpha cannot fail (e.g. one
              track against 15); its statistics are "not run".
  floor (D36) A statistic fails only when it is significant AND its effect size (set distance /
              the 5-95 % range of the real per-track values) exceeds the statistic's floor: the
              0.95 quantile of the effect over a batch of held-out real-vs-real sets. The floor
              is fixed in `calibrate` from real sets only; `run` and `gate` only read it.
  gate (D36)  A synthetic set passes when at most 2 high-weight assays fail (any layer) and no
              wired covariate-effect component fails ("<=2 of 8 + floor"). `calibrate` reports
              the bar's pass rate on a third batch of held-out real sets (one per assay per
              draw), apart from the floor batch, and its power on wrong-assay real sets.
  refloor     (D37) The floor quantile is chosen by a real-only rule: over FLOOR_Q_GRID, the
              quantile at which real 8-assay sets of the tuning batch (the training batch: real
              draws apart from the floor and gate-test batches) pass closest to 0.90; a tie goes
              to the lowest quantile (equal real pass, most power). The gate-test batch only
              confirms it. Read from a calibration json's stored events; no track is reloaded.

Layers per assay: validity (integer, non-negative, finite counts; full chromosome length;
vocabulary; run type, read length, depth, dedup, MAPQ well formed; no byte copy of a real track);
marginals (8 structure statistics + 2 Wasserstein-1); correlation; diversity (report); count model
(copied from `noisefit.py check`). Gated synthetic track: inside the class's real support, with
run type and read length relaxed to the nearest real settings (D27) and depth above the class
range thinned down (flagged `nearest`); a track below the class depth range stays ungated.

`calibrate`: phase 1 uses training rows only. Held-out real sets: for each assay with >= 10
training cells (D11), 25 random sets of k = min(16, n // 2) cells are held out and tested as a
"synthetic" set against the other cells; `tune` sets alpha from a small grid to the value whose
training pass rate is closest to 0.90. Power: sets of real tracks of ANOTHER gated assay, tested
against an assay's real set, must fail. Phase 2, after tuning, loads the `in_eic = val` pooled
base tracks and tests each assay's val set once against the full training set. The status is
the band verdict [0.80, 0.97] of the pass rate over all testable held-out real sets.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import multiprocessing as mp
import os
import sys
import time
import warnings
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
MARG_SCALAR = ("zero_frac",) + tuple(RZ.QUANTS)
CORR = "pearson_log1p_cpm_1kb"
GATE_STATS = STRUCT + MARG_GATE + (CORR,)
MARG_LAYER = STRUCT + MARG_GATE
REPORT_STATS = MARG_SCALAR
VALUE_STATS = GATE_STATS + REPORT_STATS
DEFAULT_RULE = {"alpha": ALPHA, "alpha_grid": [0.05, 0.075, 0.10, 0.125, 0.15],
                "perms": 2000, "depth_quantile": 0.10, "grid_log2": 0.25, "max_set": MIN_GATED,
                "draws": 25, "power_draws": 3, "ref_unit": "pooled",
                "floor_q": 0.95, "floor_draws": 50, "gate_draws": 100, "wrong_sets": 1000}
MAX_HW_FAIL = 2                                      # D36: a set passes with <= 2 failing HW assays
GATE_RULE = "<=2 of 8 + floor"
FLOOR_Q_GRID = tuple(round(0.05 * i, 2) for i in range(20)) + (0.99,)   # D37 search grid
FLOOR_TARGET = 0.90                                  # D37: real 8-assay pass closest to this
SCALE_RULE = "real 5-95 % range"                     # effect = set distance / this real-only scale
COMPONENTS = {"depth": ("depth0.50", "depth0.25", "depth0.125"), "dedup": ("nodedup",),
              "mapq": ("mapq0",), "readlen": ("readlen",)}
EFFECT_KEYS = ("depth0.50", "depth0.25", "depth0.125", "nodedup", "mapq0", "readlen", "runtype")
VOCAB_FIELDS = ("pipeline", "pipeline_version", "lab", "platform", "antibody")
RUN_TYPES = ("single-ended", "paired-ended")

_F: dict = {}
_SEED = 0


# ----------------------------------------------------------------------------- small math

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


def _q(vals, q) -> float:
    a = np.asarray([v for v in vals if v is not None and np.isfinite(v)], float)
    return float(np.quantile(a, q)) if a.size else float("nan")


def _float(s) -> float:
    try:
        return float(s)
    except (TypeError, ValueError):
        return float("nan")


def floor_grid(x: float, g: float = 0.25) -> float:
    """x floored to the grid of step g (4 decimals)."""
    return round(math.floor(x / g + 1e-9) * g, 4)


def base_level(lds, q: float = 0.10, g: float = 0.25) -> float | None:
    """L0 of an assay: the q quantile of its real training log2 depths, floored to the grid."""
    a = [x for x in lds if np.isfinite(x)]
    return floor_grid(float(np.quantile(a, q)), g) if a else None


def set_level(L0, set_lds, g: float = 0.25) -> float | None:
    """Common log2 depth of one comparison: min(L0, the shallowest set track floored)."""
    a = [x for x in set_lds if np.isfinite(x)]
    if L0 is None or not a:
        return None
    return min(L0, floor_grid(min(a), g))


def _rel_values(Dm: np.ndarray, M: np.ndarray) -> np.ndarray:
    """Per split (rows of M, True = set side) and track: the median of Dm[i, j] over the real
    side j (NaN pairs left out: itself and same-cell pairs). Missing -> the split's median."""
    Z = np.where(~M[:, None, :], Dm[None, :, :], np.nan)
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        V = np.nanmedian(Z, axis=2)
        fill = np.nanmedian(V, axis=1, keepdims=True)
    return np.where(np.isfinite(V), V, fill)


def set_test(X, m: int, rel: dict | None = None, perms: int = 2000, seed=0) -> dict:
    """Two-sample test of every statistic (columns of X, N x K) between the set (rows < m) and
    the real set (rows >= m). Distance: Wasserstein-1 between the two empirical distributions of
    a column. Null: splits of the pooled rows into sets of sizes m and n = N - m (every split when
    there are at most perms + 1, else the observed split + `perms` random ones). A relational
    column k (rel[k] = N x N pair matrix, NaN on the diagonal and same-cell pairs) is recomputed
    per split as each track's median over the real side, so the statistic is a function of the
    pooled tracks only and the test is exact under exchangeability. p_k = share of splits whose
    distance is >= the observed one; p_adj_k = share of splits whose min over statistics of p is
    <= p_k (single-step min-p). A real row with an undefined intrinsic value is left out of that
    column; an undefined value in the set makes the column fail (p = p_adj = 0); a column with
    fewer than MIN_REF real values is not run (NaN). `floor` = the smallest adjusted p any split
    reaches: the set can fail only when floor <= alpha."""
    X = np.atleast_2d(np.asarray(X, float))
    rel = rel or {}
    N, K = X.shape
    n = N - m
    total = math.comb(N, m)
    if total <= perms + 1:
        M = np.zeros((total, N), bool)
        for i, c in enumerate(itertools.combinations(range(N), m)):
            M[i, list(c)] = True                  # row 0 = (0..m-1) = the observed split
        exact = True
    else:
        rng = np.random.default_rng([int(s) for s in np.atleast_1d(seed)] + [m, n])
        M = np.zeros((perms + 1, N), bool)
        M[0, :m] = True
        for i in range(1, perms + 1):
            M[i, rng.choice(N, m, replace=False)] = True
        exact = False
    A = M.shape[0]
    D = np.full((A, K), np.nan)
    bad = np.zeros(K, bool)
    for k in range(K):
        if k in rel:
            V = _rel_values(np.asarray(rel[k], float), M)
            if not np.isfinite(V[0, :m]).all():
                bad[k] = True
                continue
            if n < MIN_REF:
                continue
            Mk = M
        else:
            col = X[:, k]
            if not np.isfinite(col[:m]).all():
                bad[k] = True
                continue
            ok = np.isfinite(col)
            if ok[m:].sum() < MIN_REF:
                continue
            V, Mk = np.broadcast_to(col[ok], (A, int(ok.sum()))), M[:, ok]
        o = np.argsort(V, axis=1, kind="stable")
        x = np.take_along_axis(V, o, 1)
        Ms = np.take_along_axis(Mk, o, 1)
        cs, cr = np.cumsum(Ms, 1), np.cumsum(~Ms, 1)
        with np.errstate(divide="ignore", invalid="ignore"):
            F = cs / cs[:, -1:] - cr / cr[:, -1:]
            d = np.sum(np.abs(F[:, :-1]) * np.diff(x, axis=1), 1)
        D[:, k] = np.nan_to_num(d, nan=0.0)
    run = np.isfinite(D[0])
    p = np.ones((A, K))
    for k in np.flatnonzero(run):
        d = D[:, k]
        tol = 1e-12 * max(1.0, float(np.max(np.abs(d))))
        s = np.sort(d)
        p[:, k] = (A - np.searchsorted(s, d - tol, side="left")) / A
    minp = p[:, run].min(1) if run.any() else np.ones(A)
    sm = np.sort(minp)

    def adj(v):
        return float(np.searchsorted(sm, v + 1e-12, side="right") / A)

    p_obs = np.where(run, p[0], np.nan)
    p_adj = np.array([adj(p[0, k]) if run[k] else float("nan") for k in range(K)])
    p_obs[bad], p_adj[bad] = 0.0, 0.0
    return {"d": np.where(run, D[0], np.nan), "p": p_obs, "p_adj": p_adj,
            "floor": adj(sm[0]) if run.any() else 1.0, "n_splits": A, "exact": exact,
            "m": m, "n": n}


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
    range is moved to the nearest end. A depth outside the class range gives reason "depth"."""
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


def gating(row, by, sup) -> dict:
    """{"gated", "reason", "nearest"} of a scored track. Run type and read length are relaxed to
    the nearest real settings (D27); a track deeper than the class range is thinned to the set
    depth like every other track (flag "depth"); a track shallower than it stays ungated."""
    c = covs(row, by)
    cls = row.get("assay_class", "")
    _, relaxed, reason = nearest_cov(cls, c, sup)
    if reason == "depth":
        ld = sup[cls]["log2_depth"]
        if ld is not None and np.isfinite(c["log2_depth"]) and c["log2_depth"] > ld[1]:
            reason, relaxed = "", relaxed + ["depth"]
    return {"gated": not reason, "reason": reason, "nearest": relaxed if not reason else []}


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


def _at(s: dict) -> dict:
    """The per-track record at one depth: structure statistics, quantile vectors of log1p CPM at
    25 bp and 1 kb, log1p CPM at 1 kb, and the report scalars."""
    return {"struct": {k: s[k] for k in STRUCT},
            "q25": qfun((np.log1p(s["ecdf25"][0]), s["ecdf25"][1])),
            "q1k": qfun((np.log1p(s["ecdf1k"][0]), s["ecdf1k"][1])),
            "l1k": s["l1k"].astype(np.float32), **{k: s[k] for k in MARG_SCALAR}}


def _work(task):
    key, path, thin = task
    x, len_ok = load_track(path, _F)
    finite = bool(np.isfinite(x).all())
    x = np.where(np.isfinite(x), x, 0.0)
    val = {"length": len_ok, "finite": finite, "nonneg": bool((x >= 0).all()),
           "integer": bool(np.all(x == np.round(x)))}
    x = np.maximum(x, 0.0)
    rec = {"valid": val, "sha1": hashlib.sha1(np.ascontiguousarray(x).tobytes()).hexdigest(),
           "thin": {}}
    xi = np.round(x).astype(np.int64)
    for L, p in thin:
        if p >= 1.0 - 1e-12:
            y = x
        else:
            rng = np.random.default_rng([_SEED, zlib.crc32(key.encode()), int(round(L * 1e4))])
            y = rng.binomial(xi, min(max(p, 0.0), 1.0)).astype(np.float64)
        rec["thin"][L] = _at(RZ.track_stats(y, _F))
    return key, rec


def load_all(tasks: dict, workers: int, seed: int) -> dict:
    """tasks: key -> (path, [(log2 depth L, keep probability)]). Returns key -> record."""
    global _SEED
    _SEED = seed
    items = [(k,) + tuple(v) for k, v in sorted(tasks.items())]
    if workers > 1 and len(items) > 1:
        with mp.get_context("fork").Pool(workers) as pool:
            return dict(pool.map(_work, items, chunksize=1))
    return dict(map(_work, items))


def thin_tasks(needs: dict, rows: dict, by: dict, root, tag: str = "") -> dict:
    """needs: measurement id -> set of log2 depths L; rows: id -> row. One task per track that
    thins it to every L (keep probability 2^(L - its log2 depth), 1 at or above)."""
    out = {}
    for mid, Ls in needs.items():
        r = rows[mid]
        ld = covs(r, by)["log2_depth"]
        out[tag + mid] = (RZ.counts_path(r, root),
                          [(L, min(1.0, 2.0 ** (L - ld))) for L in sorted(Ls)])
    return out


# ----------------------------------------------------------------------------- set values

REL = {"w1_log1p_cpm_25bp": "q25", "w1_log1p_cpm_1kb": "q1k", CORR: "l1k"}


def _dist(name, a, b) -> float:
    if name == CORR:
        return CM._pearson(a["l1k"].astype(np.float64), b["l1k"].astype(np.float64))
    return w1_q(a[REL[name]], b[REL[name]])


def pool_values(T: list, m: int, cache: dict) -> tuple:
    """T: (key, cell, record at the set depth) of the set (first m) then the real set. Returns
    (X, rel): X (N x len(VALUE_STATS)) holds the intrinsic statistics and, for the observed split,
    the relational ones (Wasserstein-1 at 25 bp and 1 kb, Pearson at 1 kb: median over the real
    tracks of other cells, never itself); rel maps the column of each relational gate statistic
    to its N x N pair matrix (NaN on the diagonal and same-cell pairs). Pairs are cached by
    (statistic, key) pairs; keys carry the depth."""
    N = len(T)
    X = np.full((N, len(VALUE_STATS)), np.nan)
    rel = {}
    for i, (_, _, a) in enumerate(T):
        X[i, :len(STRUCT)] = [a["struct"][k] for k in STRUCT]
        X[i, len(GATE_STATS):] = [a[k] for k in MARG_SCALAR]
    real = np.arange(N) >= m
    for name in REL:
        c = VALUE_STATS.index(name)
        Dm = np.full((N, N), np.nan)
        for i in range(N):
            for j in range(i + 1, N):
                (ki, ci, ai), (kj, cj, aj) = T[i], T[j]
                if ci == cj:
                    continue
                key = ((name, ki), (name, kj)) if ki <= kj else ((name, kj), (name, ki))
                if key not in cache:
                    cache[key] = _dist(name, ai, aj)
                Dm[i, j] = Dm[j, i] = cache[key]
        rel[c] = Dm
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            X[:, c] = np.nanmedian(np.where(real[None, :], Dm, np.nan), axis=1)
    return X, rel


def evaluate(S, R, cache, P, seed) -> dict:
    """Set test of the gate statistics of S against R (lists of (key, cell, record)). Keys must
    be unique per depth (the caller appends the depth). Returns {"vs", "vr", "test"}."""
    m = len(S)
    X, rel = pool_values(list(S) + list(R), m, cache)
    kg = len(GATE_STATS)
    t = set_test(X[:, :kg], m, rel, P["perms"], seed)
    return {"vs": X[:m], "vr": X[m:], "test": t}


def verdict(test: dict, alpha: float) -> dict:
    """Pass of a set at alpha: testable (floor <= alpha) and every run statistic with adjusted
    p > alpha. Also the unadjusted per-statistic pass (p > alpha)."""
    pa, p = np.asarray(test["p_adj"], float), np.asarray(test["p"], float)
    run = np.isfinite(pa)
    testable = bool(test["floor"] <= alpha + 1e-12) and bool(run.any())
    return {"testable": testable,
            "pass": bool(testable and np.all(pa[run] > alpha + 1e-12)),
            "stat_pass": {k: (bool(p[i] > alpha + 1e-12) if np.isfinite(p[i]) else None)
                          for i, k in enumerate(GATE_STATS[:p.size])}}


# ----------------------------------------------------------------------------- effect floor (D36)

def real_scale(vr) -> float:
    """The real-only scale of one statistic: the 5-95 % range of the real per-track values."""
    return _q(vr, 0.95) - _q(vr, 0.05)


def effect_size(d, scale) -> float:
    """Set distance in units of the real scale. An undefined distance (an undefined synthetic
    value) or a zero scale with a positive distance is +inf (it clears every floor); a finite
    distance with an undefined scale is NaN (also treated as clearing the floor)."""
    d = float("nan") if d is None else float(d)
    sc = float("nan") if scale is None else float(scale)
    if not np.isfinite(d):
        return float("inf")
    if not np.isfinite(sc):
        return float("nan")
    if sc <= 0:
        return float("inf") if d > 0 else 0.0
    return d / sc


def set_effects(res) -> np.ndarray:
    """Effect size of every gate statistic of an `evaluate` result (scale from its real side);
    NaN for a statistic that was not run."""
    t = res["test"]
    out = np.full(len(GATE_STATS), np.nan)
    for i in range(len(GATE_STATS)):
        if np.isfinite(t["p_adj"][i]):
            out[i] = effect_size(t["d"][i], real_scale(res["vr"][:, i]))
    return out


def floor_fail(p_adj, effect, set_floor, alpha, floors) -> dict:
    """D36 verdict of one assay set: a statistic fails when its adjusted p <= alpha AND its effect
    exceeds the floor of that statistic (an undefined effect counts as exceeding; floors None:
    significance alone). The set fails when it is testable and any statistic fails. Returns
    testable, fail, fail_stats, fail_sig_only (significant but under the floor)."""
    pa = np.asarray([np.nan if x is None else x for x in p_adj], float)
    ef = np.asarray([np.nan if x is None else x for x in effect], float)
    run = np.isfinite(pa)
    testable = bool(set_floor <= alpha + 1e-12) and bool(run.any())
    fs, so = [], []
    for i, k in enumerate(GATE_STATS):
        if not (run[i] and pa[i] <= alpha + 1e-12):
            continue
        fl = None if floors is None else floors.get(k)
        (fs if fl is None or not ef[i] <= fl else so).append(k)
    return {"testable": testable, "fail": bool(testable and fs), "fail_stats": fs,
            "fail_sig_only": so}


def compute_floor(evs, q: float) -> dict:
    """Per gate statistic: the q quantile of the effect size over real-vs-real sets (finite
    effects only). evs: records with "effect" lists in GATE_STATS order."""
    out = {}
    for i, k in enumerate(GATE_STATS):
        v = [e["effect"][i] for e in evs
             if e["effect"][i] is not None and np.isfinite(e["effect"][i])]
        out[k] = {"floor": float(np.quantile(v, q)) if v else None, "n": len(v),
                  "median": float(np.median(v)) if v else None}
    return out


def floors_of(fb) -> dict | None:
    """stat -> floor value of a floor block (None when there is no usable floor)."""
    if not fb or not fb.get("stats"):
        return None
    return {k: v["floor"] for k, v in fb["stats"].items() if v.get("floor") is not None}


# ----------------------------------------------------------------------------- calibrate

def _ref_base(rows, P):
    by = {r["measurement_id"]: r for r in rows}
    base = [r for r in rows if r.get("in_eic") == "train" and r.get("unit") == P["ref_unit"]
            and not _knob(r)]
    return by, base


def _status(rate) -> str:
    """Band verdict of a pass rate; "not measurable" when the rate could not be measured (a
    missing rate is never read as a verdict)."""
    if rate is None or not np.isfinite(rate):
        return "not measurable"
    return "too strict" if rate < BAND[0] else ("too lax" if rate > BAND[1] else "calibrated")


def binom_se(p, n):
    """Binomial standard error of a share."""
    return None if p is None or not n else math.sqrt(p * (1 - p) / n)


def _ev_record(ev, res) -> dict:
    """Event record. Every kind carries `effect` (list in GATE_STATS order; inf -> 1e9). The
    floor and gate-test kinds are compact (p_adj as a list, no unadjusted p) to keep the
    calibration json under 1 MB."""
    t = res["test"]

    def rd(x):
        if np.isposinf(x):
            return 1e9
        return None if not np.isfinite(x) else round(float(x), 5)

    eff = [rd(x) for x in set_effects(res)]
    base = {"kind": ev["kind"], "assay": ev["assay"], "from": ev.get("from", ev["assay"]),
            "m": t["m"], "n": t["n"], "L": ev["L"], "floor": round(float(t["floor"]), 5)}
    if ev["kind"] in ("floor", "gate"):
        return dict(base, draw=ev.get("draw"), p_adj=[rd(x) for x in t["p_adj"]], effect=eff)
    return dict(base, n_splits=t["n_splits"],
                p={k: rd(t["p"][i]) for i, k in enumerate(GATE_STATS)},
                p_adj={k: rd(t["p_adj"][i]) for i, k in enumerate(GATE_STATS)}, effect=eff)


def _pa_list(e) -> list:
    pa = e["p_adj"]
    return [pa[k] for k in GATE_STATS] if isinstance(pa, dict) else list(pa)


def _floor_rec(e, alpha, floors) -> dict:
    return floor_fail(_pa_list(e), e["effect"], e["floor"], alpha, floors)


def _verdict_rec(e, alpha) -> dict:
    pa = [np.nan if e["p_adj"][k] is None else e["p_adj"][k] for k in GATE_STATS]
    p = [np.nan if e["p"][k] is None else e["p"][k] for k in GATE_STATS]
    return verdict({"p_adj": pa, "p": p, "floor": e["floor"]}, alpha)


def summarize(evs, alpha) -> dict:
    """Pass rate of the testable sets (with binomial and per-assay cluster SE), per assay, and
    the unadjusted per-statistic pass rate over every set."""
    v = [(e, _verdict_rec(e, alpha)) for e in evs]
    tv = [(e, x) for e, x in v if x["testable"]]
    rate = float(np.mean([x["pass"] for _, x in tv])) if tv else None
    per = defaultdict(list)
    for e, x in tv:
        per[e["assay"]].append(x["pass"])
    ra = [float(np.mean(s)) for s in per.values()]
    cl = float(np.std(ra, ddof=1) / math.sqrt(len(ra))) if len(ra) >= 2 else None
    st = {}
    for k in GATE_STATS:
        xs = [x["stat_pass"][k] for _, x in v if x["stat_pass"][k] is not None]
        r = float(np.mean(xs)) if xs else None
        st[k] = {"rate": r, "n": len(xs), "se": binom_se(r, len(xs))}
    return {"n_sets": len(evs), "n_testable": len(tv), "rate": rate,
            "se": binom_se(rate, len(tv)), "se_cluster": cl,
            "per_assay": {a: {"n": len(s), "rate": float(np.mean(s))}
                          for a, s in sorted(per.items())},
            "per_stat": st}


def tune(train_evs, P) -> dict:
    """alpha from P["alpha_grid"] whose training pass rate is closest to NOMINAL (ties: closest
    to ALPHA), among the alphas at which >= 90 % of the training sets are testable (a small alpha
    makes small sets untestable, and a rate over the few testable sets would mislead). Training
    sets only."""
    sm = {a: summarize(train_evs, a) for a in P["alpha_grid"]}
    grid = {a: s["rate"] for a, s in sm.items()}
    ok = [a for a in P["alpha_grid"] if grid[a] is not None
          and sm[a]["n_testable"] >= 0.9 * sm[a]["n_sets"]]
    if not ok:
        raise ValueError("calibrate: no testable training set")
    best = min(ok, key=lambda a: (round(abs(grid[a] - NOMINAL), 9), abs(a - ALPHA)))
    return {"alpha": best, "grid": {str(a): grid[a] for a in P["alpha_grid"]},
            "testable": {str(a): sm[a]["n_testable"] for a in P["alpha_grid"]}}


def _run_events(evs, recs, P, seed, cache=None) -> list:
    cache = {} if cache is None else cache
    out = []
    for i, ev in enumerate(evs):
        L = ev["L"]
        S = [(f"{k}@{L}", c, recs[k]["thin"][L]) for k, c in ev["S"]]
        R = [(f"{k}@{L}", c, recs[k]["thin"][L]) for k, c in ev["R"]]
        res = evaluate(S, R, cache, P, [seed, i, zlib.crc32(ev["kind"].encode())])
        out.append(_ev_record(ev, res))
    return out


def _needs(evs, needs=None) -> dict:
    needs = defaultdict(set) if needs is None else needs
    for ev in evs:
        for k, _ in ev["S"] + ev["R"]:
            needs[k].add(ev["L"])
    return needs


def calibrate(real_dir, features, exclude, out, chroms=("chr21",), seed=0, workers=1,
              expect_high_weight=8, rule=None) -> dict:
    global _F
    t0 = time.time()
    real_dir, out = Path(real_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    P = dict(DEFAULT_RULE, **(rule or {}))
    g = P["grid_log2"]
    xids = CM._exclude_ids(str(exclude))
    rows = read_rows(real_dir, xids)
    hw, ncell = high_weight(rows)
    if expect_high_weight and len(hw) != expect_high_weight:
        raise AssertionError(f"high-weight assays: {len(hw)} ({hw}), expected {expect_high_weight}")
    by, base = _ref_base(rows, P)
    ld = {r["measurement_id"]: covs(r, by)["log2_depth"] for r in base}
    refs = defaultdict(list)
    for r in sorted(base, key=lambda r: r["measurement_id"]):
        refs[r["assay"]].append((r["measurement_id"], r.get("cell", "")))
    L0 = {a: base_level([ld[k] for k, _ in v], P["depth_quantile"], g) for a, v in refs.items()}
    rng = np.random.default_rng(seed)

    def ref_set(a, L, drop=()):
        return [(k, c) for k, c in refs[a] if k not in drop and ld[k] >= L - 1e-9]

    # phase 1: training rows only. Held-out real sets of the gated assays, and wrong-assay sets
    train_evs, power_evs = [], []
    for a in hw:
        n = len(refs[a])
        k = min(P["max_set"], n // 2)
        for _ in range(P["draws"]):
            S = [refs[a][i] for i in sorted(rng.choice(n, k, replace=False))]
            L = set_level(L0[a], [ld[x] for x, _ in S], g)
            R = ref_set(a, L, {x for x, _ in S})
            if len(R) >= MIN_REF:
                train_evs.append({"kind": "train", "assay": a, "S": S, "R": R, "L": L})
    for a in hw:
        for b in hw:
            if b == a:
                continue
            for _ in range(P["power_draws"]):
                nb = len(refs[b])
                S = [refs[b][i] for i in sorted(rng.choice(nb, min(P["max_set"], nb),
                                                           replace=False))]
                L = set_level(L0[a], [ld[x] for x, _ in S], g)
                R = ref_set(a, L)
                if len(R) >= MIN_REF:
                    power_evs.append({"kind": "power", "assay": a, "from": b, "S": S, "R": R,
                                      "L": L})
    # D36: two more batches of held-out real sets, from their own generator (the draws above are
    # unchanged): "floor" sets fix the effect floor, "gate" sets measure the gate's real pass rate
    rng2 = np.random.default_rng([seed, 36])
    extra_evs = {"floor": [], "gate": []}
    for kind, nd in (("floor", P["floor_draws"]), ("gate", P["gate_draws"])):
        for a in hw:
            n = len(refs[a])
            k = min(P["max_set"], n // 2)
            for d in range(nd):
                S = [refs[a][i] for i in sorted(rng2.choice(n, k, replace=False))]
                L = set_level(L0[a], [ld[x] for x, _ in S], g)
                R = ref_set(a, L, {x for x, _ in S})
                if len(R) >= MIN_REF:
                    extra_evs[kind].append({"kind": kind, "assay": a, "S": S, "R": R, "L": L,
                                            "draw": d})
    _F = load_features(features, chroms)
    bymid = {r["measurement_id"]: r for r in base}
    recs = load_all(thin_tasks(_needs(train_evs + power_evs + extra_evs["floor"]
                                      + extra_evs["gate"]), bymid, by, real_dir), workers, seed)
    cache = {}
    tr = _run_events(train_evs, recs, P, seed, cache)
    pw = _run_events(power_evs, recs, P, seed + 1, cache)
    tuned = tune(tr, P)
    P["alpha"] = tuned["alpha"]
    fl_evs = _run_events(extra_evs["floor"], recs, P, seed + 3, cache)
    floor_stats = compute_floor(fl_evs, P["floor_q"])          # fixed here, from real sets only
    gt_evs = _run_events(extra_evs["gate"], recs, P, seed + 4, cache)

    # phase 2: val, once, against the full training set
    val = [r for r in rows if r.get("in_eic") == "val" and r.get("unit") == P["ref_unit"]
           and not _knob(r)]
    sup = support(rows)
    vby = {r["measurement_id"]: r for r in val}
    gate_v = {k: gating(r, by, sup) for k, r in vby.items()}
    vl = {k: covs(r, by)["log2_depth"] for k, r in vby.items()}
    val_evs = []
    for a in sorted({r["assay"] for r in val}):
        S = [(r["measurement_id"], r.get("cell", ""))
             for r in sorted(val, key=lambda r: r["measurement_id"])
             if r["assay"] == a and gate_v[r["measurement_id"]]["gated"]]
        if not S or a not in L0:
            continue
        L = set_level(L0[a], [vl[x] for x, _ in S], g)
        R = ref_set(a, L)
        if len(R) >= MIN_REF:
            val_evs.append({"kind": "val", "assay": a, "S": S, "R": R, "L": L})
    need_v = _needs(val_evs)
    t2 = thin_tasks({k: v for k, v in need_v.items() if k in vby}, vby, by, real_dir)
    extra = {k: {L for L in v if L not in recs.get(k, {}).get("thin", {})}
             for k, v in need_v.items() if k in bymid}
    t2.update(thin_tasks({k: v for k, v in extra.items() if v}, bymid, by, real_dir))
    l2 = load_all(t2, workers, seed)
    for k, rec in l2.items():
        if k in recs:
            recs[k]["thin"].update(rec["thin"])
        else:
            recs[k] = rec
    vr = _run_events(val_evs, recs, P, seed + 2, cache)

    alpha = P["alpha"]
    s_tr, s_val, s_pw = summarize(tr, alpha), summarize(vr, alpha), summarize(pw, alpha)
    s_all = summarize(tr + vr, alpha)
    rate = s_all["rate"]
    pairs = defaultdict(list)
    for e in pw:
        x = _verdict_rec(e, alpha)
        if x["testable"]:
            pairs[f"{e['from']} as {e['assay']}"].append(not x["pass"])
    res = {"schema": "t412.qc2cal.v2", "git_sha": CM._git_sha(), "real": str(real_dir),
           "table": real_dir.name, "layer": "uniform", "exclude": str(exclude),
           "n_excluded_experiments": len(xids), "chroms": list(chroms), "seed": seed,
           "high_weight": hw, "n_real_cells_train": ncell, "rule": P, "base_levels": L0,
           "tuning": tuned,
           "training": dict(s_tr, events=tr),
           "power": dict(s_pw, events=pw, fail_rate=(None if s_pw["rate"] is None
                                                     else 1 - s_pw["rate"]),
                         pairs={k: float(np.mean(v)) for k, v in sorted(pairs.items())}),
           "val": dict(s_val, events=vr, n_tracks=len(val),
                       n_gated=sum(x["gated"] for x in gate_v.values())),
           "calibration": {"rate": rate, "se": s_all["se"], "n_testable": s_all["n_testable"],
                           "per_stat": s_all["per_stat"], "alpha": alpha,
                           "band": list(BAND), "status": _status(rate)},
           "floor": floor_block(floor_stats, fl_evs, gt_evs, pw, vr, hw, P, seed),
           "seconds": round(time.time() - t0, 1)}
    res = CM._jsonable(res)
    # compact json: the event lists would pass 1 MB with indentation
    (out / "qc2_calibration.json").write_text(json.dumps(res, separators=(",", ":")),
                                              encoding="utf-8")
    (out / "CALIBRATION.md").write_text(cal_markdown(res), encoding="utf-8")
    return res


def _poisson_binom_pass(rates, k_max) -> float:
    """P(at most k_max of independent assays fail), from per-assay fail rates."""
    pr = np.zeros(len(rates) + 1)
    pr[0] = 1.0
    for r in rates:
        pr[1:] = pr[1:] * (1 - r) + pr[:-1] * r
        pr[0] *= 1 - r
    return float(pr[:k_max + 1].sum())


def multi_assay_sets(evs, hw, alpha, floors) -> dict:
    """Group held-out real events by draw index into one set per draw with every high-weight
    assay; a set passes when at most MAX_HW_FAIL assays fail (untestable = not failing)."""
    by = defaultdict(dict)
    for e in evs:
        by[e["draw"]][e["assay"]] = _floor_rec(e, alpha, floors)["fail"]
    nf = [sum(d.values()) for d in by.values() if set(d) == set(hw)]
    passed = [n <= MAX_HW_FAIL for n in nf]
    r = float(np.mean(passed)) if passed else None
    return {"n_sets": len(nf), "rate": r, "se": binom_se(r, len(nf)),
            "n_hw_fail_hist": {str(k): v for k, v in sorted(Counter(nf).items())}}


def floor_block(floor_stats, fl_evs, gt_evs, pw, vr, hw, P, seed) -> dict:
    """The D36 floor, and the gate's real pass rate (gate-test batch, never used for the floor)
    and power (wrong-assay real sets) under it."""
    alpha, floors = P["alpha"], {k: v["floor"] for k, v in floor_stats.items()
                                 if v["floor"] is not None}
    full = multi_assay_sets(gt_evs, hw, alpha, floors)
    nofl = multi_assay_sets(gt_evs, hw, alpha, None)
    per_a = defaultdict(lambda: {"n": 0, "fail": 0, "fail_sig": 0})
    so = Counter()
    for e in gt_evs:
        x, y = _floor_rec(e, alpha, floors), _floor_rec(e, alpha, None)
        pa = per_a[e["assay"]]
        pa["n"] += 1
        pa["fail"] += x["fail"]
        pa["fail_sig"] += y["fail"]
        so.update(x["fail_sig_only"] if x["testable"] else [])
    rates = [per_a[a]["fail"] / per_a[a]["n"] for a in hw if per_a[a]["n"]]
    # power: per wrong pair, and random sets of one wrong-assay real set per target assay
    pairs, by_t = defaultdict(list), defaultdict(list)
    for e in pw:
        f = _floor_rec(e, alpha, floors)["fail"]
        pairs[f"{e['from']} as {e['assay']}"].append(f)
        by_t[e["assay"]].append(f)
    rng = np.random.default_rng([seed, 37])
    wf = []
    if all(by_t.get(a) for a in hw):
        for _ in range(P["wrong_sets"]):
            wf.append(sum(by_t[a][rng.integers(len(by_t[a]))] for a in hw) > MAX_HW_FAIL)
    best = {}                                            # hardest impostor per target assay
    for k, v in pairs.items():
        b, a = k.split(" as ")
        if a not in best or np.mean(v) < best[a][1]:
            best[a] = (b, float(np.mean(v)))
    hard_nf = sum(v[1] for v in best.values())
    vf = [_floor_rec(e, alpha, floors) for e in vr]
    vt = [x for x in vf if x["testable"]]
    rate = full["rate"]
    st = ("not measurable" if rate is None else
          "calibrated" if rate >= NOMINAL else "too strict")
    return {"rule": GATE_RULE, "max_hw_fail": MAX_HW_FAIL, "quantile": P["floor_q"],
            "scale": SCALE_RULE, "effect": "set distance (Wasserstein-1) / scale",
            "source": "held-out real-vs-real training sets (floor batch), no synthetic data",
            "stats": floor_stats, "n_floor_sets": len(fl_evs),
            "gate_test": dict(full, per_assay={a: dict(v, fail_rate=v["fail"] / v["n"])
                                                for a, v in sorted(per_a.items())},
                              expected_rate=_poisson_binom_pass(rates, MAX_HW_FAIL),
                              no_floor=nofl, n_events=len(gt_evs),
                              sig_only_stats=dict(so)),
            "power": {"pair_fail": {k: float(np.mean(v)) for k, v in sorted(pairs.items())},
                      "assay_fail_rate": (float(np.mean([f for v in pairs.values() for f in v]))
                                          if pairs else None),
                      "wrong_sets": len(wf),
                      "wrong_set_fail_rate": float(np.mean(wf)) if wf else None,
                      "target_fail": {a: float(np.mean(v)) for a, v in sorted(by_t.items())},
                      "hardest_impostor": {a: {"from": b, "fail_rate": r}
                                           for a, (b, r) in sorted(best.items())},
                      "hardest_expected_n_fail": hard_nf},
            "val": {"n_sets": len(vr), "n_testable": len(vt),
                    "fail": sum(x["fail"] for x in vt)},
            "events": {"floor": fl_evs, "gate": gt_evs}, "status": st}


def with_draws(evs) -> list:
    """Events with a draw index. An event without one (training batch) takes its order within
    its assay: the draws of each assay are independent, so set i of every assay forms one
    8-assay set i, as in the gate-test batch."""
    seen, out = Counter(), []
    for e in evs:
        if e.get("draw") is None:
            e = dict(e, draw=seen[e["assay"]])
        seen[e["assay"]] += 1
        out.append(e)
    return out


def tune_floor_q(fl_evs, tune_evs, hw, alpha, grid=FLOOR_Q_GRID, target=FLOOR_TARGET) -> dict:
    """D37: per quantile q of the grid, the floor from the floor batch and the 8-assay pass rate
    of the tuning batch under it; the chosen q is the one whose rate is closest to `target`,
    ties to the lowest q. Real events only."""
    rows = []
    for q in grid:
        s = multi_assay_sets(tune_evs, hw, alpha, floors_of({"stats": compute_floor(fl_evs, q)}))
        rows.append({"q": q, "rate": s["rate"], "n_sets": s["n_sets"],
                     "n_hw_fail_hist": s["n_hw_fail_hist"]})
    ok = [r for r in rows if r["rate"] is not None]
    if not ok:
        raise ValueError("tuning batch has no complete 8-assay set")
    best = min(ok, key=lambda r: (round(abs(r["rate"] - target), 9), r["q"]))
    nof = multi_assay_sets(tune_evs, hw, alpha, None)
    return {"target": target, "q": best["q"], "rate": best["rate"], "n_sets": best["n_sets"],
            "tie_rule": "lowest q", "grid": rows, "no_floor_rate": nof["rate"],
            "reachable": [min(r["rate"] for r in ok), max(r["rate"] for r in ok)]}


def refloor(cal_path, out, grid=FLOOR_Q_GRID, target=FLOOR_TARGET) -> dict:
    """D37: re-choose the floor quantile of a calibration json from its stored real events
    (floor batch -> floor values; training batch -> the quantile; gate-test batch -> the
    confirmation). Writes <out>/qc2_calibration.json and <out>/CALIBRATION.md. The floor block
    gains `tuning` (the grid), `previous` (the replaced quantile's real pass and power, recomputed
    from the same events) and `confirm` (gate-test pass rate and power at every grid q, report
    only)."""
    cal_path, out = Path(cal_path), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    cal = json.loads(cal_path.read_text(encoding="utf-8"))
    old = cal["floor"]
    hw, alpha, seed = cal["high_weight"], cal["calibration"]["alpha"], cal["seed"]
    fl, gt = old["events"]["floor"], old["events"]["gate"]
    pw, vr = cal["power"]["events"], cal["val"]["events"]
    tr = with_draws(cal["training"]["events"])
    tuning = tune_floor_q(fl, tr, hw, alpha, grid, target)

    def block(q):
        return floor_block(compute_floor(fl, q), fl, gt, pw, vr, hw,
                           dict(cal["rule"], alpha=alpha, floor_q=q), seed)

    prev = block(old["quantile"])
    if prev["gate_test"]["rate"] != old["gate_test"]["rate"]:
        raise AssertionError("stored events do not reproduce the replaced floor's pass rate")
    confirm = []
    for q in grid:
        b = block(q)
        confirm.append({"q": q, "gate_rate": b["gate_test"]["rate"],
                        "assay_power": b["power"]["assay_fail_rate"],
                        "wrong_set_fail_rate": b["power"]["wrong_set_fail_rate"]})
    fb = block(tuning["q"])
    fb.update(source="held-out real-vs-real training sets (floor batch), no synthetic data; "
              "quantile by D37 on the training batch",
              tuning=tuning, confirm=confirm,
              previous={"quantile": old["quantile"], "gate_rate": prev["gate_test"]["rate"],
                        "gate_se": prev["gate_test"]["se"],
                        "assay_power": prev["power"]["assay_fail_rate"],
                        "wrong_set_fail_rate": prev["power"]["wrong_set_fail_rate"],
                        "target_fail": prev["power"]["target_fail"],
                        "stats": {k: v["floor"] for k, v in prev["stats"].items()}},
              status=fb["status"])
    res = dict(cal, rule=dict(cal["rule"], floor_q=tuning["q"]), floor=fb,
               refloor={"from": str(cal_path),
                        "from_sha256": hashlib.sha256(cal_path.read_bytes()).hexdigest(),
                        "rule": "D37", "grid": list(grid), "target": target})
    res = CM._jsonable(res)
    (out / "qc2_calibration.json").write_text(json.dumps(res, separators=(",", ":")),
                                              encoding="utf-8")
    (out / "CALIBRATION.md").write_text(cal_markdown(res), encoding="utf-8")
    return res


def _f(x, nd=3) -> str:
    return "n/a" if x is None or not np.isfinite(x) else f"{x:.{nd}f}"


def cal_markdown(res) -> str:
    P, ca, tr, va, pw = res["rule"], res["calibration"], res["training"], res["val"], res["power"]
    L = ["# QC v2 calibration (set-level rule)", "",
         f"Real `{res['real']}`, uniform layer, fold of {res['n_excluded_experiments']} "
         f"experiments excluded, chromosomes {', '.join(res['chroms'])}, seed {res['seed']}. "
         f"Gated assays (>= {HIGH_WEIGHT_CELLS} training cells, {len(res['high_weight'])}): "
         f"{', '.join(res['high_weight'])}.", "",
         "A held-out real set is tested as if it were synthetic: per statistic, the Wasserstein-1 "
         "between the set's and the real set's per-track values, against random splits of the "
         f"pooled tracks ({P['perms']} splits or all), min-p adjusted over the "
         f"{len(GATE_STATS)} statistics. Set depth: min(L0, shallowest set track), L0 = the "
         f"{P['depth_quantile']:.2f} quantile of the assay's real depths.", "",
         f"## Tuning (training sets only): alpha = {P['alpha']}", "",
         "| alpha | training pass rate | testable sets |", "|---|---|---|"]
    L += [f"| {a} | {_f(r)} | {res['tuning']['testable'][a]} |"
          for a, r in res["tuning"]["grid"].items()]
    L += ["", "## Held-out real sets", "",
          "| held-out sets | sets | testable | pass rate | SE (binomial) | SE (assay clusters) |",
          "|---|---|---|---|---|---|",
          f"| training, {P['draws']} sets of min(16, n // 2) cells per assay | {tr['n_sets']} | "
          f"{tr['n_testable']} | {_f(tr['rate'])} | {_f(tr['se'])} | {_f(tr['se_cluster'])} |",
          f"| val, one set per assay | {va['n_sets']} | {va['n_testable']} | {_f(va['rate'])} | "
          f"{_f(va['se'])} | n/a |",
          f"| pooled | {tr['n_sets'] + va['n_sets']} | {ca['n_testable']} | {_f(ca['rate'])} | "
          f"{_f(ca['se'])} | n/a |", "",
          "| assay | training sets | training pass rate |", "|---|---|---|"]
    L += [f"| {a} | {e['n']} | {_f(e['rate'])} |" for a, e in tr["per_assay"].items()]
    L += ["", "Per statistic: unadjusted pass (p > alpha) over every held-out set.", "",
          "| statistic | training | n | val | n | val SE | pooled | SE |",
          "|---|---|---|---|---|---|---|---|"]
    for k in GATE_STATS:
        a, b, c = tr["per_stat"][k], va["per_stat"][k], ca["per_stat"][k]
        L.append(f"| {k} | {_f(a['rate'])} | {a['n']} | {_f(b['rate'])} | {b['n']} | "
                 f"{_f(b['se'])} | {_f(c['rate'])} | {_f(c['se'])} |")
    L += ["", "## Power: real tracks of another gated assay must fail", "",
          f"{pw['n_testable']} testable wrong-assay sets; fail rate {_f(pw['fail_rate'])}.", "",
          "| wrong set | fail share |", "|---|---|"]
    L += [f"| {k} | {_f(v, 2)} |" for k, v in pw["pairs"].items()]
    fb = res.get("floor")
    if fb:
        gt, po = fb["gate_test"], fb["power"]
        L += ["", f"## Gate bar D36: {fb['rule']}", "",
              f"Effect = set distance / {fb['scale']} of the real tracks. Floor per statistic = "
              f"the {fb['quantile']} quantile of the effect over {fb['n_floor_sets']} held-out "
              "real-vs-real sets (floor batch). A statistic fails when adjusted p <= alpha AND "
              "effect > floor; a set of assays passes when at most "
              f"{fb['max_hw_fail']} high-weight assays fail.", "",
              "| statistic | floor | median effect (real) | n |", "|---|---|---|---|"]
        L += [f"| {k} | {_f(v['floor'], 4)} | {_f(v['median'], 4)} | {v['n']} |"
              for k, v in fb["stats"].items()]
        L += ["", f"Gate-test batch ({gt['n_sets']} sets of {len(res['high_weight'])} assays, "
              "drawn apart from the floor batch): pass rate "
              f"{_f(gt['rate'])} (SE {_f(gt['se'])}; Poisson-binomial from per-assay rates "
              f"{_f(gt['expected_rate'])}); without the floor {_f(gt['no_floor']['rate'])}. "
              f"Failing assays per set: {gt['n_hw_fail_hist']}.", "",
              "| assay | sets | fail (floor) | fail (significance only) |", "|---|---|---|---|"]
        L += [f"| {a} | {v['n']} | {_f(v['fail_rate'])} | {_f(v['fail_sig'] / v['n'])} |"
              for a, v in gt["per_assay"].items()]
        L += ["", f"Power under the floor: wrong-assay assay sets fail at "
              f"{_f(po['assay_fail_rate'])}; random wrong {len(res['high_weight'])}-assay sets "
              f"fail at {_f(po['wrong_set_fail_rate'])} ({po['wrong_sets']} sets); hardest "
              f"impostor per assay, expected failing assays {_f(po['hardest_expected_n_fail'], 2)}.",
              "", "| target | hardest impostor | its fail rate |", "|---|---|---|"]
        L += [f"| {a} | {v['from']} | {_f(v['fail_rate'], 2)} |"
              for a, v in po["hardest_impostor"].items()]
        L += ["", "| target | wrong-assay fail rate |", "|---|---|"]
        L += [f"| {a} | {_f(v, 2)} |" for a, v in po.get("target_fail", {}).items()]
        tu = fb.get("tuning")
        if tu:
            pv = fb["previous"]
            L += ["", f"## Floor quantile D37: real 8-assay pass closest to {tu['target']}", "",
                  f"Tuning batch: the {tu['n_sets']} training draws (real, apart from the floor "
                  f"and gate-test batches). Chosen q = {tu['q']} (tuning pass {_f(tu['rate'])}; "
                  f"ties to the lowest q). Reachable tuning pass over the grid: "
                  f"{_f(tu['reachable'][0])}-{_f(tu['reachable'][1])}; without a floor "
                  f"{_f(tu['no_floor_rate'])}. The gate-test columns are a confirmation only.",
                  "", "| q | tuning pass | gate-test pass | wrong-assay power | wrong 8-assay "
                  "sets fail |", "|---|---|---|---|---|"]
            L += [f"| {r['q']} | {_f(r['rate'])} | {_f(c['gate_rate'])} | "
                  f"{_f(c['assay_power'])} | {_f(c['wrong_set_fail_rate'])} |"
                  for r, c in zip(tu["grid"], fb["confirm"])]
            L += ["", f"Replaced quantile {pv['quantile']} (D36): gate-test pass "
                  f"{_f(pv['gate_rate'])} (SE {_f(pv['gate_se'])}), wrong-assay power "
                  f"{_f(pv['assay_power'])}.", "",
                  f"| target | power q {tu['q']} | power q {pv['quantile']} |", "|---|---|---|"]
            L += [f"| {a} | {_f(v, 2)} | {_f(pv['target_fail'].get(a), 2)} |"
                  for a, v in po.get("target_fail", {}).items()]
        L += ["", f"Floor: {fb['status']} (gate pass rate {_f(gt['rate'])}, SE {_f(gt['se'])}, "
              f"{gt['n_sets']} held-out real sets)"]
    L += ["", f"Band {ca['band']} (nominal {NOMINAL}); the verdict uses the pooled rate.", "",
          f"Calibration: {ca['status']} ({_f(ca['rate'])}; held-out real set pass rate, SE "
          f"{_f(ca['se'])}, {ca['n_testable']} testable sets, alpha {ca['alpha']})", ""]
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


def _diversity(syn_l1k, real_l1k, assay, average, features, F):
    """SD across tracks of log mean CPM in 1 kb peak bins (top 5 % of the Average) and
    background bins (below its median), synthetic and real, both at the set depth."""
    e = {"status": "report", "syn_logsd_peak": None, "real_logsd_peak": None,
         "syn_logsd_bg": None, "real_logsd_bg": None}
    if not average or not syn_l1k:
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

    s = np.array([lg(x) for x in syn_l1k])
    e.update(syn_logsd_peak=sd(s[:, 0]), syn_logsd_bg=sd(s[:, 1]))
    if real_l1k:
        r = np.array([lg(x) for x in real_l1k])
        e.update(real_logsd_peak=sd(r[:, 0]), real_logsd_bg=sd(r[:, 1]))
    return e


def _stat_entries(res, alpha, testable, n_ref) -> dict:
    """Per VALUE_STATS entry of one assay: set sizes, synthetic and real medians, real 5-95 %
    range, set distance, p, adjusted p and status."""
    out = {}
    for i, k in enumerate(VALUE_STATS):
        e = {"n_syn": 0, "n_real": 0, "syn_median": None, "real_median": None,
             "real_q05": None, "real_q95": None, "distance": None, "p": None, "p_adj": None,
             "ref": "set depth"}
        if res is not None:
            a, b = res["vs"][:, i], res["vr"][:, i]
            e.update(n_syn=int(np.isfinite(a).sum()), n_real=int(np.isfinite(b).sum()),
                     syn_median=_q(a, 0.5), real_median=_q(b, 0.5), real_q05=_q(b, 0.05),
                     real_q95=_q(b, 0.95))
        if k in REPORT_STATS:
            e["status"] = "report"
        elif (res is None or not testable or n_ref < MIN_REF
              or not np.isfinite(res["test"]["p_adj"][i])):
            e["status"] = "not run"
        else:
            t = res["test"]
            e.update(distance=float(t["d"][i]) if np.isfinite(t["d"][i]) else None,
                     p=float(t["p"][i]), p_adj=float(t["p_adj"][i]))
            e["status"] = "pass" if t["p_adj"][i] > alpha + 1e-12 else "fail"
        out[k] = e
    return out


def run(real_dir, syn_dir, features, exclude, calibration, out, chroms=("chr21",), seed=0,
        workers=1, average=None, allocation=None, count_model=None, effects=None, unwired=(),
        max_syn=0, expect_high_weight=8) -> dict:
    global _F
    t0 = time.time()
    real_dir, syn_dir, out = Path(real_dir), Path(syn_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    cal_path = Path(calibration)
    cal = json.loads(cal_path.read_text(encoding="utf-8"))
    if cal.get("schema") != "t412.qc2cal.v2":
        raise ValueError(f"calibration {cal_path}: schema {cal.get('schema')}, need v2")
    P = dict(DEFAULT_RULE, **cal["rule"])
    alpha, g = P["alpha"], P["grid_log2"]
    xids = CM._exclude_ids(str(exclude))
    if list(cal["chroms"]) != list(chroms) or cal["n_excluded_experiments"] != len(xids):
        raise ValueError(f"calibration {cal_path} is for chroms {cal['chroms']} and "
                         f"{cal['n_excluded_experiments']} fold experiments")
    rows = read_rows(real_dir, xids)
    hw, ncell = high_weight(rows)
    if expect_high_weight and len(hw) != expect_high_weight:
        raise AssertionError(f"high-weight assays: {len(hw)} ({hw}), expected {expect_high_weight}")
    by, base = _ref_base(rows, P)
    gs = defaultdict(list)
    for r in RZ.read_tsv(syn_dir / "measurements.tsv"):
        if not RZ.excluded(r, xids) and not _knob(r):
            gs[r["assay"]].append(r)
    rng = np.random.default_rng(seed)
    srows = [r for a in sorted(gs) for r in (RZ._sample(gs[a], max_syn, rng) if max_syn else
                                             sorted(gs[a], key=lambda r: r["measurement_id"]))]
    sby = {r["measurement_id"]: r for r in srows}
    sup = support(rows)
    gate_s = {k: gating(r, sby, sup) for k, r in sby.items()}
    sld = {k: covs(r, sby)["log2_depth"] for k, r in sby.items()}
    ld = {r["measurement_id"]: covs(r, by)["log2_depth"] for r in base}
    refs = defaultdict(list)
    for r in sorted(base, key=lambda r: r["measurement_id"]):
        if r["assay"] in gs:
            refs[r["assay"]].append((r["measurement_id"], r.get("cell", "")))
    sets, needs_r, needs_s = {}, defaultdict(set), defaultdict(set)
    for a in sorted(gs):
        S = [(r["measurement_id"], r.get("cell", "")) for r in srows
             if r["assay"] == a and gate_s[r["measurement_id"]]["gated"]]
        L = set_level(cal["base_levels"].get(a), [sld[k] for k, _ in S], g) if S else None
        R = [(k, c) for k, c in refs.get(a, []) if L is not None and ld[k] >= L - 1e-9]
        sets[a] = (S, R, L)
        for k, _ in S:
            needs_s[k].add(L)
        for k, _ in R:
            needs_r[k].add(L)
    bymid = {r["measurement_id"]: r for r in base}
    tasks = thin_tasks(needs_r, bymid, by, real_dir)
    tasks.update(thin_tasks({k: needs_s.get(k, set()) for k in sby}, sby, sby, syn_dir, "S:"))
    _F = load_features(features, chroms)
    loaded = load_all(tasks, workers, seed)
    ref_sha = {loaded[k]["sha1"] for k in needs_r}
    vpath = real_dir / "covariates.json"
    vocab = json.loads(vpath.read_text(encoding="utf-8"))["vocab"] if vpath.exists() else {}
    tracks = []
    for r in srows:
        k = r["measurement_id"]
        rec = loaded["S:" + k]
        t = {"row": r, "mid": k, "assay": r["assay"], "cls": r.get("assay_class", ""),
             "cell": r.get("cell", ""), "cov": covs(r, sby), "valid": rec["valid"],
             "sha1": rec["sha1"], "score": gate_s[k], "thin": rec["thin"]}
        t["invalid"] = validity(t, vocab) + (["real_copy"] if t["sha1"] in ref_sha else [])
        tracks.append(t)
    tby = {t["mid"]: t for t in tracks}
    A, cache = {}, {}
    for a in sorted(gs):
        S, R, L = sets[a]
        ts = [t for t in tracks if t["assay"] == a]
        res = None
        if S and len(R) >= MIN_REF:
            res = evaluate([(f"S:{k}@{L}", c, tby[k]["thin"][L]) for k, c in S],
                           [(f"{k}@{L}", c, loaded[k]["thin"][L]) for k, c in R], cache, P,
                           [seed, zlib.crc32(a.encode())])
            for (k, _), v in zip(S, res["vs"]):
                tby[k]["values"] = v
        v = verdict(res["test"], alpha) if res else {"testable": False}
        st = _stat_entries(res, alpha, v["testable"], len(R))
        sts = [st[k]["status"] for k in MARG_LAYER]
        marg = "not run" if "not run" in sts else ("fail" if "fail" in sts else "pass")
        corr = dict(st[CORR])
        if corr["status"] == "fail":
            corr["note"] = ("above the real values: too close to the Average"
                            if corr["syn_median"] > corr["real_median"]
                            else "below the real values: signal lost")
        A[a] = {"n_syn": len(ts), "n_syn_gated": len(S),
                "n_syn_extrapolated": len(ts) - len(S),
                "n_syn_nearest": sum(bool(tby[k]["score"]["nearest"]) for k, _ in S),
                "n_real": len(R), "n_real_cells_train": ncell.get(a, 0),
                "high_weight": a in hw, "set_log2_depth": L, "testable": v["testable"],
                "min_p_adj": (None if not res or not np.isfinite(res["test"]["p_adj"]).any()
                              else float(np.nanmin(res["test"]["p_adj"]))),
                "layers": {
                    "validity": {"status": "fail" if any(t["invalid"] for t in ts) else "pass",
                                 "invalid": sorted({b for t in ts for b in t["invalid"]})},
                    "marginals": {"status": marg,
                                  "stats": {k: st[k] for k in MARG_LAYER + REPORT_STATS}},
                    "correlation": corr,
                    "diversity": _diversity(
                        [tby[k]["thin"][L]["l1k"] for k, _ in S] if res else [],
                        [loaded[k]["thin"][L]["l1k"] for k, _ in R] if res else [],
                        a, average, features, _F),
                    "count_model": {"status": "not run"}},
                "pass": False}
    alloc = json.loads(Path(allocation).read_text(encoding="utf-8")) if allocation else None
    n_gated = sum(t["score"]["gated"] for t in tracks)
    q = {"schema": "t412.qc2.v2", "git_sha": CM._git_sha(), "real": str(real_dir),
         "synthetic": str(syn_dir), "exclude": str(exclude), "n_excluded_experiments": len(xids),
         "chroms": list(chroms), "seed": seed, "nominal": NOMINAL, "alpha": alpha,
         "calibration_file": str(cal_path),
         "calibration_sha256": hashlib.sha256(cal_path.read_bytes()).hexdigest(),
         "high_weight": hw, "assays": A,
         "cells": _cells(tracks, alloc, sup),
         "ungated_share": 1 - n_gated / len(tracks) if tracks else None,
         "nearest_share": (sum(bool(t["score"]["nearest"]) for t in tracks) / len(tracks)
                           if tracks else None),
         "nearest_axes": dict(Counter(x for t in tracks for x in t["score"]["nearest"])),
         "floor": floor_ref(cal, cal_path),
         "effects": {}, "calibration": {"qc2": cal["calibration"]["status"],
                                        "count_model": "not run", "effects": "not run"},
         "gate": {}}
    cm = json.loads(Path(count_model).read_text(encoding="utf-8")) if count_model else None
    ef = json.loads(Path(effects).read_text(encoding="utf-8")) if effects else None
    apply_gate(q, cm, ef, unwired)
    q["seconds"] = round(time.time() - t0, 1)
    q = CM._jsonable(q)
    (out / "qc2.json").write_text(json.dumps(q, indent=1), encoding="utf-8")
    write_tracks(out / "qc2_tracks.tsv", tracks, {a: s[2] for a, s in sets.items()})
    (out / "QC2.md").write_text(qc2_markdown(q), encoding="utf-8")
    return q


def write_tracks(path, tracks, levels):
    cols = ["measurement_id", "assay", "assay_class", "cell", "log2_depth", "read_length",
            "run_type", "gated", "reason", "nearest", "set_log2_depth", "invalid"]
    cols += list(VALUE_STATS)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for t in tracks:
            c, s = t["cov"], t["score"]
            L = levels.get(t["assay"]) if s["gated"] else None
            row = [t["mid"], t["assay"], t["cls"], t["cell"], f"{c['log2_depth']:.4f}",
                   f"{c['read_length']:g}", c["run_type"], int(s["gated"]), s["reason"],
                   ",".join(s["nearest"]), "" if L is None else f"{L:g}", ",".join(t["invalid"])]
            v = t.get("values")
            vals = v if v is not None else [float("nan")] * len(VALUE_STATS)
            row += ["" if not np.isfinite(x) else f"{x:.6g}" for x in vals]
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


def floor_ref(cal, path) -> dict | None:
    """The floor block of a calibration json without its event lists, with the file and hash."""
    fb = cal.get("floor")
    if not fb:
        return None
    out = {k: fb[k] for k in ("rule", "max_hw_fail", "quantile", "scale", "effect", "source",
                              "stats", "n_floor_sets", "status") if k in fb}
    gt = fb.get("gate_test", {})
    out["gate_test"] = {k: gt.get(k) for k in ("n_sets", "rate", "se")}
    out["file"] = str(path)
    out["sha256"] = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    return out


def apply_floor(e: dict, alpha: float, floors) -> None:
    """D36 statuses of one assay of a qc2 dict (in place), from each statistic's stored adjusted
    p, set distance and real 5-95 % range: a run statistic fails when adjusted p <= alpha and its
    effect exceeds the floor. Writes stat fields sig, effect, floor; assay fields effect, floor,
    fail_sig_only; and the marginals and correlation layer statuses. Idempotent."""
    ly = e["layers"]
    st = dict(ly["marginals"].get("stats", {}))
    if "p_adj" in ly["correlation"]:
        st[CORR] = ly["correlation"]
    if not st:
        return
    e["effect"], e["floor"], e["fail_sig_only"] = {}, {}, []
    for k in GATE_STATS:
        s = st.get(k)
        if s is None or s.get("status") not in ("pass", "fail") or s.get("p_adj") is None:
            continue
        ef = effect_size(s.get("distance"),
                         None if s.get("real_q05") is None or s.get("real_q95") is None
                         else s["real_q95"] - s["real_q05"])
        fl = None if floors is None else floors.get(k)
        sig = s["p_adj"] <= alpha + 1e-12
        big = fl is None or not ef <= fl
        s.update(sig=bool(sig), effect=None if np.isnan(ef) else min(ef, 1e9), floor=fl,
                 status="fail" if sig and big else "pass")
        e["effect"][k], e["floor"][k] = s["effect"], fl
        if sig and not big:
            e["fail_sig_only"].append(k)
    sts = [ly["marginals"]["stats"][k]["status"] for k in MARG_LAYER
           if k in ly["marginals"].get("stats", {})]
    if sts:
        ly["marginals"]["status"] = ("not run" if "not run" in sts else
                                     "fail" if "fail" in sts else "pass")
    c = ly["correlation"]
    if c.get("status") == "pass":
        c.pop("note", None)
    elif c.get("status") == "fail" and c.get("syn_median") is not None:
        c["note"] = ("above the real values: too close to the Average"
                     if c["syn_median"] > c["real_median"] else "below the real values: signal lost")


def apply_gate(q: dict, cm=None, ef=None, unwired=(), floor=None) -> dict:
    """Fill count_model, effects, calibration, assay `pass` and `gate` of a qc2 dict (in place).
    D36: the 11 set statistics fail only above the effect floor (q["floor"], or `floor` when
    given); the set passes when at most MAX_HW_FAIL high-weight assays fail and no wired
    covariate-effect component fails. No floor: calibration "floor" is "not run" (incomplete)."""
    unwired = [u for u in unwired if u]
    if floor is not None:
        q["floor"] = floor
    fb = q.get("floor")
    floors = floors_of(fb)
    q["calibration"]["floor"] = fb.get("status", "not measurable") if fb else "not run"
    for a, e in q["assays"].items():
        if floors is not None and "alpha" in q:
            apply_floor(e, q["alpha"], floors)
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
    elif len(failing) <= MAX_HW_FAIL and not failed:
        st = "pass"
    else:
        st = "fail"
    q["gate"] = {"status": st, "gate_rule": GATE_RULE, "n_hw_fail": len(failing),
                 "assay_bar": "pass" if len(failing) <= MAX_HW_FAIL else "fail",
                 "failing_assays": failing, "missing_high_weight": missing,
                 "short_cells": [{k: c.get(k) for k in ("assay", "run_type", "read_length", "lab",
                                                        "platform", "gated_share")}
                                 for c in short],
                 "failed_components": failed, "untested_components": untested,
                 "not_run_assays": not_run, "unwired": unwired, "components": comp}
    return q


def tail_lines(q) -> list:
    """The four last lines of QC2.md."""
    cal = q["calibration"]
    bad = [s for s in (cal["qc2"], cal["count_model"], cal["effects"], cal.get("floor"))
           if s in ("too strict", "too lax", "not measurable")]
    hw = q["high_weight"]
    n_ext = sum(1 for c in q["cells"] if not c.get("in_real_support"))
    return [f"Ungated share: {_f(q['ungated_share'])} ({n_ext} extrapolation cells)",
            f"Calibration: {bad[0] if bad else 'calibrated'} (qc2 {cal['qc2']}, count model "
            f"{cal['count_model']}, effects {cal['effects']}, floor {cal.get('floor', 'not run')})",
            f"Assays passing: {sum(q['assays'].get(a, {}).get('pass', False) for a in hw)} of "
            f"{len(hw)} high-weight; {sum(e['pass'] for e in q['assays'].values())} of "
            f"{len(q['assays'])} all; high-weight failing {q['gate'].get('n_hw_fail', 'n/a')} "
            f"(bar {q['gate'].get('gate_rule', GATE_RULE)})",
            f"Gate: {q['gate']['status']}"]


def qc2_markdown(q) -> str:
    L = ["# QC v2 (set-level rule)", "",
         f"Synthetic `{q['synthetic']}` against real `{q['real']}` (uniform layer, fold of "
         f"{q['n_excluded_experiments']} experiments excluded), chromosomes "
         f"{', '.join(q['chroms'])}, seed {q['seed']}, calibration `{q['calibration_file']}` "
         f"(alpha {q.get('alpha')}). Per assay, the set of synthetic tracks is compared with the "
         "set of real training tracks, both thinned to the set depth; a statistic fails when its "
         "min-p adjusted p <= alpha.", "",
         "| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | "
         "correlation | count model | pass |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for a, e in q["assays"].items():
        ly = e["layers"]
        L.append(f"| {a} | {'yes' if e['high_weight'] else 'no'} | {e['n_syn']} | "
                 f"{e['n_syn_gated']} | {e['n_real']} | {_f(e['set_log2_depth'], 2)} | "
                 f"{ly['validity']['status']} | {ly['marginals']['status']} | "
                 f"{ly['correlation']['status']} | {ly['count_model']['status']} | "
                 f"{'pass' if e['pass'] else 'fail'} |")
    L += ["", "| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | "
          "set distance | effect | floor | p | adjusted p | status |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for a, e in q["assays"].items():
        st = dict(e["layers"]["marginals"]["stats"], **{CORR: e["layers"]["correlation"]})
        for k in VALUE_STATS:
            s = st[k]
            L.append(f"| {a} | {k} | {s['n_syn']} | {s['n_real']} | {_f(s['syn_median'], 4)} | "
                     f"{_f(s['real_median'], 4)} | [{_f(s['real_q05'], 4)}, "
                     f"{_f(s['real_q95'], 4)}] | {_f(s['distance'], 4)} | "
                     f"{_f(s.get('effect'), 4)} | {_f(s.get('floor'), 4)} | {_f(s['p'])} | "
                     f"{_f(s['p_adj'])} | {s['status']} |")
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


def gate_cmd(qc2_path, count_model=None, effects=None, unwired=(), md=None, floor=None) -> str:
    """Recompute the gate of a qc2.json; rewrite it and the last three lines of QC2.md. `floor`:
    a calibration json whose D36 floor replaces the one stored in the qc2.json."""
    qp = Path(qc2_path)
    q = json.loads(qp.read_text(encoding="utf-8"))
    cm = json.loads(Path(count_model).read_text(encoding="utf-8")) if count_model else None
    ef = json.loads(Path(effects).read_text(encoding="utf-8")) if effects else None
    fb = (floor_ref(json.loads(Path(floor).read_text(encoding="utf-8")), floor)
          if floor else None)
    apply_gate(q, cm, ef, unwired, fb)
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
    g.add_argument("--floor", default=None, help="calibration json holding the D36 floor")
    r = sub.add_parser("refloor")
    r.add_argument("--calibration", required=True)
    r.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "refloor":
        res = refloor(a.calibration, a.out)
        fb = res["floor"]
        print(f"Floor: q {fb['quantile']} {fb['status']} (gate pass "
              f"{_f(fb['gate_test']['rate'])}, power {_f(fb['power']['assay_fail_rate'])})")
        return 0
    if a.cmd == "gate":
        st = gate_cmd(a.qc2, a.count_model, a.effects, a.unwired.split(","), a.md, a.floor)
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
