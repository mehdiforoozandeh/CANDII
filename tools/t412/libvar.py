"""Library variation (t412 plan v6, chunk C16; D17): the real between-cell variation of a library
around the per-assay training Average, fitted per assay, and the multiplier the generator draws.

Nothing here is tied to a cell type. The parameters are per assay (or per assay class, for an
assay with fewer than 10 training cells), and every library gets an independent random draw.

Model. A library of assay a has rate eta_a(i) x m(i), with eta_a the training Average (mean 1)
and m a log-normal multiplier with mean 1 over valid bins:

    log m(i) = field_logsd * F(i) + peak_logsd * w(i) * G(i) + const

F and G are independent standardized Gaussian fields with exponential autocorrelation
exp(-d / scale) (scale `field_scale_bp`, in [1e4, 1e6], and `peak_scale_bp`). w(i) in [0, 1] is
the peak weight: the 1 kb box mean of eta over its 95th percentile, clipped to 1, so the peak
term moves the peak heights and leaves the background alone.

Fit (`fit`, Solar; uniform-layer pooled training base rows outside the fold, chromosome chr8):
  1. Leave-one-out Average. `minicandi.dataset.build_average_h5` writes per track the SUM over
     training cells of counts x 1e6 / depth_reads of each cell's base view, with the summed
     measurement ids (attr `measurement_ids`) and their number (attr `n_cells`). For a track of
     cell c the Average is (sum - rate of the summed row of cell c) / (n_cells - 1).
  2. Global enrichment: at 1 kb, fit x ~ b + k (A - b) (b = control Average, flat for DNase-seq,
     ATAC-seq and the control itself; floor 0.02; least squares on log(. + c)).
  3. Residual r = log(x + c) - log(pred + c) at 1 kb and at 10 kb (both mean-1 scaled; c = 0.01).
  4. Peak blocks = 1 kb blocks in the top 5 % of the Average. Moments per track: the variance of
     r over peak blocks and its covariance at lags 1, 2, 4, 8 kb between peak blocks; the
     variance of r at 10 kb and its covariance at lags 10 kb to 1 Mb.
  5. Sampling-noise floor: the same residual between pr1 and pr2 of the track,
     d = log(pr1 + c) - log(pr2 + c); each half has twice the full track's relative variance,
     so the floor of the full track is var(d) / 4.
  6. Per assay, average the moments over tracks. Field: least squares of the block-averaged
     exponential covariance (lag 0 with the floor removed, lags 10 kb to 1 Mb) over a grid of
     scales in [1e4, 1e6]; sigma^2 in closed form. Peak: the same at 1 kb over peak blocks,
     after the floor and the field's share are removed, scales in [1e3, 2e4].

    python tools/t412/libvar.py fit --table <measurements.tsv> --average <Average h5> \
        --features <covstudy features h5> --exclude tools/t412/pefold_exclude.txt \
        --check-table <the Average's measurements.tsv> --out <dir> [--chroms chr8] [--workers N]
    python tools/t412/libvar.py validate --params <dir>/libvar_params.json ... --out <dir>
    python tools/t412/libvar.py report --dir <dir>          # writes <dir>/LIBVAR.md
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
from collections import defaultdict
from pathlib import Path

import numpy as np

RES = 25
B1 = 40                       # 1 kb in 25 bp bins
B10 = 10                      # 10 kb in 1 kb blocks
MIN_OK10 = 8                  # a 10 kb block needs 8 valid 1 kb blocks
PSEUDO = 0.01                 # pseudocount of the log residual, in units of the mean block
FLOOR = 0.02                  # enrichment-fit floor, in units of the mean-1 background
PEAK_Q = 0.95
PEAK_LAGS = (1, 2, 4, 8)                      # 1 kb blocks
FIELD_LAGS = (1, 2, 5, 10, 20, 50, 100)       # 10 kb blocks: 10 kb .. 1 Mb
FIELD_SCALE = (1e4, 1e6)   # widened from [1e4, 1e5] by the foreman (C16 retry 1)
PEAK_SCALE = (1e3, 2e4)
MIN_CELLS = 10                # A5: fewer training cells -> parameters of the assay class
NULL_SCALE_BP = 2000.0        # version-4 signal.jitter_scale_bp: the null arm's scale
CONTROL = "chipseq-control"
NO_BG = ("DNase-seq", "ATAC-seq", CONTROL)
SCHEMA = "t412.libvar.v1"
PARAM_KEYS = ("peak_logsd", "peak_scale_bp", "field_logsd", "field_scale_bp")


# ----------------------------------------------------------------------------- the draw

def exp_field(rng, n: int, scale_bins: float) -> np.ndarray:
    """A standardized Gaussian field over n bins with autocorrelation exp(-d / scale_bins).
    Circulant embedding on a coarse grid (step scale/8), linear interpolation to the bins,
    rescaled for the variance the interpolation loses. Pure numpy; float64."""
    n = int(n)
    if n <= 0:
        return np.zeros(0)
    scale = max(float(scale_bins), 1e-6)
    step = max(1, int(scale // 8))
    m = -(-n // step) + 2
    M = 1 << int(math.ceil(math.log2(2 * m)))
    j = np.arange(M)
    c = np.exp(-np.minimum(j, M - j) * step / scale)
    lam = np.clip(np.fft.fft(c).real, 0.0, None)
    z = rng.standard_normal(M) + 1j * rng.standard_normal(M)
    g = np.fft.fft(np.sqrt(lam / M) * z).real[:m]
    if step == 1:
        return g[:n]
    rho = math.exp(-step / scale)
    f = np.interp(np.arange(n) / step, np.arange(m), g)
    return f / math.sqrt(2.0 / 3.0 + rho / 3.0)


def box_mean(x: np.ndarray, w: int) -> np.ndarray:
    """Centered moving mean of width w (odd), edges averaged over the part inside."""
    w = max(1, int(w) | 1)
    n, h = x.shape[0], w // 2
    c = np.concatenate([[0.0], np.cumsum(x, dtype=np.float64)])
    i = np.arange(n)
    a, b = np.clip(i - h, 0, n), np.clip(i + h + 1, 0, n)
    return (c[b] - c[a]) / np.maximum(b - a, 1)


def peak_weight(eta: np.ndarray, valid: np.ndarray, res: int = RES) -> np.ndarray:
    """w in [0, 1]: the 1 kb box mean of eta over its 95th percentile on valid bins, clipped."""
    e = box_mean(np.asarray(eta, np.float64), max(1, int(round(1000 / res))))
    v = np.asarray(valid, bool)
    if not v.any():
        return np.ones(e.shape[0])
    q = float(np.quantile(e[v], PEAK_Q))
    if q <= 0:
        return np.ones(e.shape[0])
    return np.clip(e / q, 0.0, 1.0)


def draw(rng, eta, valid, peak_logsd, peak_scale_bp, field_logsd, field_scale_bp,
         res=25) -> np.ndarray:
    """Multiplier m(i) > 0 (float32) with mean 1 over valid bins; library signal = eta * m,
    renormalized. Zero SDs return all ones and consume no random numbers."""
    eta = np.asarray(eta)
    n = eta.shape[0]
    v = np.asarray(valid, bool)
    if field_logsd <= 0 and peak_logsd <= 0:
        return np.ones(n, np.float32)
    logm = np.zeros(n)
    if field_logsd > 0:
        logm += float(field_logsd) * exp_field(rng, n, float(field_scale_bp) / res)
    if peak_logsd > 0:
        logm += (float(peak_logsd) * peak_weight(eta, v, res)
                 * exp_field(rng, n, float(peak_scale_bp) / res))
    m = np.exp(logm - (logm[v].mean() if v.any() else logm.mean()))
    mu = float(m[v].mean()) if v.any() else float(m.mean())
    return (m / mu).astype(np.float32)


def to_priors(fit: dict) -> dict:
    """Flat priors keys of the generator (plan v6, Interface 2) from a libvar_params dict."""
    out = {"library.var_model": "fitted"}
    for a, p in sorted(fit["assays"].items()):
        for k in PARAM_KEYS:
            out[f"library.{k}.{a}"] = float(p[k])
    return out


# ----------------------------------------------------------------------------- fit helpers

def blocks(x: np.ndarray, valid: np.ndarray, w: int = B1) -> tuple:
    """(sums over w-bin blocks on the full grid, mask of blocks whose w bins are all valid)."""
    n = (x.shape[0] // w) * w
    xb = np.asarray(x[:n], np.float64).reshape(-1, w).sum(1)
    ok = np.asarray(valid[:n], bool).reshape(-1, w).all(1)
    return xb, ok


def coarsen(xb: np.ndarray, ok: np.ndarray, k: int = B10, min_ok: int = MIN_OK10) -> tuple:
    """Sums of k consecutive blocks over their ok blocks, scaled by k / n_ok; ok if n_ok >= min_ok."""
    n = (xb.shape[0] // k) * k
    s = np.where(ok[:n], xb[:n], 0.0).reshape(-1, k).sum(1)
    c = ok[:n].reshape(-1, k).sum(1)
    out = np.where(c > 0, s * k / np.maximum(c, 1), 0.0)
    return out, c >= min_ok


def _norm(x: np.ndarray, ok: np.ndarray) -> np.ndarray:
    m = float(x[ok].mean()) if ok.any() else 0.0
    return x / m if m > 0 else np.zeros_like(x)


def _pred(An, bn, ok, k):
    p = np.maximum(bn + k * (An - bn), FLOOR)
    return _norm(p, ok)


def enrich_k(xn, An, bn, ok) -> float:
    """Global enrichment k of x ~ b + k (A - b): least squares on log(. + c), log k in [-3, 3]."""
    lx = np.log(xn[ok] + PSEUDO)

    def sse(lk):
        return float(((lx - np.log(_pred(An, bn, ok, math.exp(lk))[ok] + PSEUDO)) ** 2).sum())

    grid = np.linspace(-3.0, 3.0, 61)
    best = grid[int(np.argmin([sse(g) for g in grid]))]
    fine = np.linspace(best - 0.1, best + 0.1, 41)
    return math.exp(float(fine[int(np.argmin([sse(g) for g in fine]))]))


def _lag_cov(r: np.ndarray, ok: np.ndarray, lags) -> list:
    """Mean of r[i] r[i+L] over i with ok[i] and ok[i+L] (r already centered)."""
    out = []
    for L in lags:
        if L >= r.shape[0]:
            out.append(float("nan"))
            continue
        w = ok[:-L] & ok[L:]
        out.append(float((r[:-L][w] * r[L:][w]).mean()) if w.sum() >= 10 else float("nan"))
    return out


def _resid(xn, pn):
    return np.log(xn + PSEUDO) - np.log(pn + PSEUDO)


def track_moments(x, A, b, p1, p2, valid) -> dict:
    """Per-track moments of the residual of x around the (leave-one-out) Average A.
    x, p1, p2: counts on the 25 bp grid; A: rate; b: background (None = flat); valid: bool."""
    valid = np.asarray(valid, bool)
    xb, ok = blocks(x, valid)
    Ab, _ = blocks(A, valid)
    ok = ok & (Ab > 0)
    bb = blocks(b, valid)[0] if b is not None else np.ones_like(Ab)
    p1b, p2b = blocks(p1, valid)[0], blocks(p2, valid)[0]
    xn, An, bn = _norm(xb, ok), _norm(Ab, ok), _norm(bb, ok)
    k = enrich_k(xn, An, bn, ok)
    pn = _pred(An, bn, ok, k)
    # 1 kb peak blocks
    peak = ok & (An >= np.quantile(An[ok], PEAK_Q))
    r1 = _resid(xn, pn)
    rc = np.where(peak, r1 - r1[peak].mean(), 0.0)
    d1 = _resid(_norm(p1b, ok), _norm(p2b, ok))[peak]
    # 10 kb blocks
    x10, ok10 = coarsen(xb, ok)
    p10 = coarsen(pn, ok)[0]
    q1, _ = coarsen(p1b, ok)
    q2, _ = coarsen(p2b, ok)
    r10 = _resid(_norm(x10, ok10), _norm(p10, ok10))
    r10c = np.where(ok10, r10 - r10[ok10].mean(), 0.0)
    d10 = _resid(_norm(q1, ok10), _norm(q2, ok10))[ok10]
    return {"k": k, "n_peak": int(peak.sum()), "n10": int(ok10.sum()),
            "v1p": float(rc[peak].var()), "c1p": _lag_cov(rc, peak, PEAK_LAGS),
            "f1p": float(d1.var() / 4.0),
            "v10": float(r10c[ok10].var()), "c10": _lag_cov(r10c, ok10, FIELD_LAGS),
            "f10": float(d10.var() / 4.0)}


def block_cov(ell: float, T: float, L: float) -> float:
    """Covariance of means over blocks of length T at lag L (a multiple of T, 0 included) of a
    unit-variance field with autocorrelation exp(-d / ell)."""
    a = T / ell
    if L == 0:
        return 2.0 / (a * a) * (a - 1.0 + math.exp(-a))
    return math.exp(-L / ell) * (math.exp(a) + math.exp(-a) - 2.0) / (a * a)


def fit_exp_cov(C: dict, T: float, scale_range: tuple, n_grid: int = 201) -> tuple:
    """Least squares of sigma^2 * block_cov(ell, T, L) to {L_bp: covariance}; ell on a log grid
    in scale_range, sigma^2 >= 0 in closed form. -> (sigma^2, ell)."""
    Ls = [L for L, c in sorted(C.items()) if np.isfinite(c)]
    y = np.array([C[L] for L in Ls])
    best = (0.0, float(scale_range[0]), float("inf"))
    for ell in np.geomspace(scale_range[0], scale_range[1], n_grid):
        g = np.array([block_cov(ell, T, L) for L in Ls])
        s2 = max(0.0, float(g @ y) / float(g @ g)) if g @ g > 0 else 0.0
        e = float(((y - s2 * g) ** 2).sum())
        if e < best[2]:
            best = (s2, float(ell), e)
    return best[0], best[1]


def combine(moments: list) -> dict:
    """Assay parameters from a list of per-track moments (plan v6, `libvar_params.json`)."""
    def mean(key, i=None):
        v = [m[key] if i is None else m[key][i] for m in moments]
        v = [x for x in v if np.isfinite(x)]
        return float(np.mean(v)) if v else float("nan")

    v10, f10 = mean("v10"), mean("f10")
    C10 = {0.0: v10 - f10}
    C10.update({L * B10 * 1000.0: mean("c10", i) for i, L in enumerate(FIELD_LAGS)})
    s2f, ellf = fit_exp_cov(C10, B10 * 1000.0, FIELD_SCALE)
    v1, f1 = mean("v1p"), mean("f1p")
    C1 = {0.0: v1 - f1 - s2f * block_cov(ellf, 1000.0, 0.0)}
    C1.update({L * 1000.0: mean("c1p", i) - s2f * block_cov(ellf, 1000.0, L * 1000.0)
               for i, L in enumerate(PEAK_LAGS)})
    s2p, ellp = fit_exp_cov(C1, 1000.0, PEAK_SCALE)
    s2u, ellu = fit_exp_cov(C10, B10 * 1000.0, (1e4, 1e7))
    c0 = C10[0.0]
    lags = [L * B10 * 1000.0 for L in FIELD_LAGS]
    g0 = block_cov(ellf, 1e4, 0.0)
    return {"n_tracks": len(moments),
            "peak_logsd": math.sqrt(s2p), "peak_scale_bp": ellp,
            "field_logsd": math.sqrt(s2f), "field_scale_bp": ellf,
            "field_unbounded": {"field_logsd": math.sqrt(s2u), "field_scale_bp": ellu},
            "noise_floor_logsd": math.sqrt(max(f1, 0.0)),
            "noise_floor_logsd_10kb": math.sqrt(max(f10, 0.0)),
            "resid_logsd_peak": math.sqrt(max(v1, 0.0)),
            "resid_logsd_10kb": math.sqrt(max(v10, 0.0)),
            "enrich_logk_sd": float(np.std([math.log(m["k"]) for m in moments])),
            "field_acf": {"lags_bp": lags,
                          "real": [C10[L] / c0 if c0 > 0 else float("nan") for L in lags],
                          "fit": [block_cov(ellf, 1e4, L) / g0 for L in lags]}}


def fit_tracks(tracks: list) -> dict:
    """Parameters from in-memory tracks: dicts with x, A, b (or None), p1, p2, valid."""
    return combine([track_moments(t["x"], t["A"], t.get("b"), t["p1"], t["p2"], t["valid"])
                    for t in tracks])


# ----------------------------------------------------------------------------- Solar side

def _tools():
    tools = Path(__file__).resolve().parents[1]
    if str(tools) not in sys.path:
        sys.path.insert(0, str(tools))
    from t412 import realism as RL
    from t412.covfx import common as CM
    return RL, CM


def _xids(path) -> set:
    return {ln.split("#", 1)[0].strip() for ln in open(path, encoding="utf-8")} - {""}


def base_rows(rows, xids, roles=("train",)) -> list:
    """Uniform-layer pooled base rows outside the fold, one per (cell, assay)."""
    RL, _ = _tools()
    best = {}
    for r in rows:
        if (r.get("layer") != "uniform" or r.get("unit") != "pooled"
                or (r.get("arm_knob") or "").strip() or r.get("in_eic") not in roles
                or RL.excluded(r, xids)):
            continue
        key = (r.get("cell", ""), r["assay"])
        if key not in best or r["measurement_id"] < best[key]["measurement_id"]:
            best[key] = r
    return sorted(best.values(), key=lambda r: (r["assay"], r["measurement_id"]))


def table_check(table, other, xids) -> dict:
    """Step 0: the fold-free training base rows of the two tables (measurement_id, sha256)."""
    RL, _ = _tools()

    def key(path):
        return sorted((r["measurement_id"], r.get("sha256", ""))
                      for r in RL.read_tsv(path)
                      if r.get("in_eic") == "train" and not (r.get("arm_knob") or "").strip()
                      and not RL.excluded(r, xids))
    a, b = key(table), key(other)
    return {"table": str(table), "average_table": str(other), "n_rows": len(a),
            "n_rows_average_table": len(b), "identical": a == b}


def _h5(path):
    import h5py
    return h5py.File(path, "r")


def _read(path, chrom, n) -> np.ndarray:
    with _h5(path) as f:
        v = f[chrom][:n].astype(np.float64)
    out = np.zeros(n)
    out[: v.shape[0]] = v
    return out


def _feat_valid(features, chrom) -> np.ndarray:
    with _h5(features) as f:
        return f["valid"][chrom][:].astype(bool)


def _strip(p):
    return p[3:] if p.startswith("h5:") else p


def _sibling(path, name):
    return str(Path(path).with_name(name))


def _avg_group(average, assay, chrom, n):
    """(sum of rates, n_cells, measurement_ids) of one Average track on one chromosome."""
    with _h5(average) as f:
        if assay not in f:
            return None, 0, []
        g = f[assay]
        s = np.zeros(n)
        v = g[chrom][:n].astype(np.float64)
        s[: v.shape[0]] = v
        mids = [m.decode() if isinstance(m, bytes) else str(m)
                for m in g.attrs.get("measurement_ids", [])]
        return s, int(g.attrs["n_cells"]), mids


def _fit_one(task) -> dict:
    row, rows_by_mid, average, features, chroms = task
    a = row["assay"]
    mom, info = [], {"measurement_id": row["measurement_id"], "assay": a,
                     "assay_class": row.get("assay_class", ""), "cell": row.get("cell", "")}
    for chrom in chroms:
        valid = _feat_valid(features, chrom)
        n = valid.shape[0]
        S, ncell, mids = _avg_group(average, a, chrom, n)
        if S is None or ncell < 2:
            return {**info, "skip": "no Average or one cell"}
        own = [m for m in mids if rows_by_mid.get(m, {}).get("cell") == row.get("cell")]
        if own:
            o = rows_by_mid[own[0]]
            rate = _read(_strip(o["counts_path"]), chrom, n) * (1e6 / float(o["depth_reads"]))
            A = (S - rate) / (ncell - 1)
            info.update(loo=True, own_average_row=own[0],
                        own_is_fit_row=own[0] == row["measurement_id"])
        else:
            A = S / ncell
            info.update(loo=False, own_average_row="", own_is_fit_row=False)
        A = np.maximum(A, 0.0)
        b = None
        if a not in NO_BG:
            b = _avg_group(average, CONTROL, chrom, n)[0]
        cp = _strip(row["counts_path"])
        x = _read(cp, chrom, n)
        p1, p2 = _read(_sibling(cp, "pr1.h5"), chrom, n), _read(_sibling(cp, "pr2.h5"), chrom, n)
        mom.append(track_moments(x, A, b, p1, p2, valid))
    m = mom[0] if len(mom) == 1 else {
        k: (float(np.mean([q[k] for q in mom])) if not isinstance(mom[0][k], list)
            else list(np.mean([q[k] for q in mom], 0))) for k in mom[0]}
    return {**info, "moments": m}


def _header(table, chroms, xids, job_ids) -> dict:
    _, CM = _tools()
    return {"schema": SCHEMA, "git_sha": CM._git_sha(),
            "slurm_job_ids": list(job_ids), "table": Path(table).parent.name,
            "layer": "uniform", "n_excluded_experiments": len(xids), "chroms": list(chroms)}


def _job_ids() -> list:
    ids = [j for j in os.environ.get("T412_JOB_IDS", "").split(",") if j]
    if os.environ.get("SLURM_JOB_ID") and os.environ["SLURM_JOB_ID"] not in ids:
        ids.append(os.environ["SLURM_JOB_ID"])
    return ids


def run_fit(table, average, features, exclude, out, check_table=None, chroms=("chr8",),
            workers=8) -> dict:
    RL, _ = _tools()
    xids = _xids(exclude)
    rows = RL.read_tsv(table)
    by_mid = {r["measurement_id"]: r for r in rows}
    fit_rows = base_rows(rows, xids)
    with mp.Pool(workers) as pool:
        res = []
        for i, r in enumerate(pool.imap(_fit_one, [(r, by_mid, average, features, tuple(chroms))
                                                   for r in fit_rows], chunksize=1)):
            res.append(r)
            print(f"fit {i + 1}/{len(fit_rows)} {r['assay']} {r['measurement_id']}", flush=True)
    ok = [r for r in res if "moments" in r]
    by_assay, by_class = defaultdict(list), defaultdict(list)
    cells, ccells, cls_of = defaultdict(set), defaultdict(set), {}
    for r in ok:
        by_assay[r["assay"]].append(r["moments"])
        by_class[r["assay_class"]].append(r["moments"])
        cells[r["assay"]].add(r["cell"])
        ccells[r["assay_class"]].add(r["cell"])
        cls_of[r["assay"]] = r["assay_class"]
    classes = {c: {"source": "class", "n_cells": len(ccells[c]), **combine(m)}
               for c, m in sorted(by_class.items())}
    assays = {}
    for a, m in sorted(by_assay.items()):
        if len(cells[a]) >= MIN_CELLS:
            assays[a] = {"source": "assay", "n_cells": len(cells[a]), **combine(m)}
        else:
            own = combine(m)
            assays[a] = {**classes[cls_of[a]], "source": "class", "n_cells": len(cells[a]),
                         "n_tracks": own["n_tracks"],
                         "own_fit": {k: own[k] for k in PARAM_KEYS}}
        assays[a]["assay_class"] = cls_of[a]
    for r in res:                     # one training cell: no leave-one-out Average; class fit
        if "moments" not in r and r["assay"] not in assays and r["assay_class"] in classes:
            assays[r["assay"]] = {**classes[r["assay_class"]], "source": "class", "n_cells": 1,
                                  "n_tracks": 0, "assay_class": r["assay_class"]}
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    params = {**_header(table, chroms, xids, _job_ids()),
              "average": str(average), "features": str(features),
              "method": {"pseudocount": PSEUDO, "peak_quantile": PEAK_Q, "floor": FLOOR,
                         "peak_lags_bp": [L * 1000 for L in PEAK_LAGS],
                         "field_lags_bp": [L * B10 * 1000 for L in FIELD_LAGS],
                         "field_scale_range_bp": list(FIELD_SCALE),
                         "peak_scale_range_bp": list(PEAK_SCALE), "min_cells": MIN_CELLS},
              "table_check": table_check(table, check_table, xids) if check_table else None,
              "n_tracks": len(ok), "n_loo": sum(1 for r in ok if r["loo"]),
              "n_own_is_fit_row": sum(1 for r in ok if r["own_is_fit_row"]),
              "skipped": [r["measurement_id"] for r in res if "moments" not in r],
              "assays": assays, "classes": classes}
    (out / "libvar_params.json").write_text(json.dumps(_clean(params), indent=1) + "\n")
    with open(out / "tracks.tsv", "w", newline="") as fh:
        cols = ["measurement_id", "assay", "assay_class", "cell", "loo", "own_is_fit_row", "k",
                "resid_logsd_peak", "floor_logsd_peak", "resid_logsd_10kb", "floor_logsd_10kb",
                "acf_10kb", "acf_100kb", "acf_1mb"]
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in ok:
            m = r["moments"]
            v = m["v10"]
            w.writerow([r["measurement_id"], r["assay"], r["assay_class"], r["cell"], r["loo"],
                        r["own_is_fit_row"], _f(m["k"]), _f(math.sqrt(m["v1p"])),
                        _f(math.sqrt(m["f1p"])), _f(math.sqrt(v)), _f(math.sqrt(m["f10"])),
                        _f(m["c10"][0] / v), _f(m["c10"][3] / v), _f(m["c10"][6] / v)])
    return params


# ----------------------------------------------------------------------------- validation

def synth_counts(rng, lam, valid, total, w=8) -> np.ndarray:
    """Coverage-like counts: Poisson fragment starts at rate lam (valid bins only), each covering
    w bins, scaled so that the expected total coverage is `total`."""
    u = np.where(valid, np.maximum(lam, 0.0), 0.0)
    s = float(u.sum())
    if s <= 0 or total <= 0:
        return np.zeros(lam.shape[0])
    units = rng.poisson(u * (total / w / s)).astype(np.float64)
    c = np.concatenate([[0.0], np.cumsum(units)])
    n = units.shape[0]
    i = np.arange(n)
    hi = np.clip(i + w // 2 + 1, 0, n)
    lo = np.clip(i + w // 2 + 1 - w, 0, n)
    return (c[hi] - c[lo]) * valid


def _pct(v, q):
    v = [x for x in v if np.isfinite(x)]
    return float(np.percentile(v, q)) if v else float("nan")


VAL_STATS = ("acf_10kb", "acf_100kb", "pearson_1kb")
ARMS = ("average", "fitted", "null")


def _arm_params(arm, p):
    if arm == "average":
        return (0.0, 1.0, 0.0, 1.0)
    tot = math.sqrt(p["peak_logsd"] ** 2 + p["field_logsd"] ** 2)
    if arm == "null":
        return (0.0, 1.0, tot, NULL_SCALE_BP)
    return (p["peak_logsd"], p["peak_scale_bp"], p["field_logsd"], p["field_scale_bp"])


def _val_assay(task) -> dict:
    (a, ai, p, real, val, average, features, chroms, n_syn, seed_sets) = task
    RL, CM = _tools()
    F = RL.load_features(features, chroms)
    valid = F["valid"]
    parts = []
    for c, n in zip(F["chroms"], F["lens"]):
        S, ncell, _ = _avg_group(average, a, c, n)
        parts.append(S / max(ncell, 1))
    eta = np.concatenate(parts) * valid
    eta = eta / max(float(eta[valid].mean()), 1e-12)
    rs = {}
    for r in real:
        x = RL.load_counts(_strip(r["counts_path"]), F)
        rs[r["measurement_id"]] = (r, RL.track_stats(x, F), float(x[valid].sum()))
    vids = [r["measurement_id"] for r in val]
    ref = {s: [] for s in VAL_STATS}
    for mid, (r, st, _) in rs.items():
        ref["acf_10kb"].append(st["acf_10kb"])
        ref["acf_100kb"].append(st["acf_100kb"])
    for v in vids:
        for mid, (r, st, _) in rs.items():
            if mid != v and r.get("cell") != rs[v][0].get("cell"):
                ref["pearson_1kb"].append(CM._pearson(rs[v][1]["l1k"], st["l1k"]))
    rng_ref = {s: (_pct(ref[s], 10), _pct(ref[s], 90), len([x for x in ref[s] if np.isfinite(x)]))
               for s in VAL_STATS}
    out = {"assay": a, "n_real": len(rs), "n_val": len(vids),
           "real": {s: {"lo": rng_ref[s][0], "hi": rng_ref[s][1], "n": rng_ref[s][2]}
                    for s in VAL_STATS}, "arms": {}}
    for ss in seed_sets:
        for arm in ARMS:
            vals = {s: [] for s in VAL_STATS}
            for j in range(n_syn):
                v = vids[j % len(vids)]
                vr, _, total = rs[v]
                fl = float(vr.get("frag_len") or 0) or 200.0
                w = max(1, int(round(fl / RES)))
                rng_m = np.random.default_rng([ss, ai, j, 1])
                rng_u = np.random.default_rng([ss, ai, j, 2])
                m = draw(rng_m, eta, valid, *_arm_params(arm, p))
                x = synth_counts(rng_u, eta * m, valid, total, w)
                st = RL.track_stats(x, F)
                vals["acf_10kb"].append(st["acf_10kb"])
                vals["acf_100kb"].append(st["acf_100kb"])
                vals["pearson_1kb"].extend(CM._pearson(st["l1k"], rs[q][1]["l1k"]) for q in vids)
            res = {}
            for s in VAL_STATS:
                med = float(np.median(vals[s]))
                lo, hi, nr = rng_ref[s]
                res[s] = {"median": med, "inside": (bool(lo <= med <= hi) if nr >= 3 else None)}
            ins = [res[s]["inside"] for s in VAL_STATS]
            res["inside"] = None if any(i is None for i in ins) else all(ins)
            out["arms"].setdefault(str(ss), {})[arm] = res
    return out


def run_validate(params, table, average, features, exclude, out, chroms=("chr21",), n_syn=8,
                 seed_sets=(0, 1), workers=8) -> dict:
    RL, _ = _tools()
    P = json.loads(Path(params).read_text())
    xids = _xids(exclude)
    rows = RL.read_tsv(table)
    real = base_rows(rows, xids, roles=("train", "val"))
    by = defaultdict(list)
    for r in real:
        by[r["assay"]].append(r)
    with _h5(average) as f:
        have = set(f)
    tasks = []
    for ai, a in enumerate(sorted(by)):
        val = [r for r in by[a] if r["in_eic"] == "val"]
        if not val or a not in P["assays"] or a not in have:
            continue
        tasks.append((a, ai, P["assays"][a], by[a], val, average, features, tuple(chroms),
                      n_syn, tuple(seed_sets)))
    with mp.Pool(workers) as pool:
        res = []
        for r in pool.imap(_val_assay, tasks, chunksize=1):
            res.append(r)
            print(f"validate {len(res)}/{len(tasks)} {r['assay']}", flush=True)
    counts = {}
    for ss in seed_sets:
        for arm in ARMS:
            ev = [r["arms"][str(ss)][arm]["inside"] for r in res]
            counts.setdefault(str(ss), {})[arm] = {"inside": sum(1 for e in ev if e),
                                                    "of": sum(1 for e in ev if e is not None)}
    xh = _header(table, chroms, xids, _job_ids())
    doc = {**xh, "schema": "t412.libvar_val.v1",
           "params": str(params), "params_sha256": hashlib.sha256(
               Path(params).read_bytes()).hexdigest(), "n_syn": n_syn,
           "seed_sets": list(seed_sets), "null_scale_bp": NULL_SCALE_BP,
           "real_reference": "uniform pooled base rows (train and val) outside the fold; "
                             "pearson_1kb pairs a val track with a real track of another cell",
           "counts": counts, "assays": {r["assay"]: r for r in res}}
    Path(out).mkdir(parents=True, exist_ok=True)
    (Path(out) / "validation.json").write_text(json.dumps(_clean(doc), indent=1) + "\n")
    return doc


# ----------------------------------------------------------------------------- report

def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (np.floating, float)):
        return None if not math.isfinite(float(o)) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


def _f(x, d=3) -> str:
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "nan"
    if isinstance(x, bool):
        return str(x)
    return f"{x:.{d}g}"


def report(d) -> str:
    d = Path(d)
    P = json.loads((d / "libvar_params.json").read_text())
    V = json.loads((d / "validation.json").read_text())
    tc = P.get("table_check") or {}
    L = ["# Library variation around the Average (t412 plan v6, chunk C16)", "",
         f"Fit: `tools/t412/libvar.py fit` at git {P['git_sha'][:10]}, Slurm job(s) "
         f"{', '.join(P['slurm_job_ids'])}; table `{P['table']}`, layer `{P['layer']}`, "
         f"pooled training base rows, {P['n_excluded_experiments']} fold experiments excluded, "
         f"chromosome(s) {', '.join(P['chroms'])}; {P['n_tracks']} tracks, "
         f"{P.get('n_loo')} with a leave-one-out Average (own row = the fitted row in "
         f"{P.get('n_own_is_fit_row')}); skipped: {len(P['skipped'])}. Validation: "
         f"chromosome(s) {', '.join(V['chroms'])}, job(s) {', '.join(V['slurm_job_ids'])}.", "",
         "## Step 0: the Average's table", "",
         f"The fold-free training base rows (measurement_id, sha256) of "
         f"`{Path(tc.get('average_table', '?')).parent.name}` (the table behind the Average) and "
         f"`{Path(tc.get('table', '?')).parent.name}`: {tc.get('n_rows_average_table')} and "
         f"{tc.get('n_rows')} rows, identical = {tc.get('identical')}. "
         + ("The fit uses the existing Average `" + Path(P['average']).name + "`."
            if tc.get("identical") else "THEY DIFFER: rebuild the Average before using this fit."),
         "", "## Method", "",
         "A library of assay a has rate eta_a x m, with eta_a the training Average (mean 1) and "
         "m a log-normal multiplier with mean 1: log m = field_logsd x F + peak_logsd x w x G. F "
         "and G are standardized Gaussian fields with exponential autocorrelation (scales "
         "field_scale_bp in [1e4, 1e6] and peak_scale_bp in [1e3, 2e4]). w is the peak weight "
         "(the 1 kb Average over its 95th percentile, clipped to 1). Parameters are per assay; "
         "every library draws its own m, so no cell type is encoded.", "",
         "Each fitted track is compared with its leave-one-out Average (the Average file holds "
         "the sum of counts x 1e6 / depth_reads over training cells; the row of the track's own "
         "cell is subtracted and the sum divided by n_cells - 1). Its global enrichment k is "
         "removed first (fit x ~ b + k (A - b) at 1 kb, b = control Average). The residual "
         "r = log(x + 0.01) - log(pred + 0.01) on mean-1 blocks gives two sets of moments: at "
         "1 kb over peak blocks (top 5 % of the Average), the variance and the covariance at "
         "1-8 kb; at 10 kb over all valid blocks, the variance and the covariance at 10 kb-1 Mb. "
         "The SD across cells at peak blocks is computed as the pooled per-track variance of the "
         "centered residual. The sampling-noise floor is var(log(pr1 + c) - log(pr2 + c)) / 4 "
         "at the same blocks and is subtracted from the lag-0 variance. The field is the "
         "least-squares block-averaged exponential covariance over lag 0 and the lags; the peak "
         "term is fitted the same way at 1 kb after the field's share is removed. An assay with "
         f"fewer than {P['method']['min_cells']} training cells takes its class parameters (A5).",
         "", "## Per-assay parameters", "",
         "| assay | source | cells | tracks | peak_logsd | peak_scale_bp | field_logsd | "
         "field_scale_bp | floor (1 kb peak) | resid SD 1 kb peak | resid SD 10 kb | "
         "real ACF 10k/100k/1M | fit ACF 10k/100k/1M |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for a, p in sorted(P["assays"].items()):
        ac = p["field_acf"]
        ix = [0, 3, 6]
        L.append(f"| {a} | {p['source']} | {p['n_cells']} | {p['n_tracks']} | "
                 f"{_f(p['peak_logsd'])} | {_f(p['peak_scale_bp'], 4)} | {_f(p['field_logsd'])} | "
                 f"{_f(p['field_scale_bp'], 4)} | {_f(p['noise_floor_logsd'])} | "
                 f"{_f(p['resid_logsd_peak'])} | {_f(p['resid_logsd_10kb'])} | "
                 + "/".join(_f(ac["real"][i], 2) for i in ix) + " | "
                 + "/".join(_f(ac["fit"][i], 2) for i in ix) + " |")
    L += ["", "Field scale with the upper bound lifted to 1e7 bp (reported only; the foreman "
          "widened field_scale_bp to [1e4, 1e6]):", "",
          "| assay | field_logsd | field_scale_bp |", "|---|---|---|"]
    for a, p in sorted(P["assays"].items()):
        if p["source"] == "assay":
            u = p["field_unbounded"]
            L.append(f"| {a} | {_f(u['field_logsd'])} | {_f(u['field_scale_bp'], 4)} |")
    L += ["", "Class fits (used by assays with source = class):", "",
          "| class | cells | tracks | peak_logsd | peak_scale_bp | field_logsd | field_scale_bp |",
          "|---|---|---|---|---|---|---|"]
    for c, p in sorted(P["classes"].items()):
        L.append(f"| {c} | {p['n_cells']} | {p['n_tracks']} | {_f(p['peak_logsd'])} | "
                 f"{_f(p['peak_scale_bp'], 4)} | {_f(p['field_logsd'])} | "
                 f"{_f(p['field_scale_bp'], 4)} |")
    L += ["", "## Validation on held-out (val) cells", "",
          f"Per assay with a val track and an Average track: {V['n_syn']} synthetic tracks per "
          "arm on the validation chromosome(s), each eta x m scaled to a val track's total "
          "coverage, as Poisson fragments covering frag_len / 25 bins (200 bp when frag_len is "
          "empty). Arms: `average` (m = 1), `fitted` (m = draw with the fitted parameters), "
          "`null` (one field with the same total log SD, sqrt(peak^2 + field^2), at the unfitted "
          f"version-4 scale {V['null_scale_bp']:g} bp). The arms share their random numbers. "
          "Statistics: acf_10kb, acf_100kb (log1p CPM, 25 bp; `realism.track_stats`) and the "
          "Pearson of log1p CPM at 1 kb with each val track. Real range: 10th to 90th percentile "
          "over " + V["real_reference"] + ". An assay is inside when the synthetic median of all "
          "three statistics is inside the real range.",
          "", "| assay | val | real | stat | real 10-90 | average | fitted | null |",
          "|---|---|---|---|---|---|---|---|"]
    s0 = str(V["seed_sets"][0])
    for a, r in sorted(V["assays"].items()):
        for s in VAL_STATS:
            rr = r["real"][s]
            cells = []
            for arm in ARMS:
                e = r["arms"][s0][arm][s]
                mark = "" if e["inside"] is None else (" in" if e["inside"] else " out")
                cells.append(f"{_f(e['median'])}{mark}")
            L.append(f"| {a} | {r['n_val']} | {r['n_real']} | {s} | {_f(rr['lo'])} to "
                     f"{_f(rr['hi'])} | " + " | ".join(cells) + " |")
    L += ["", "Assays inside the real range on all three statistics, per seed set (the second "
          "seed set is the noise floor of these counts):", "",
          "| seed set | average | fitted | null |", "|---|---|---|---|"]
    for ss in V["seed_sets"]:
        c = V["counts"][str(ss)]
        L.append(f"| {ss} | " + " | ".join(f"{c[a]['inside']} of {c[a]['of']}" for a in ARMS)
                 + " |")
    L += ["", "Limits of this check. (1) The synthetic noise is Poisson fragments without "
          "overdispersion (the fitted NB of chunk C14 is not used here), so a synthetic track is "
          "less noisy than a real one at the same depth; this raises its acf_10kb. (2) Each "
          "assay has 1 to 3 val tracks, so the real ranges come mostly from training tracks. "
          "(3) The arms carry no library enrichment spread (k = 1). (4) An assay with one "
          "training cell has no leave-one-out Average; it takes its class fit (n_tracks = 0).",
          "", "Assays with source = class have no fit of their own; for the others the "
          "unbounded scale above shows whether the [1e4, 1e6] bound still binds."]
    c = V["counts"][s0]
    L += ["", f"Library variation: fitted {c['fitted']['inside']} of {c['fitted']['of']} assays "
          f"inside the real range (Average alone {c['average']['inside']}, null field "
          f"{c['null']['inside']})"]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("fit", "validate"):
        p = sub.add_parser(name)
        p.add_argument("--table", required=True)
        p.add_argument("--average", required=True)
        p.add_argument("--features", required=True)
        p.add_argument("--exclude", required=True)
        p.add_argument("--out", required=True)
        p.add_argument("--chroms", default="chr8" if name == "fit" else "chr21")
        p.add_argument("--workers", type=int, default=8)
        if name == "fit":
            p.add_argument("--check-table")
        else:
            p.add_argument("--params", required=True)
            p.add_argument("--n-syn", type=int, default=8)
            p.add_argument("--seed-sets", default="0,1")
    p = sub.add_parser("report")
    p.add_argument("--dir", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "fit":
        run_fit(a.table, a.average, a.features, a.exclude, a.out, a.check_table,
                tuple(a.chroms.split(",")), a.workers)
    elif a.cmd == "validate":
        run_validate(a.params, a.table, a.average, a.features, a.exclude, a.out,
                     tuple(a.chroms.split(",")), a.n_syn,
                     tuple(int(s) for s in a.seed_sets.split(",")), a.workers)
    else:
        Path(a.dir, "LIBVAR.md").write_text(report(a.dir))
    return 0


if __name__ == "__main__":
    sys.exit(main())
