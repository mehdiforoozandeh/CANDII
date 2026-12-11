"""Per-assay NB dispersion trend at 25 bp (D16) and the single-track count-model reference of
QC v2 (D15). Plan v6, chunk C14 (`.orchestrate/plan_v6.md`).

    python tools/t412/noisefit.py fit       --data D --exclude X --out noise_params.json \
        [--chroms chr1,chr8] [--workers 8] [--boot 200] [--seed 0] [--git-sha S] [--job-ids J]
    python tools/t412/noisefit.py reference --data D --exclude X --out countmodel_ref.json \
        [--chroms chr21] [--workers 8] [--git-sha S] [--job-ids J]
    python tools/t412/noisefit.py check     --synthetic <tables dir> --reference countmodel_ref.json \
        --data D --out countmodel.json [--chroms chr21] [--workers 8]
    python tools/t412/noisefit.py svg       --params noise_params.json --out fig_phi.svg
    python tools/t412/noisefit.py report    --dir <results folder>

Rows: `measurements.tsv` of `--data`/tables/eic_v1_3_2_c3, uniform layer only (A6), every fold
experiment removed (`realism.excluded`, the rule of `common.load_rows`).

fit (dispersion, var = mu + phi mu^2)
  Pairs: `br*` base units of one experiment (`common.replicate_pairs`) that differ in neither
  antibody, donor, read length nor run type. Train pairs fit; val pairs feed the zero test.
  Per pair, on the valid bins of `--chroms`: the depth ratio c = sum x1 / sum x2; the proxy of
  the mean is the assay Average (mean 1) times the pair's mean count at the common depth (the
  geometric mean of the two depths), so it holds no noise of the pair; bins fall into K
  log-spaced strata of that proxy (MU_EDGES). Per stratum, with D = x1 - alpha - beta x2:
      phi = (sum D^2 - sum x1 - beta^2 sum x2) / (2 beta sum x1 x2 + n alpha^2)
  (the excess of the second moment of D over its Poisson value, over the summed squared means;
  sum x1 x2 estimates sum mu1 mu2 because the replicates are independent given the means).
  Main estimator: alpha = 0, beta = c. Pairs pool by summing numerator and denominator;
  `phi_lo`/`phi_hi` are the 5th/95th percentiles over a bootstrap of experiments.
  `mu_obs` is the pooled mean count of the stratum at the common depth; the trend
  phi(mu) = a0 + a1 / mu (a0, a1 >= 0) is fitted by weighted least squares on (mu_obs, phi).
  Negative control (`phi_pr_control`): the same estimator on pr1.h5 against pr2.h5 of x1's
  row; the halves are binomial given the total, so it must be near 0.
  Library control (`phi_libadj`, `lib_remaining`): alpha, beta from the least-squares line of
  the 1 kb sums of x1 on those of x2 (alpha = intercept / 40); `lib_remaining` = median over
  strata of phi_libadj / phi.
  Zero test: per stratum and track (both tracks of each held-out pair), the observed zero
  fraction against the zero fraction of the NB with the stratum's moments (mean m, phi_m =
  (var - m) / m^2; Poisson when phi_m <= 0). `max_abs_diff` = the largest |obs - exp|;
  `verdict` = "zinb" when the largest excess (obs - exp) is above 0.02, then
  `zi` = the bin-weighted mean of max(0, (obs - exp) / (1 - exp)).
  An assay with fewer than 3 held-out pairs takes the zero test of its class.
  `source` = "assay" when the assay has >= 5 train pairs and >= 10 training cells (A5), else
  the fields come from its assay class.

reference / check (count-model layer of QC v2)
  Per track, on the valid bins of `--chroms`: the local mean of bin i is the mean of bins
  i-20..i+20 with i-8..i+8 left out (24 bins, all valid); bins fall into the same K strata by
  that local mean; per stratum with >= 200 bins: fano = var / mean and the zero fraction.
  reference: per assay, the 5th/95th percentile over the real training base tracks (pooled
  unit; per class when the assay has < 10 tracks) at each grid point with >= 5 tracks.
  A track (or a synthetic assay, with the per-point median over its tracks) passes when at
  least 80 % of the grid points with data (fano and zero together) lie inside.
  Calibration (`calibrate`): val base tracks scored with the statistic of `check` (the
  per-assay median curve, `assay_event`); exact and resampled event sets, pass rate against
  the band [0.80, 0.97].
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import multiprocessing as mp
import os
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

K = 16
MU_EDGES = np.logspace(math.log10(0.03), math.log10(300.0), K + 1)
MU_GRID = np.sqrt(MU_EDGES[:-1] * MU_EDGES[1:])
TABLE = "eic_v1_3_2_c3"
LAYER = "uniform"
N_EXCLUDED = 15
BLOCK = 40                     # 1 kb in 25 bp bins
MIN_PAIRS = 5                  # fewer train pairs -> class fit
MIN_CELLS = 10                 # fewer training cells -> class fit (A5)
MIN_STRATUM_BINS = 2000        # pooled bins for a noise stratum to count
ZERO_GAP = 0.02
MIN_HELD_PAIRS = 3             # fewer held-out pairs of an assay -> the class zero test
LM_HALF, LM_GAP = 20, 8        # local mean: +/- 500 bp, the centre +/- 200 bp left out
MIN_CURVE_BINS = 200
MIN_REF_TRACKS = 5
MIN_REF_ASSAY = 10
GRID_PASS = 0.80
MIN_CAL_TRACKS = 3             # val tracks of an assay for an exact calibration event
MIN_CAL_EVENTS = 10            # fewer exact events -> the status uses the resampled rate
CAL_SIZE = 2                   # subset size of the resampled calibration (see cal_events)
CAL_DRAWS = 200
BAND = (0.80, 0.97)


# ----------------------------------------------------------------------------- Interface 2

def phi_trend(mu, a0, a1) -> np.ndarray:
    """NB dispersion at mean count mu: a0 + a1 / max(mu, 1e-6)."""
    return a0 + a1 / np.maximum(np.asarray(mu, np.float64), 1e-6)


def units_size(lam_units, cover_bins, a0, a1) -> np.ndarray:
    """NB size per bin for unit draws, so that coverage counts (one unit covers `cover_bins`
    bins) have dispersion phi_trend(cover_bins * lam_units): size = 1 / (cover_bins * phi)."""
    c = float(cover_bins)
    phi = np.maximum(phi_trend(c * np.asarray(lam_units, np.float64), a0, a1), 1e-8)
    return 1.0 / (c * phi)


def to_priors(fit: dict) -> dict:
    """Flat priors keys of a noise_params.json dict (`noise.model` = "trend")."""
    out = {"noise.model": "trend"}
    for a, e in sorted(fit["assays"].items()):
        out[f"noise.a0.{a}"] = float(e["a0"])
        out[f"noise.a1.{a}"] = float(e["a1"])
        out[f"noise.zi.{a}"] = float(e.get("zi") or 0.0)
    return out


# ----------------------------------------------------------------------------- estimators

def strata(proxy, edges=MU_EDGES) -> np.ndarray:
    """Stratum index of each value; -1 outside [edges[0], edges[-1])."""
    s = np.searchsorted(edges, np.asarray(proxy, np.float64), side="right") - 1
    s[(s < 0) | (s >= len(edges) - 1)] = -1
    return s


def moments(x1, x2, s, k=K) -> dict:
    """Per-stratum sums n, S1, S2, S11, S22, S12, Z1, Z2 (zero counts) of two float arrays."""
    m = s >= 0
    s, x1, x2 = s[m], x1[m], x2[m]

    def b(w):
        return np.bincount(s, weights=w, minlength=k)[:k].astype(np.float64)
    return {"n": b(None), "S1": b(x1), "S2": b(x2), "S11": b(x1 * x1), "S22": b(x2 * x2),
            "S12": b(x1 * x2), "Z1": b((x1 == 0).astype(np.float64)),
            "Z2": b((x2 == 0).astype(np.float64))}


def num_den(M: dict, alpha: float, beta: float) -> tuple:
    """Numerator and denominator of phi per stratum for D = x1 - alpha - beta x2."""
    n, S1, S2, S11, S22, S12 = (M[k] for k in ("n", "S1", "S2", "S11", "S22", "S12"))
    d2 = (S11 + n * alpha ** 2 + beta ** 2 * S22 - 2 * alpha * S1 - 2 * beta * S12
          + 2 * alpha * beta * S2)
    return d2 - S1 - beta ** 2 * S2, 2 * beta * S12 + n * alpha ** 2


def _ratio(num, den, n, min_bins=MIN_STRATUM_BINS) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.asarray(num, np.float64) / np.asarray(den, np.float64)
    r[(np.asarray(n) < min_bins) | ~(np.asarray(den) > 0)] = np.nan
    return r


def line_fit(b1, b2) -> tuple:
    """(intercept, slope) of the least-squares line b1 ~ b2."""
    if b1.size < 3 or float(np.var(b2)) <= 0:
        return 0.0, float(b1.sum() / max(b2.sum(), 1e-12))
    slope = float(np.cov(b1, b2, bias=True)[0, 1] / np.var(b2))
    return float(b1.mean() - slope * b2.mean()), slope


def _blocks(x, valid, w=BLOCK) -> np.ndarray:
    n = (x.shape[0] // w) * w
    xb = np.asarray(x[:n], np.float64).reshape(-1, w).sum(1)
    return xb[np.asarray(valid[:n], bool).reshape(-1, w).all(1)]


def nb_zero(n, S, SS) -> np.ndarray:
    """Zero fraction of the NB with the moments of each stratum (Poisson when phi_m <= 0)."""
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        m = S / n
        var = SS / n - m * m
        phi = (var - m) / (m * m)
        pp = np.maximum(phi, 1e-8)
        p0 = np.where(phi > 1e-8, np.power(1.0 + pp * m, -1.0 / pp), np.exp(-m))
    p0[~(n > 0) | ~np.isfinite(m)] = np.nan
    return p0


def pair_stats(x1, x2, valid, eta, edges=MU_EDGES, halves=None, lib=True) -> dict:
    """Per-stratum sums of one replicate pair (full-length arrays, `valid` mask, `eta` the
    assay Average with mean 1). `halves` = (pr1, pr2) of x1's row or None."""
    k = len(edges) - 1
    v = np.asarray(valid, bool)
    e = np.asarray(eta, np.float64)[v]
    a, b = np.asarray(x1, np.float64)[v], np.asarray(x2, np.float64)[v]
    t1, t2 = a.sum(), b.sum()
    if t1 <= 0 or t2 <= 0:
        raise ValueError("empty track")
    c = t1 / t2
    nu = math.sqrt(t1 * t2) / a.size                 # mean count at the common depth
    w1, w2 = math.sqrt(t2 / t1), math.sqrt(t1 / t2)
    M = moments(a, b, strata(e * nu, edges), k)
    num, den = num_den(M, 0.0, c)
    out = {"c": c, "nu": nu, "n": M["n"], "num": num, "den": den,
           "musum": (w1 * M["S1"] + w2 * M["S2"]) / 2.0}
    zn, zo, ze = np.zeros(k), np.zeros(k), np.zeros(k)
    for S, SS, Z in ((M["S1"], M["S11"], M["Z1"]), (M["S2"], M["S22"], M["Z2"])):
        p0 = nb_zero(M["n"], S, SS)
        ok = np.isfinite(p0)
        zn[ok] += M["n"][ok]
        zo[ok] += Z[ok]
        ze[ok] += (M["n"] * p0)[ok]
    out.update(zn=zn, zobs=zo, zexp=ze)
    if lib:
        A, B = line_fit(_blocks(x1, v), _blocks(x2, v))
        if B > 0:
            ln, ld = num_den(M, A / BLOCK, B)
        else:
            ln, ld = np.full(k, np.nan), np.full(k, np.nan)
        out.update(lib_num=ln, lib_den=ld, lib_alpha=A / BLOCK, lib_beta=B)
    if halves is not None:
        p, q = (np.asarray(h, np.float64)[v] for h in halves)
        tp, tq = p.sum(), q.sum()
        if tp > 0 and tq > 0:
            nuh = math.sqrt(tp * tq) / p.size
            H = moments(p, q, strata(e * nuh, edges), k)
            hn, hd = num_den(H, 0.0, tp / tq)
            out.update(pr_n=H["n"], pr_num=hn, pr_den=hd)
    return out


def zero_test(zn, zobs, zexp, min_bins=MIN_STRATUM_BINS) -> dict:
    """obs / exp zero fractions per stratum, max |gap|, verdict and zi."""
    zn = np.asarray(zn, np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        obs, exp = np.asarray(zobs, np.float64) / zn, np.asarray(zexp, np.float64) / zn
    bad = zn < min_bins
    obs[bad], exp[bad] = np.nan, np.nan
    gap = obs - exp
    ok = np.isfinite(gap)
    mad = float(np.max(np.abs(gap[ok]))) if ok.any() else float("nan")
    excess = float(np.max(gap[ok])) if ok.any() else float("nan")
    verdict = "zinb" if ok.any() and excess > ZERO_GAP else "nb"
    zi = 0.0
    if verdict == "zinb":
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.maximum(0.0, gap / (1.0 - exp))
        okz = ok & np.isfinite(z)
        zi = float(np.sum(z[okz] * zn[okz]) / np.sum(zn[okz]))
    return {"obs": obs, "exp_nb": exp, "max_abs_diff": mad, "max_excess": excess,
            "verdict": verdict, "zi": zi}


def fit_trend(mu, phi, w=None) -> tuple:
    """(a0, a1) >= 0 minimizing sum w (phi - a0 - a1 / mu)^2 over finite points."""
    mu, phi = np.asarray(mu, np.float64), np.asarray(phi, np.float64)
    w = np.ones_like(phi) if w is None else np.asarray(w, np.float64)
    ok = np.isfinite(mu) & np.isfinite(phi) & np.isfinite(w) & (mu > 0) & (w > 0)
    mu, phi, w = mu[ok], phi[ok], w[ok]
    if mu.size == 0:
        return float("nan"), float("nan")
    X = np.stack([np.ones_like(mu), 1.0 / mu], 1)
    sw = np.sqrt(w)

    def sse(a):
        return float(np.sum(w * (phi - X @ a) ** 2))
    cands = [np.zeros(2)]
    if mu.size >= 2:
        a, *_ = np.linalg.lstsq(X * sw[:, None], phi * sw, rcond=None)
        if (a >= 0).all():
            cands.append(a)
    for j in (0, 1):
        xj = X[:, j]
        a = np.zeros(2)
        a[j] = max(float(np.sum(w * xj * phi) / np.sum(w * xj * xj)), 0.0)
        cands.append(a)
    best = min(cands, key=sse)
    return float(best[0]), float(best[1])


def pool(pairs: list, key_num="num", key_den="den", key_n="n") -> np.ndarray:
    return _ratio(sum(p[key_num] for p in pairs), sum(p[key_den] for p in pairs),
                  sum(p[key_n] for p in pairs))


def pool_all(pairs: list, key_num="num", key_den="den", key_n="n") -> float:
    """One phi over every stratum with enough bins (summed numerator / summed denominator);
    the low-mean strata alone are noisy, so the controls are quoted with this value."""
    num, den = sum(p[key_num] for p in pairs), sum(p[key_den] for p in pairs)
    ok = (sum(p[key_n] for p in pairs) >= MIN_STRATUM_BINS) & (den > 0) & np.isfinite(num)
    return float(num[ok].sum() / den[ok].sum()) if ok.any() else float("nan")


def summarize(train: list, held: list, boot: int, rng) -> dict:
    """Fields of one assay or class from its per-pair stats (`train` fits, `held` zero test)."""
    k = len(train[0]["n"])
    n = sum(p["n"] for p in train)
    phi = pool(train)
    with np.errstate(divide="ignore", invalid="ignore"):
        mu_obs = sum(p["musum"] for p in train) / n
    mu_obs[n < MIN_STRATUM_BINS] = np.nan
    exps = sorted({p["exp"] for p in train})
    by = defaultdict(list)
    for p in train:
        by[p["exp"]].append(p)
    bs = np.full((max(boot, 1), k), np.nan)
    for b in range(boot):
        pick = [by[exps[i]] for i in rng.integers(0, len(exps), len(exps))]
        bs[b] = pool([p for g in pick for p in g])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lo, hi = np.nanpercentile(bs, 5, axis=0), np.nanpercentile(bs, 95, axis=0)
        sd = np.nanstd(bs, axis=0)
    w = 1.0 / np.maximum(np.nan_to_num(sd, nan=np.inf),
                         0.01 * np.abs(np.nan_to_num(phi)) + 1e-4) ** 2
    a0, a1 = fit_trend(mu_obs, phi, w)
    lib = [p for p in train if "lib_num" in p and np.all(np.isfinite(p["lib_num"]))]
    phi_lib = pool(lib, "lib_num", "lib_den") if lib else np.full(k, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        rem = phi_lib / phi
    okr = np.isfinite(rem) & (phi > 0)
    prs = [p for p in train if "pr_num" in p]
    phi_pr = pool(prs, "pr_num", "pr_den", "pr_n") if prs else np.full(k, np.nan)
    pr_all = pool_all(prs, "pr_num", "pr_den", "pr_n") if prs else float("nan")
    if held:
        zt = zero_test(sum(p["zn"] for p in held), sum(p["zobs"] for p in held),
                       sum(p["zexp"] for p in held))
    else:
        zt = {"obs": np.full(k, np.nan), "exp_nb": np.full(k, np.nan),
              "max_abs_diff": float("nan"), "max_excess": float("nan"), "verdict": "nb",
              "zi": 0.0}
    return {"n_pairs": len(train), "n_experiments": len(exps), "n_heldout_pairs": len(held),
            "mu_obs": mu_obs, "phi": phi, "phi_lo": lo, "phi_hi": hi, "phi_pr_control": phi_pr,
            "n_pr_pairs": len(prs), "phi_pr_pooled": pr_all, "phi_pooled": pool_all(train),
            "phi_libadj": phi_lib,
            "lib_remaining": float(np.median(rem[okr])) if okr.any() else float("nan"),
            "a0": a0, "a1": a1,
            "zero_test": {q: zt[q] for q in ("obs", "exp_nb", "max_abs_diff", "max_excess",
                                             "verdict")},
            "zi": zt["zi"]}


# ----------------------------------------------------------------------------- count model

def local_mean(x, valid, half=LM_HALF, gap=LM_GAP) -> np.ndarray:
    """Mean of bins i-half..i+half without i-gap..i+gap; NaN unless all those bins and bin i
    are valid."""
    x = np.asarray(x, np.float64)
    v = np.asarray(valid, bool)
    n = x.shape[0]
    cs = np.concatenate([[0.0], np.cumsum(np.where(v, x, 0.0))])
    cv = np.concatenate([[0], np.cumsum(v.astype(np.int64))])
    i = np.arange(n)

    def win(h):
        lo, hi = np.clip(i - h, 0, n), np.clip(i + h + 1, 0, n)
        return cs[hi] - cs[lo], cv[hi] - cv[lo]
    so, co = win(half)
    si, ci = win(gap)
    nn = 2 * (half - gap)
    out = (so - si) / nn
    ok = v & (co - ci == nn) & (i - half >= 0) & (i + half < n)
    out[~ok] = np.nan
    return out


def track_curve(x, valid, edges=MU_EDGES, min_bins=MIN_CURVE_BINS) -> dict:
    """fano[K] and zero[K] of one track by local-mean stratum (NaN below `min_bins`)."""
    k = len(edges) - 1
    lm = local_mean(x, valid)
    ok = np.isfinite(lm)
    s = strata(np.where(ok, lm, -1.0), edges)
    s[~ok] = -1
    m = s >= 0
    ss, xs = s[m], np.asarray(x, np.float64)[m]
    n = np.bincount(ss, minlength=k)[:k].astype(np.float64)
    S = np.bincount(ss, weights=xs, minlength=k)[:k]
    SS = np.bincount(ss, weights=xs * xs, minlength=k)[:k]
    Z = np.bincount(ss, weights=(xs == 0).astype(np.float64), minlength=k)[:k]
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = S / n
        var = (SS - n * mean * mean) / np.maximum(n - 1, 1)
        fano = var / mean
        zero = Z / n
    fano[(n < min_bins) | ~(mean > 0)] = np.nan
    zero[n < min_bins] = np.nan
    return {"fano": fano, "zero": zero, "n": n}


def ref_interval(curves: list, min_tracks=MIN_REF_TRACKS) -> dict:
    """5th / 95th percentile per grid point over tracks (NaN with fewer than `min_tracks`)."""
    out = {}
    for st in ("fano", "zero"):
        a = np.array([c[st] for c in curves], np.float64).reshape(len(curves), -1)
        cnt = np.isfinite(a).sum(0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            lo, hi = np.nanpercentile(a, 5, axis=0), np.nanpercentile(a, 95, axis=0)
        lo[cnt < min_tracks], hi[cnt < min_tracks] = np.nan, np.nan
        out[f"{st}_lo"], out[f"{st}_hi"] = lo, hi
    return out


def score_curve(curve: dict, ref: dict) -> tuple:
    """(fraction of grid points with data inside the reference, number of such points)."""
    ins, tot = 0, 0
    for st in ("fano", "zero"):
        v = np.asarray(curve[st], np.float64)
        lo, hi = np.asarray(ref[f"{st}_lo"], np.float64), np.asarray(ref[f"{st}_hi"], np.float64)
        ok = np.isfinite(v) & np.isfinite(lo) & np.isfinite(hi)
        tot += int(ok.sum())
        ins += int(((v >= lo) & (v <= hi) & ok).sum())
    return (ins / tot if tot else float("nan")), tot


def cal_status(rate: float) -> str:
    if not np.isfinite(rate):
        return "too strict"
    return "too strict" if rate < BAND[0] else ("too lax" if rate > BAND[1] else "calibrated")


def median_curve(curves: list) -> dict:
    out = {}
    for st in ("fano", "zero"):
        a = np.array([c[st] for c in curves], np.float64).reshape(len(curves), -1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out[st] = np.nanmedian(a, axis=0)
    return out


# ----------------------------------------------------------------------------- rows and IO

def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return [_clean(v) for v in o.tolist()]
    if isinstance(o, (float, np.floating)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def _arr(v) -> np.ndarray:
    return np.array([np.nan if x is None else x for x in v], np.float64)


def write_json(path, d: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(_clean(d), indent=1, allow_nan=False) + "\n")
    tmp.replace(path)


def _exclude_ids(path) -> set:
    ids = {ln.split("#", 1)[0].strip() for ln in open(path, encoding="utf-8")} - {""}
    if not ids:
        raise ValueError(f"{path}: no experiment ids")
    return ids


def uniform_rows(table, xids: set) -> list:
    from t412 import realism as R
    return [r for r in R.read_tsv(table) if not R.excluded(r, xids) and r.get("layer") == LAYER]


def training_cells(rows: list) -> dict:
    cells = defaultdict(set)
    for r in rows:
        if (not (r.get("arm_knob") or "").strip() and r.get("unit") == "pooled"
                and r.get("in_eic") == "train"):
            cells[r["assay"]].add(r.get("cell", ""))
    return {a: len(v) for a, v in cells.items()}


def clean_pairs(rows: list) -> list:
    """Replicate pairs of one experiment that differ in neither antibody, donor, read length
    nor run type (uniform base `br*` units), train or val."""
    from t412.covfx import common as CM
    keep = []
    for p, q in CM.replicate_pairs(rows):
        if any((p.get(k) or "") != (q.get(k) or "")
               for k in ("antibody", "donor", "read_length", "run_type")):
            continue
        if q.get("in_eic") in ("train", "val"):
            keep.append((p, q))
    return keep


def _job_ids(s) -> list:
    return [int(j) for j in (s or "").split(",") if j.strip()]


def _header(args, schema: str, chroms) -> dict:
    return {"schema": schema, "git_sha": args.git_sha or "", "slurm_job_ids": _job_ids(args.job_ids),
            "table": TABLE, "layer": LAYER, "n_excluded_experiments": args.n_excluded,
            "chroms": list(chroms)}


_G: dict = {}


def _paths(data) -> dict:
    data = Path(data)
    return {"table": data / "tables" / TABLE / "measurements.tsv",
            "features": data / "aux" / "t412_covstudy_features_xpe.h5",
            "average": data / "aux" / "eic_v1_3_1_c3_xpe_average.h5"}


def _counts(path, F) -> np.ndarray:
    from t412 import realism as R
    return R.load_counts(str(path), F)


def _eta(assay) -> np.ndarray:
    from t412.covfx import common as CM
    P = _G["paths"]
    return np.concatenate([CM._eta(str(P["average"]), str(P["features"]), assay, c)
                           for c in _G["F"]["chroms"]]).astype(np.float64)


def _pair_job(task):
    p, q = task
    from t412.covfx import common as CM
    F = _G["F"]
    t0 = time.time()
    try:
        x1 = _counts(CM._strip(p["counts_path"]), F)
        x2 = _counts(CM._strip(q["counts_path"]), F)
        d = Path(CM._strip(p["counts_path"])).parent
        halves = None
        if (d / "pr1.h5").exists() and (d / "pr2.h5").exists():
            halves = (_counts(d / "pr1.h5", F), _counts(d / "pr2.h5", F))
        st = pair_stats(x1, x2, F["valid"], _eta(p["assay"]), halves=halves)
    except Exception as e:                      # noqa: BLE001 - reported per pair
        return {"error": f"{p['measurement_id']} / {q['measurement_id']}: {e}"}
    st.update(exp=p["experiment"], assay=p["assay"], cls=p["assay_class"], split=q["in_eic"],
              ids=(p["measurement_id"], q["measurement_id"]), sec=time.time() - t0)
    return st


def _curve_job(task):
    mid, assay, path = task
    try:
        c = track_curve(_counts(path, _G["F"]), _G["F"]["valid"])
    except Exception as e:                      # noqa: BLE001
        return {"error": f"{mid}: {e}"}
    c.update(mid=mid, assay=assay)
    return c


def _pool_map(fn, tasks, workers):
    if workers <= 1:
        for t in tasks:
            yield fn(t)
        return
    with mp.get_context("fork").Pool(workers) as pool:
        yield from pool.imap(fn, tasks)


def _setup(args, chroms):
    from t412 import realism as R
    _G["paths"] = _paths(args.data)
    _G["F"] = R.load_features(_G["paths"]["features"], chroms)


def _check_exclude(args) -> set:
    xids = _exclude_ids(args.exclude)
    if len(xids) != args.n_excluded:
        raise SystemExit(f"{args.exclude}: {len(xids)} ids, expected {args.n_excluded}")
    return xids


def cmd_fit(args) -> int:
    chroms = args.chroms.split(",")
    xids = _check_exclude(args)
    _setup(args, chroms)
    rows = uniform_rows(_G["paths"]["table"], xids)
    cells = training_cells(rows)
    cls_of = {r["assay"]: r["assay_class"] for r in rows if r.get("assay_class")}
    pairs = clean_pairs(rows)
    print(f"fit: {len(rows)} uniform rows, {len(pairs)} clean pairs, chroms {chroms}", flush=True)
    stats, errors = [], []
    t0 = time.time()
    for i, st in enumerate(_pool_map(_pair_job, pairs, args.workers)):
        if "error" in st:
            errors.append(st["error"])
            print("ERROR", st["error"], flush=True)
        else:
            stats.append(st)
        if i % 10 == 0 or i == len(pairs) - 1:
            print(f"pair {i + 1}/{len(pairs)} {time.time() - t0:.0f}s", flush=True)
    rng = np.random.default_rng(args.seed)
    by_a, by_c = defaultdict(lambda: ([], [])), defaultdict(lambda: ([], []))
    for st in stats:
        j = 0 if st["split"] == "train" else 1
        by_a[st["assay"]][j].append(st)
        by_c[st["cls"]][j].append(st)
    classes = {c: summarize(tr, he, args.boot, rng) for c, (tr, he) in sorted(by_c.items())
               if tr}
    assays = {}
    for a in sorted(cells):
        tr, he = by_a.get(a, ([], []))
        c = cls_of.get(a, "")
        own = len(tr) >= MIN_PAIRS and cells.get(a, 0) >= MIN_CELLS
        if own:
            e = summarize(tr, he, args.boot, rng)
            e["zero_source"] = "assay"
            if len(he) < MIN_HELD_PAIRS and c in classes:   # too few own held-out pairs
                e["zero_test"], e["zi"] = classes[c]["zero_test"], classes[c]["zi"]
                e["n_heldout_pairs"] = classes[c]["n_heldout_pairs"]
                e["zero_source"] = "class"
        elif c in classes:
            e = dict(classes[c])
            e["zero_source"] = "class"
        else:
            continue
        e.update(source="assay" if own else "class", assay_class=c, n_pairs=len(tr),
                 n_cells=cells.get(a, 0))
        assays[a] = e
    out = _header(args, "t412.noise.v1", chroms)
    out.update(mu_grid=MU_GRID, mu_edges=MU_EDGES, n_pairs_total=len(stats),
               n_pairs_failed=len(errors), errors=errors[:50], assays=assays, classes=classes,
               boot=args.boot, seed=args.seed,
               estimator="moments on replicate pairs; see tools/t412/noisefit.py docstring")
    write_json(args.out, out)
    print(f"wrote {args.out}: {len(assays)} assays, {len(classes)} classes, "
          f"{len(errors)} failed pairs", flush=True)
    return 0 if stats else 1


def _curves(tasks, workers) -> tuple:
    out, errors = [], []
    for i, c in enumerate(_pool_map(_curve_job, tasks, workers)):
        if "error" in c:
            errors.append(c["error"])
            print("ERROR", c["error"], flush=True)
        else:
            out.append(c)
        if i % 25 == 0:
            print(f"track {i + 1}/{len(tasks)}", flush=True)
    return out, errors


def _ref_for(ref: dict, assay: str, cls: str):
    if assay in ref["assays"]:
        return ref["assays"][assay]
    return ref.get("classes", {}).get(cls)


def reference_from_curves(curves: list, split: dict, cls_of: dict) -> dict:
    """countmodel_ref fields (assays, classes, calibration, heldout) from per-track curves."""
    by_a, by_c = defaultdict(list), defaultdict(list)
    for c in curves:
        if split[c["mid"]] == "train":
            by_a[c["assay"]].append(c)
            by_c[cls_of[c["assay"]]].append(c)
    classes = {c: dict(ref_interval(v), mu_grid=MU_GRID, n_real=len(v))
               for c, v in sorted(by_c.items())}
    assays = {}
    for a in sorted(cls_of):
        v = by_a.get(a, [])
        if len(v) >= MIN_REF_ASSAY:
            assays[a] = dict(ref_interval(v), mu_grid=MU_GRID, n_real=len(v), source="assay")
        elif cls_of[a] in classes:
            assays[a] = dict(classes[cls_of[a]], n_real=len(v), source="class")
    ref = {"assays": assays, "classes": classes}
    val = defaultdict(list)
    for c in curves:
        if split[c["mid"]] == "val" and _ref_for(ref, c["assay"], cls_of[c["assay"]]):
            val[c["assay"]].append(c)
    ref.update(calibration=calibrate(val, ref, cls_of))
    return ref


def cmd_reference(args) -> int:
    from t412.covfx import common as CM
    chroms = args.chroms.split(",")
    xids = _check_exclude(args)
    _setup(args, chroms)
    rows = [r for r in uniform_rows(_G["paths"]["table"], xids)
            if not (r.get("arm_knob") or "").strip() and r.get("unit") == "pooled"
            and r.get("in_eic") in ("train", "val")]
    cls_of = {r["assay"]: r["assay_class"] for r in rows}
    split = {r["measurement_id"]: r["in_eic"] for r in rows}
    print(f"reference: {sum(v == 'train' for v in split.values())} train, "
          f"{sum(v == 'val' for v in split.values())} val pooled base tracks", flush=True)
    tasks = [(r["measurement_id"], r["assay"], CM._strip(r["counts_path"])) for r in rows]
    curves, errors = _curves(tasks, args.workers)
    out = _header(args, "t412.countmodel_ref.v1", chroms)
    out.update(mu_grid=MU_GRID, mu_edges=MU_EDGES,
               rule={"local_mean_bins": [LM_HALF, LM_GAP], "min_bins": MIN_CURVE_BINS,
                     "percentiles": [5, 95], "min_tracks": MIN_REF_TRACKS,
                     "min_assay_tracks": MIN_REF_ASSAY, "grid_pass": GRID_PASS,
                     "unit": "pooled base, train"})
    out.update(reference_from_curves(curves, split, cls_of))
    out.update(n_failed=len(errors), errors=errors[:50])
    write_json(args.out, out)
    print(f"wrote {args.out}: calibration {out['calibration']}", flush=True)
    return 0 if curves else 1


def assay_event(curves: list, r: dict) -> dict:
    """The gate statistic of one assay: the per-point median curve over `curves`, scored
    against the reference entry `r`. `check` and the calibration both call this."""
    rr = {k: _arr(r[k]) for k in ("fano_lo", "fano_hi", "zero_lo", "zero_hi")}
    med = median_curve(curves)
    frac, tot = score_curve(med, rr)
    return {"rr": rr, "med": med, "frac": frac, "tot": tot,
            "pass": bool(tot and frac >= GRID_PASS)}


def calibrate(val: dict, ref: dict, cls_of: dict, seed=0) -> dict:
    """Calibration events built as `check` builds its assay statistic (`assay_event`).
    exact: per assay with >= MIN_CAL_TRACKS val tracks, the median over all of them.
    resampled: per assay with >= CAL_SIZE val tracks, every subset of CAL_SIZE tracks (or
    CAL_DRAWS random subsets when there are more), the assay's pass share; the rate is the
    mean over assays. CAL_SIZE = 2 is the median number of tracks per assay in the sets the
    check scored (v4_small, v5_small). The status uses the exact rate when it has at least
    MIN_CAL_EVENTS events, else the resampled rate."""
    import itertools
    rng = np.random.default_rng(seed)
    rf = {a: _ref_for(ref, a, cls_of[a]) for a in val}
    ex = {a: assay_event(v, rf[a]) for a, v in sorted(val.items()) if len(v) >= MIN_CAL_TRACKS}
    ex = {a: e for a, e in ex.items() if e["tot"]}
    ex_rate = float(np.mean([e["pass"] for e in ex.values()])) if ex else float("nan")
    rs = {}
    for a, v in sorted(val.items()):
        if len(v) < CAL_SIZE:
            continue
        subs = list(itertools.combinations(range(len(v)), CAL_SIZE))
        if len(subs) > CAL_DRAWS:
            subs = [tuple(rng.choice(len(v), CAL_SIZE, replace=False)) for _ in range(CAL_DRAWS)]
        evs = [assay_event([v[i] for i in sub], rf[a]) for sub in subs]
        evs = [e for e in evs if e["tot"]]
        if evs:
            rs[a] = {"n_tracks": len(v), "n_subsets": len(evs),
                     "pass_share": float(np.mean([e["pass"] for e in evs]))}
    rs_rate = float(np.mean([e["pass_share"] for e in rs.values()])) if rs else float("nan")
    method = "exact" if len(ex) >= MIN_CAL_EVENTS else "resampled"
    rate = ex_rate if method == "exact" else rs_rate
    tracks = {c["mid"] for a in (ex if method == "exact" else rs) for c in val[a]}
    return {"n_heldout_real": len(tracks), "heldout_real_pass_rate": rate,
            "band": list(BAND), "status": cal_status(rate), "method": method,
            "why": (f"exact has {len(ex)} assay events (< {MIN_CAL_EVENTS}); the resampled "
                    f"rate uses {len(rs)} assays" if method == "resampled"
                    else f"exact has {len(ex)} assay events"),
            "exact": {"min_tracks": MIN_CAL_TRACKS, "n_events": len(ex), "pass_rate": ex_rate,
                      "events": {a: {"n_tracks": len(val[a]), "frac_grid_in": e["frac"],
                                     "pass": e["pass"]} for a, e in ex.items()}},
            "resampled": {"subset_size": CAL_SIZE, "max_draws": CAL_DRAWS, "n_assays": len(rs),
                          "pass_rate": rs_rate, "assays": rs}}


def check_from_curves(curves: list, ref: dict, cls_of: dict) -> dict:
    by = defaultdict(list)
    for c in curves:
        by[c["assay"]].append(c)
    assays = {}
    for a in sorted(by):
        r = _ref_for(ref, a, cls_of.get(a, ""))
        if r is None:
            continue
        ev = assay_event(by[a], r)
        rr, med, frac, tot = ev["rr"], ev["med"], ev["frac"], ev["tot"]
        assays[a] = {"status": "pass" if ev["pass"] else "fail",
                     "mu_grid": MU_GRID, "n_syn": len(by[a]), "n_points": tot,
                     "ref_source": r.get("source", "class"),
                     "fano": {"syn_median": med["fano"], "real_lo": rr["fano_lo"],
                              "real_hi": rr["fano_hi"]},
                     "zero": {"syn_median": med["zero"], "real_lo": rr["zero_lo"],
                              "real_hi": rr["zero_hi"]},
                     "frac_grid_in": frac}
    return assays


def cmd_check(args) -> int:
    from t412 import realism as R
    chroms = args.chroms.split(",")
    _setup(args, chroms)
    ref = json.load(open(args.reference))
    tables = Path(args.synthetic)
    rows = [r for r in R.read_tsv(tables / "measurements.tsv")
            if not (r.get("arm_knob") or "").strip()]
    cls_of = {r["assay"]: r.get("assay_class", "") for r in rows}
    tasks = [(r["measurement_id"], r["assay"], R.counts_path(r, tables)) for r in rows]
    curves, errors = _curves(tasks, args.workers)
    assays = check_from_curves(curves, ref, cls_of)
    out = {"schema": "t412.countmodel.v1", "git_sha": args.git_sha or "",
           "slurm_job_ids": _job_ids(args.job_ids), "synthetic": str(tables),
           "reference": str(args.reference),
           "reference_sha256": hashlib.sha256(Path(args.reference).read_bytes()).hexdigest(),
           "chroms": chroms, "assays": assays, "calibration": ref["calibration"],
           "n_failed": len(errors), "errors": errors[:50]}
    write_json(args.out, out)
    n_pass = sum(e["status"] == "pass" for e in assays.values())
    print(f"wrote {args.out}: {n_pass} of {len(assays)} assays pass", flush=True)
    return 0 if curves else 1


# ----------------------------------------------------------------------------- figure, report

COLORS = ("#1f77b4", "#d62728", "#2ca02c", "#9467bd")


def svg_phi(params: dict, assays=None, width=900, height=560) -> str:
    """phi against mu (log-log) for up to 4 assays: stratum estimates with 5-95 % bootstrap
    bars, the fitted trend, and the pr1/pr2 control (open squares). Standard library only."""
    A = params["assays"]
    if assays is None:
        pref = ("H3K4me3", "H3K27ac", "DNase-seq", "H3K27me3", "H3K36me3", "H3K4me1",
                "H3K9me3", "chipseq-control")
        assays = [a for a in pref if a in A and A[a].get("source") == "assay"][:4]
    L, R_, T, B = 80, 200, 40, 60
    pw, ph = width - L - R_, height - T - B
    xs = [m for m in params["mu_grid"] if m]
    ylo, yhi = -3.0, 1.0
    xlo, xhi = math.log10(min(xs)) - 0.1, math.log10(max(xs)) + 0.1

    def X(m):
        return L + (math.log10(m) - xlo) / (xhi - xlo) * pw

    def Y(p):
        v = min(max(math.log10(max(p, 10 ** ylo)), ylo), yhi)
        return T + (yhi - v) / (yhi - ylo) * ph
    o = [f"<svg xmlns='http://www.w3.org/2000/svg' width='{width}' height='{height}' "
         f"font-family='Helvetica,Arial,sans-serif'>",
         f"<rect width='{width}' height='{height}' fill='white'/>",
         f"<rect x='{L}' y='{T}' width='{pw}' height='{ph}' fill='none' stroke='#444'/>"]
    for e in range(int(math.ceil(xlo)), int(math.floor(xhi)) + 1):
        o.append(f"<line x1='{X(10 ** e):.1f}' y1='{T}' x2='{X(10 ** e):.1f}' y2='{T + ph}' "
                 f"stroke='#ddd'/><text x='{X(10 ** e):.1f}' y='{T + ph + 18}' font-size='12' "
                 f"text-anchor='middle'>1e{e}</text>")
    for e in range(int(ylo), int(math.floor(yhi)) + 1):
        o.append(f"<line x1='{L}' y1='{Y(10 ** e):.1f}' x2='{L + pw}' y2='{Y(10 ** e):.1f}' "
                 f"stroke='#ddd'/><text x='{L - 6}' y='{Y(10 ** e) + 4:.1f}' font-size='12' "
                 f"text-anchor='end'>1e{e}</text>")
    o.append(f"<text x='{L + pw / 2}' y='{height - 15}' font-size='14' text-anchor='middle'>"
             f"mean count per 25 bp bin (common depth of the replicate pair)</text>")
    o.append(f"<text x='20' y='{T + ph / 2}' font-size='14' text-anchor='middle' "
             f"transform='rotate(-90 20 {T + ph / 2})'>dispersion phi (var = mu + phi mu^2)"
             f"</text>")
    for i, a in enumerate(assays):
        e, col = A[a], COLORS[i % len(COLORS)]
        mu = e.get("mu_obs") or params["mu_grid"]
        for m, p, lo, hi in zip(mu, e["phi"], e["phi_lo"], e["phi_hi"]):
            if m is None or p is None or p <= 0:
                continue
            if lo is not None and hi is not None:
                o.append(f"<line x1='{X(m):.1f}' y1='{Y(max(lo, 1e-3)):.1f}' x2='{X(m):.1f}' "
                         f"y2='{Y(max(hi, 1e-3)):.1f}' stroke='{col}' stroke-width='1'/>")
            o.append(f"<circle cx='{X(m):.1f}' cy='{Y(p):.1f}' r='4' fill='{col}'/>")
        for m, p in zip(params["mu_grid"], e["phi_pr_control"]):
            if m and p is not None and p > 1e-3:
                o.append(f"<rect x='{X(m) - 3:.1f}' y='{Y(p) - 3:.1f}' width='6' height='6' "
                         f"fill='none' stroke='{col}'/>")
        pts = []
        for j in range(101):
            m = 10 ** (xlo + (xhi - xlo) * j / 100)
            pts.append(f"{X(m):.1f},{Y(e['a0'] + e['a1'] / m):.1f}")
        o.append(f"<polyline points='{' '.join(pts)}' fill='none' stroke='{col}' "
                 f"stroke-width='2'/>")
        ly = T + 20 + 22 * i
        o.append(f"<circle cx='{L + pw + 20}' cy='{ly}' r='5' fill='{col}'/><text "
                 f"x='{L + pw + 32}' y='{ly + 4}' font-size='13'>{a}</text>")
    ly = T + 20 + 22 * len(assays) + 10
    o.append(f"<rect x='{L + pw + 15}' y='{ly - 4}' width='8' height='8' fill='none' "
             f"stroke='#444'/><text x='{L + pw + 32}' y='{ly + 4}' font-size='12'>pr1/pr2 "
             f"control</text>")
    o.append(f"<text x='{L + pw + 15}' y='{ly + 22}' font-size='12'>line: a0 + a1/mu</text>")
    o.append(f"<text x='{L + pw + 15}' y='{ly + 40}' font-size='11'>values &lt;= 1e-3 are"
             f"</text><text x='{L + pw + 15}' y='{ly + 54}' font-size='11'>drawn at the floor"
             f" (dots)</text><text x='{L + pw + 15}' y='{ly + 68}' font-size='11'>or not drawn"
             f" (squares)</text>")
    o.append("</svg>")
    return "\n".join(o) + "\n"


def _g(x, fmt="{:.3g}") -> str:
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "n/a"
    return fmt.format(x)


def _median(v) -> float:
    v = sorted(x for x in v if x is not None)
    if not v:
        return float("nan")
    m = len(v) // 2
    return v[m] if len(v) % 2 else (v[m - 1] + v[m]) / 2


def report(d: Path) -> str:
    P = json.load(open(d / "noise_params.json"))
    C = json.load(open(d / "countmodel_ref.json"))
    checks = {f.stem.replace("countmodel_", ""): json.load(open(f))
              for f in sorted(d.glob("countmodel_*.json")) if f.name != "countmodel_ref.json"}
    A = P["assays"]
    jobs = sorted(set(P["slurm_job_ids"]) | set(C["slurm_job_ids"]))
    L = ["# t412 noise model and count-model reference (plan v6, chunk C14)", "",
         f"Code: `tools/t412/noisefit.py` at git {P['git_sha'][:12]}; Slurm jobs "
         f"{', '.join(map(str, jobs))} on Solar (`tools/t412/noisefit_job.sh`). Table "
         f"`{P['table']}`, layer `{P['layer']}`, {P['n_excluded_experiments']} paired-end fold "
         f"experiments excluded. The noise fit used {', '.join(P['chroms'])} at 25 bp; the count "
         f"model used {', '.join(C['chroms'])}. `runall.sh` rebuilds this folder.", "",
         "## Method", "",
         "1. The dispersion phi (var = mu + phi mu^2) was estimated on replicate pairs (`br` "
         "units of one experiment with the same antibody, donor, read length and run type). "
         "Bins were split into "
         f"{len(P['mu_grid'])} log-spaced strata of a mean proxy that holds no noise of the pair "
         "(the assay Average times the pair's mean count at the common depth). Per stratum, "
         "phi = (sum D^2 - sum x1 - c^2 sum x2) / (2 c sum x1 x2), with D = x1 - c x2 and c the "
         "depth ratio. Pairs pooled by summed numerator and denominator. The 5-95 % intervals "
         f"came from a bootstrap of experiments ({P.get('boot', 'n/a')} draws).",
         "2. The trend phi(mu) = a0 + a1/mu (a0, a1 >= 0) was fitted by weighted least squares "
         "on the stratum estimates. An assay with fewer than 5 train pairs or fewer than 10 "
         "training cells took the fit of its class (A5).",
         "3. Negative control: the same estimator on the pseudoreplicate halves pr1/pr2 of one "
         "track. The halves are binomial given the total, so the control must be near 0.",
         "4. Library control: the 1 kb least-squares line x1 ~ alpha + beta x2 was removed "
         "before the estimate. `lib remaining` is the median over strata of phi_libadj / phi, "
         "i.e. the share of phi that is not a global affine difference between the replicates.",
         "5. Zero test: on held-out (val) pairs, the observed zero fraction per stratum against "
         "the zero fraction of the NB with the stratum's mean and variance. The verdict is "
         "`zinb` when the excess of observed zeros is above 0.02 in any stratum. An assay with "
         "fewer than 3 held-out pairs took the zero test of its class.",
         "6. Count model (single track, no replicate): bins were split by the local mean (bins "
         "+/- 500 bp, the centre +/- 200 bp left out). Per stratum, the variance-to-mean ratio "
         "(Fano factor) and the zero fraction were computed. The reference is the 5th-95th "
         "percentile over real training pooled tracks per assay (per class below 10 tracks). A "
         "track, or a synthetic assay (per-point median over its tracks), passes when at least "
         "80 % of the grid points with data lie inside.",
         "", "## Dispersion per assay", "",
         "| assay | source | train pairs | cells | a0 | a1 | phi at mu=1 | pooled phi | pr control (pooled) "
         "| lib remaining | zero test max gap (source, pairs) | zero verdict |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for a, e in sorted(A.items()):
        p1 = (e["a0"] + e["a1"]) if e["a0"] is not None and e["a1"] is not None else None
        zt = e["zero_test"]
        L.append(f"| {a} | {e['source']} | {e['n_pairs']} | {e.get('n_cells', 'n/a')} | "
                 f"{_g(e['a0'])} | {_g(e['a1'])} | {_g(p1)} | {_g(e.get('phi_pooled'))} | "
                 f"{_g(e.get('phi_pr_pooled'), '{:.2g}')} | {_g(e.get('lib_remaining'))} "
                 f"| {_g(zt['max_abs_diff'], '{:.3f}')} ({e.get('zero_source', 'assay')}, "
                 f"{e.get('n_heldout_pairs', 0)}) | {zt['verdict']} |")
    L += ["", "| class | train pairs | experiments | a0 | a1 | pooled phi | pr control (pooled) | "
              "lib remaining | zero verdict |", "|---|---|---|---|---|---|---|---|---|"]
    for c, e in sorted(P["classes"].items()):
        L.append(f"| {c} | {e['n_pairs']} | {e['n_experiments']} | {_g(e['a0'])} | "
                 f"{_g(e['a1'])} | {_g(e.get('phi_pooled'))} | {_g(e.get('phi_pr_pooled'), '{:.2g}')} | "
                 f"{_g(e.get('lib_remaining'))} | {e['zero_test']['verdict']} |")
    L += ["", "![phi against mu](fig_phi.svg)", "",
          "Figure: stratum estimates (dots, bootstrap 5-95 % bars), the fitted trend (line) and "
          "the pr1/pr2 control (open squares) for 4 assays.", "",
          "## Count-model verdict of the old sets", ""]
    cal = C["calibration"]
    L.append(f"The reference covered {len(C['assays'])} assays. The calibration scored "
             "held-out (val) real tracks with the statistic of `check` (the per-assay median "
             "curve; `assay_event`).")
    if "exact" in cal:
        ex, rs = cal["exact"], cal["resampled"]
        L.append("")
        L.append(f"- Exact: the median over all val tracks of each assay with >= "
                 f"{ex['min_tracks']} val tracks: {ex['n_events']} events, pass rate "
                 f"{_g(ex['pass_rate'], '{:.3f}')}.")
        L.append(f"- Resampled: every subset of {rs['subset_size']} val tracks per assay (the "
                 f"median number of tracks per assay in the two checked sets), pass share per "
                 f"assay, mean over {rs['n_assays']} assays: {_g(rs['pass_rate'], '{:.3f}')}.")
        L.append(f"- The status uses the {cal['method']} rate: {cal['why']}. Band "
                 f"{cal['band'][0]} to {cal['band'][1]}: {cal['status']}.")
    L.append("")
    for name, ck in checks.items():
        ok = sorted(a for a, e in ck["assays"].items() if e["status"] == "pass")
        bad = sorted(a for a, e in ck["assays"].items() if e["status"] != "pass")
        fails = ", ".join(f"{a} ({_g(ck['assays'][a]['frac_grid_in'], '{:.2f}')})" for a in bad)
        L.append(f"- `{name}`: {len(ok)} of {len(ck['assays'])} assays passed. Failed (share "
                 f"of grid points inside): {fails or 'none'}.")
    r = cal["heldout_real_pass_rate"]
    ne = (cal.get("resampled", {}).get("n_assays") if cal.get("method") == "resampled"
          else cal.get("exact", {}).get("n_events", cal["n_heldout_real"]))
    if r is not None and ne:
        L += ["", f"The approximate binomial standard error of that rate, with {ne} independent assays as "
                  f"the unit, was {math.sqrt(r * (1 - r) / ne):.3f}."]
    badc = sorted(a for a, e in A.items() if e["source"] == "assay"
                  and e.get("phi_pr_pooled") is not None and abs(e["phi_pr_pooled"]) > 0.01)
    L += ["", "## Notes", "",
          "- The noise floor of each phi is its bootstrap 5-95 % interval over experiments "
          "(`phi_lo`, `phi_hi` in noise_params.json).",
          "- The pr1/pr2 control failed (|pooled phi| > 0.01) for: "
          f"{', '.join(badc) or 'none'}. The cause was not checked; there the control does not "
          "validate the estimator."]
    zinb = sorted(a for a, e in A.items() if e["zero_test"]["verdict"] == "zinb")
    L += ["", f"Count-model calibration: {cal['status']} "
              f"({_g(cal['heldout_real_pass_rate'], '{:.3f}')})",
          f"Noise model: {'zinb for: ' + ', '.join(zinb) if zinb else 'nb'}"]
    return "\n".join(L) + "\n"


# ----------------------------------------------------------------------------- CLI

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="t412 noise fit and count-model reference")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("fit", "reference", "check"):
        s = sub.add_parser(name)
        s.add_argument("--data", required=True)
        s.add_argument("--out", required=True)
        s.add_argument("--workers", type=int, default=8)
        s.add_argument("--git-sha", default="")
        s.add_argument("--job-ids", default=os.environ.get("SLURM_JOB_ID", ""))
        s.add_argument("--n-excluded", type=int, default=N_EXCLUDED)
        if name != "check":
            s.add_argument("--exclude", required=True)
        s.add_argument("--chroms", default="chr1,chr8" if name == "fit" else "chr21")
        if name == "fit":
            s.add_argument("--boot", type=int, default=200)
            s.add_argument("--seed", type=int, default=0)
        if name == "check":
            s.add_argument("--synthetic", required=True)
            s.add_argument("--reference", required=True)
    s = sub.add_parser("svg")
    s.add_argument("--params", required=True)
    s.add_argument("--out", required=True)
    s = sub.add_parser("report")
    s.add_argument("--dir", required=True)
    args = ap.parse_args(argv)
    if args.cmd == "fit":
        return cmd_fit(args)
    if args.cmd == "reference":
        return cmd_reference(args)
    if args.cmd == "check":
        return cmd_check(args)
    if args.cmd == "svg":
        Path(args.out).write_text(svg_phi(json.load(open(args.params))))
        return 0
    d = Path(args.dir)
    (d / "NOISE.md").write_text(report(d))
    return 0


if __name__ == "__main__":
    sys.exit(main())
