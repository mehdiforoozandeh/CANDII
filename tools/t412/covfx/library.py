"""Library enrichment strength (latent), with the labels antibody and donor.

Two libraries of one biology differ in how strongly the immunoprecipitation (or the nuclease /
transposase step) enriches signal over background. Under the mixture model a library is
`a = f S + (1 - f) b` (signal S, background b, both mean 1; f the signal fraction, FRiP-like).
Changing the enrichment by a factor k gives

    a' = b + k (a - b) = k f S + (1 - k f) b,

which is GENERATOR.md version 4: `S_l = max(b + k_l (eta z_l - b), 0.02)`. One parameter, `log_k`.
The background b is the control Average (`ctx["bg"]`) scaled to the track's total; DNase-seq and
ATAC-seq have no control, so b is flat over valid bins.

REPORT: cruxvault/results/t412_covfx/library/REPORT.md.
"""
import math

import numpy as np
from scipy.optimize import minimize_scalar

NAME = "library"
COVARIATES = ("antibody", "donor", "log_enrich")
STAGE = "rate"
# log_k: plausible range of one library's log enrichment against another of the same assay.
# Max's sprint 27: one SD of log strength = ln 2.5 = 0.92 (10th-90th pct 0.42..2.57); +-2 SD.
PARAM_RANGES = {"log_k": (-1.8, 1.8)}
FIT_BOUNDS = (-4.0, 3.0)        # search bounds of one directional fit
FIT_BLOCK = 40                  # the per-pair fit works on 1 kb sums (40 bins of 25 bp)
FLOOR = 0.02                    # GENERATOR.md version 4 floor, in units of the mean-1 background
PSEUDO = 0.1

# Fitted values (validate_library.py, Solar; see REPORT.md). log_k = 0 is the identity (k = 1);
# a per-pair value comes from fit(). The rest feed to_priors. Every value is from in_eic = train
# rows only.
_DEFAULTS = {
    "log_k": 0.0,
    # between-experiment SD of log k against a leave-one-out assay Average, all assay classes
    # pooled (REPORT.md, "Measured parameters"; per class there).
    "enrich_logsd": 0.7127,     # Solar job 513135; histone 0.745, accessibility 0.157
    # within-experiment replicate spread per library: RMS(d) of the 134 training experiments where
    # neither antibody nor donor differs (0.3017) / sqrt(2); from Solar job 513085's per-pair d.
    "view_snr_sd": 0.2133,
    # 2 kb residual log SD after enrichment, Poisson part removed (median over pairs); an upper
    # bound on sigma_z (it also holds overdispersion). Reported; no generator key consumes it here.
    "z_logsd": 0.4744,          # median of 175 training pairs, Solar job 513135
}


def default_params() -> dict:
    return dict(_DEFAULTS)


def random_params(rng) -> dict:
    """log k ~ Normal(0, sqrt(2) view_snr_sd): the spread of log k between two replicate
    libraries, clipped to PARAM_RANGES."""
    p = default_params()
    lo, hi = PARAM_RANGES["log_k"]
    p["log_k"] = float(np.clip(rng.normal(0.0, math.sqrt(2.0) * p["view_snr_sd"]), lo, hi))
    return p


def _background(x, ctx) -> np.ndarray:
    """b at the scale of x: the control Average (or flat) with the same total over valid bins."""
    v = np.asarray(ctx["valid"], bool)
    bg = ctx.get("bg")
    b = np.asarray(bg, np.float64) if bg is not None else np.ones(x.shape[0])
    b = np.where(v, b, 0.0)
    sb, sx = b[v].sum(), float(np.asarray(x, np.float64)[v].sum())
    return b * (sx / sb) if sb > 0 else b


def _enrich(x, b, k, v) -> np.ndarray:
    """b + k (x - b), floored at FLOOR x b-mean, renormalized to x's total over valid bins."""
    x = np.asarray(x, np.float64)
    bm = float(b[v].mean()) if v.any() else 0.0
    y = np.maximum(b + k * (x - b), FLOOR * bm)
    sx, sy = x[v].sum(), y[v].sum()
    if sy > 0:
        y = y * (sx / sy)
    return np.where(v, y, x)


def _k_of(cov_from, cov_to, params) -> float:
    try:
        lf, lt = float(cov_from["log_enrich"]), float(cov_to["log_enrich"])
        if math.isfinite(lf) and math.isfinite(lt):
            return math.exp(lt - lf)
    except (KeyError, TypeError, ValueError):
        pass
    return math.exp(float(params["log_k"]))


def apply(x, cov_from, cov_to, ctx, rng=None, params=None) -> np.ndarray:
    """Coverage at cov_to's enrichment. k = exp(log_enrich_to - log_enrich_from) when both rows
    carry the latent `log_enrich`, else exp(params["log_k"])."""
    if cov_from == cov_to:
        return np.asarray(x).copy()
    params = default_params() if params is None else params
    k = _k_of(cov_from, cov_to, params)
    v = np.asarray(ctx["valid"], bool)
    y = np.asarray(x, np.float64) if k == 1.0 else _enrich(x, _background(x, ctx), k, v)
    if rng is None:
        return y.astype(np.float32)
    return rng.poisson(np.maximum(y, 0.0)).astype(np.int64)


# ----------------------------------------------------------------------------- fitting

def _signal_strata(parent_cpm) -> np.ndarray:
    n = parent_cpm.shape[0]
    order = np.argsort(parent_cpm, kind="stable")
    q = np.empty(n, np.float64)
    q[order] = np.arange(n) / max(n, 1)
    cls = np.minimum((q * 10).astype(np.int64), 9)
    cls[q >= 0.99] = 10
    cls[q >= 0.999] = 11
    return cls


def _cpm(x):
    s = x.sum()
    return x * (1e6 / s) if s > 0 else np.zeros_like(x)


def _lr_signal(pred_v, obs_cpm, cls) -> float:
    """common.m_lr_signal on valid-bin arrays with precomputed strata (same formula)."""
    lr = np.log((_cpm(pred_v) + PSEUDO) / (obs_cpm + PSEUDO))
    cnt = np.bincount(cls, minlength=12)[:12]
    sm = np.bincount(cls, weights=lr, minlength=12)[:12]
    ok = cnt > 0
    return float(np.sqrt(np.mean((sm[ok] / cnt[ok]) ** 2)))


def blocks(x, valid, w) -> tuple:
    """(sums over w-bin blocks, block valid = all bins valid)."""
    n = (x.shape[0] // w) * w
    xb = np.asarray(x[:n], np.float64).reshape(-1, w).sum(1)
    vb = np.asarray(valid[:n], bool).reshape(-1, w).all(1)
    return xb, vb


def fit_logk(xs, os_, ctxs, block=1) -> float:
    """log k minimizing the m_lr_signal of the enriched x against o, all chromosomes pooled into
    one track (strata from x), at `block` bins per unit."""
    X, O, B = [], [], []
    for x, o, c in zip(xs, os_, ctxs):
        x = np.asarray(x, np.float64)
        o = np.asarray(o, np.float64)
        v = np.asarray(c["valid"], bool)
        b = _background(x, c)
        if block > 1:
            x, vb = blocks(x, v, block)
            o, _ = blocks(o, v, block)
            b, _ = blocks(b, v, block)
            v = vb
        X.append(x[v]); O.append(o[v]); B.append(b[v])
    x, o, b = np.concatenate(X), np.concatenate(O), np.concatenate(B)
    if x.sum() <= 0 or o.sum() <= 0:
        return 0.0
    b = b * (x.sum() / b.sum()) if b.sum() > 0 else b
    cls = _signal_strata(_cpm(x))
    oc = _cpm(o)
    bm = float(b.mean())

    def obj(lk):
        return _lr_signal(np.maximum(b + math.exp(lk) * (x - b), FLOOR * bm), oc, cls)

    r = minimize_scalar(obj, bounds=FIT_BOUNDS, method="bounded", options={"xatol": 1e-3})
    return float(r.x)


def fit_symmetric(xa, xb, ctxs, block=FIT_BLOCK) -> float:
    """d = (log k_AB - log k_BA) / 2. Each directional fit takes its strata from its own noisy
    source track, so it is attenuated toward a shrink (regression to the mean); the attenuation
    cancels in the difference when the two tracks are equally noisy."""
    return 0.5 * (fit_logk(xa, xb, ctxs, block) - fit_logk(xb, xa, ctxs, block))


def fit(pairs, load, ctx_of, chroms) -> dict:
    """One log_k for the given pairs: the symmetric 1 kb estimate, every pair's chromosomes
    pooled into one track a side."""
    xa, xb, cs = [], [], []
    for a, b in pairs:
        for c in chroms:
            xa.append(load(a, c)); xb.append(load(b, c)); cs.append(ctx_of(b, c))
    p = default_params()
    p["log_k"] = fit_symmetric(xa, xb, cs) if xa else 0.0
    return p


def to_priors(params) -> dict:
    """synthgen priors keys: library.enrich_logsd (log SD of s_l) and view.snr_sd."""
    return {"library.enrich_logsd": float(params["enrich_logsd"]),
            "view.snr_sd": float(params["view_snr_sd"])}
