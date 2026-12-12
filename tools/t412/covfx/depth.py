"""Sequencing depth (`log2_depth`) as read-level thinning of a filtered, deduplicated library.

Mechanism (cruxvault/results/t412_covfx/depth/REPORT.md). A depth view keeps each fragment of
its parent's final tagAlign with probability q = depth_to / depth_from (the real arms keep an
exact-size random subset, `tools/onion_data/align_views.py::thin_nested`). A 25 bp bin counts the
fragments that cover its centre (MACS2 pileup), so each fragment in the bin is kept or dropped as
a unit, and the bin count of the view is Binomial(c, q) given the parent count c (hypergeometric
for an exact-size subset; the difference is of order 1 / n_fragments).

    q <= 1, integer x:  rng None -> q * x;  rng given -> Binomial(x, q)           (exact)
    q > 1,  integer x:  rng None -> q * x;  rng given -> x + Poisson((q - 1) x)   (more reads of
                        the same library; library saturation is not modelled, see REPORT.md)
    non-integer x (the Average): rng given -> Poisson(q * x)

q comes from the two rows: `log2_depth` (or log2 of `depth_reads`) of `cov_to` minus that of
`cov_from`, as a ratio, times the fitted `fraction_scale` (the measured count share per read
share; 1 for exact thinning). A `fraction` key in `params` replaces q: that is the random
transform (a random depth fraction, the contract's rule for a transform with no free parameter).
"""
import math

import numpy as np

NAME = "depth"
COVARIATES = ("log2_depth",)
STAGE = "units"
PARAM_RANGES = {"fraction": (0.0625, 1.0), "fraction_scale": (0.9, 1.1)}

# Fitted on chr1 of 60 training experiments per depth level (Solar job 513074): 1.00008 (0.50),
# 0.99987 (0.25), 0.99976 (0.125); all round to 1.0000. Exact read thinning predicts 1.
_FITTED = {"fraction_scale": 1.0}


def default_params() -> dict:
    return dict(_FITTED)


def log2_depth(cov) -> float:
    """log2 depth of a row: its `log2_depth` key if present, else log2 of `depth_reads`."""
    v = cov.get("log2_depth")
    if v not in (None, ""):
        return float(v)
    d = cov.get("depth_reads")
    if d in (None, ""):
        raise KeyError(f"{cov.get('measurement_id', '?')}: neither log2_depth nor depth_reads")
    d = float(d)
    if not d > 0:
        raise ValueError(f"{cov.get('measurement_id', '?')}: depth_reads {d} is not positive")
    return math.log2(d)


def fraction(cov_from, cov_to, params=None) -> float:
    """The depth ratio q that `apply` uses."""
    p = default_params() if params is None else params
    if "fraction" in p:
        return float(p["fraction"])
    return 2.0 ** (log2_depth(cov_to) - log2_depth(cov_from)) * float(p.get("fraction_scale", 1.0))


def apply(x, cov_from, cov_to, ctx, rng=None, params=None) -> np.ndarray:
    random = params is not None and "fraction" in params
    if not random and (cov_from is cov_to or log2_depth(cov_from) == log2_depth(cov_to)):
        return x
    q = fraction(cov_from, cov_to, params)
    if not (math.isfinite(q) and q >= 0):
        raise ValueError(f"depth fraction {q} is not a finite non-negative number")
    xf = np.asarray(x, np.float64)
    if rng is None:
        return (q * xf).astype(np.float32)
    xr = np.rint(xf)
    if not (np.all(xf >= 0) and np.array_equal(xr, xf)):
        return rng.poisson(q * np.maximum(xf, 0.0)).astype(np.int64)
    xi = xr.astype(np.int64)
    if q <= 1.0:
        return rng.binomial(xi, q).astype(np.int64)
    return xi + rng.poisson((q - 1.0) * xf).astype(np.int64)


def fit(pairs, load, ctx_of, chroms) -> dict:
    """fraction_scale = median over pairs of (view count sum / parent count sum) / q_reads, on
    the valid bins of `chroms`. Exact read thinning gives 1."""
    ratios = []
    for row_from, row_to in pairs:
        q = 2.0 ** (log2_depth(row_to) - log2_depth(row_from))
        s_from = s_to = 0.0
        for c in chroms:
            v = ctx_of(row_to, c)["valid"]
            s_from += float(np.asarray(load(row_from, c), np.float64)[v].sum())
            s_to += float(np.asarray(load(row_to, c), np.float64)[v].sum())
        if s_from > 0 and q > 0:
            ratios.append(s_to / s_from / q)
    if not ratios:
        return default_params()
    return {"fraction_scale": float(np.median(ratios))}


def random_params(rng) -> dict:
    return {k: float(rng.uniform(lo, hi)) for k, (lo, hi) in PARAM_RANGES.items()}


def to_priors(params) -> dict:
    """synthgen priors keys. The base-view depth draw (`depth.<class>.log2_mean`,
    `depth.<class>.log2_sd`) is measured on base rows, not on pairs, so it is not set here."""
    p = default_params() if params is None else params
    return {"depth.fraction_scale": float(p.get("fraction_scale", 1.0))}
