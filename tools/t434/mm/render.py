# (Written by Claude for Max 2026-12-01)
"""Prediction-time rendering of the measurement model in numpy (sprint 24, line spec; notes/measurement_model_v2.md).

Turns a predicted core v (density of distinct fragments relative to a uniform spread, per 25 bp bin, 1-D arrays of a
whole chromosome or of concatenated valid bins) into a requested track (`params.TrackParams`): overlap counts,
MACS2's fragment pileup, fold enrichment and the p-value, with the fixed formulas of `head.py` (counts) and of mmlib
(line calib's port of MACS2's formula, imported, not modified). The p-value and fold-enrichment units are the
expectation over read sampling at the requested experiment (`mmlib.formula.render_point`), in asinh units, with
MACS2's per-million truncation when the track's T (and C) are exact ("macs2_ceil1", the corrected integer step, since
2026-12-01 07:20), sprint 10's approximation otherwise.

The background. FE = pileup / lambda with MACS2's local lambda = ell x the flat background (ell >= 1): from a control
(observed, or the network's predicted control at the control's depth: `background(..., control=...)`), from the
track's own 10 kb window when the assay has no control (ATAC-seq, DNase-seq: `self_counts=`), or flat. For a core v
(density) the rendered FE core passed to mmlib is v_FE = v' lambda_flat / lambda, so that the expected reads in the
pileup window depend on the density alone and the p-value on the local lambda (mmlib README, "Added 22:55").
Deduplication (single-end, when active) acts first on the density: v' = v x kept share / f.
"""
from __future__ import annotations

import dataclasses
import math

import numpy as np

from ._mmlib import F, M
from .params import KAPPA_OFFSET_MMLIB, TrackParams

G_HS = 2.7e9
POS_STRANDS = 50.0
LAM_MIN = 1e-12
N_MIN, N_MAX = 1e-3, 1e4


def kappa(L, offset=KAPPA_OFFSET_MMLIB):
    return (np.asarray(L, np.float64) + offset) / 25.0


def counts_per_core(T, L, offset=KAPPA_OFFSET_MMLIB):
    """T (L + offset) / G: as mmlib.formula.counts_per_core when offset = 24."""
    return float(T) * (float(L) + offset) / G_HS


def _logexpm1(z):
    return z + np.log(-np.expm1(-z))


def dedup_nb(mu0, size, p: TrackParams, dist: str = "gamma", size_rule: str = "moment", pcr_dispersion=False,
             kappa_offset=KAPPA_OFFSET_MMLIB, when_unknown: str = "off"):
    """numpy twin of head.render_nb for one track: (mu, n) of the rendered NB from mu0 (overlap counts at T before
    deduplication) and the core's NB size (None for dist "point" with size_rule "keep")."""
    m0 = np.asarray(mu0, np.float64)
    di = p.dedup_inputs(when_unknown)
    n = None if size is None else np.clip(np.asarray(size, np.float64), N_MIN, N_MAX)
    if not di["active"]:
        if pcr_dispersion and p.dedup_rule == "none" and n is not None:
            mf = float(np.dot(di["share"], di["pcr_factor"]))
            return m0, n * m0 / (m0 + (mf - 1.0) * n)
        return m0, n
    kap = float(kappa(p.read_length, kappa_offset))
    w = np.asarray(di["share"], np.float64); nd = np.asarray(di["nd_per_tag"], np.float64)
    fc = np.asarray(di["f_c"], np.float64)
    lam = np.maximum(m0[:, None] * nd[None, :] / (kap * POS_STRANDS), LAM_MIN)          # [N, R]
    if dist == "gamma":
        if n is None:
            raise ValueError("dist gamma needs the size")
        z = n[:, None] * np.log1p(lam / n[:, None])
    else:
        z = lam
    one_m = -np.expm1(-z)
    mu = (m0[:, None] * w[None] * one_m / (lam * fc[None])).sum(1)
    if dist == "gamma" and size_rule == "moment":
        with np.errstate(divide="ignore"):
            logA = np.where(w > 0, np.log(np.maximum(w, 1e-300)), -1e4) + np.log(kap * POS_STRANDS) - np.log(nd) - np.log(fc)
        log_mean = np.logaddexp.reduce(logA[None] + np.log(one_m), axis=1)
        x = lam / n[:, None]
        xu, xv = x[:, :, None], x[:, None, :]
        c = n[:, None, None] * np.log1p(xu * xv / (1.0 + xu + xv))
        lc = logA[None, :, None] + logA[None, None, :] - z[:, :, None] - z[:, None, :] + _logexpm1(c)
        log_var = np.logaddexp.reduce(lc.reshape(len(m0), -1), axis=1)
        n_out = np.exp(np.clip(2.0 * log_mean - log_var, np.log(N_MIN), np.log(N_MAX)))
    else:
        n_out = n
    return mu, n_out


def counts(v, p: TrackParams, size=None, dist: str = "gamma", size_rule: str = "moment", pcr_dispersion=False,
           kappa_offset=KAPPA_OFFSET_MMLIB, when_unknown: str = "off") -> dict:
    """Rendered overlap counts of track p from the core v (and its NB size): dict(mu, n, mu0). With size None the
    point formula is used for deduplication (dist "point")."""
    mu0 = np.maximum(np.asarray(v, np.float64), 0.0) * counts_per_core(p.T, p.read_length, kappa_offset)
    if size is None:
        dist, size_rule = "point", "keep"
    mu, n = dedup_nb(mu0, size, p, dist, size_rule, pcr_dispersion, kappa_offset, when_unknown)
    return dict(mu=mu, n=n, mu0=mu0)


def dedup_core(v, p: TrackParams, kappa_offset=KAPPA_OFFSET_MMLIB, when_unknown: str = "off"):
    """The density of the deduplicated track relative to a uniform spread of its T tags: v x kept share / f (point
    formula; the identity where the formula is not active). Used before the pileup units."""
    v = np.maximum(np.asarray(v, np.float64), 0.0)
    c = counts_per_core(p.T, p.read_length, kappa_offset)
    mu, _ = dedup_nb(v * c, None, p, "point", "keep", False, kappa_offset, when_unknown)
    return mu / c


def flat_background(p: TrackParams):
    """(lambda, sc) of a flat background at the track's depth (MACS2's lambda_bg = d m / G, m = MACS2's depth)."""
    C = p.control_depth_used if (p.sval_rule == "min" and np.isfinite(p.control_depth_used)) else None
    return F.flat_lambda(p.T, p.frag_len, C)


def background(p: TrackParams, control=None, control_read_length=None, control_depth=None, self_counts=None):
    """(lambda per bin or scalar, sc): MACS2's local background for track p, from (in order) a control's 25 bp overlap
    counts at depth `control_depth` (observed, or the network's predicted control rendered at that depth; full
    chromosome arrays), the track's own overlap counts (`self_counts`: assays without a control, 10 kb window only),
    or flat. Control-not-observed setting: pass the predicted control (primary); control observed: the measured one."""
    lam_f, sc_f = flat_background(p)
    if control is not None:
        Lc = control_read_length if control_read_length is not None else (
            p.control_read_length if np.isfinite(p.control_read_length) else p.read_length)
        C = control_depth if control_depth is not None else p.control_depth_used
        if not np.isfinite(C):
            raise ValueError("background: the control's depth is needed")
        if p.sval_rule == "min":                                         # MACS2's depth m = min(T, C)
            return F.control_lambda(p.T, p.frag_len, control, Lc, C)
        # sval = the ChIP's tags (m = T): the control scaled to T, then mmlib's rule with C = T
        return F.control_lambda(p.T, p.frag_len, np.asarray(control, np.float64) * (p.T / C), Lc, p.T)
    if self_counts is not None:
        ell = M.local_ratio(self_counts, p.read_length, p.T, d=p.frag_len, control=False)
        return lam_f * ell, sc_f
    return lam_f, sc_f


def _fe_core(vd, p, lam):
    lam_f, _ = flat_background(p)
    if lam is None or np.ndim(lam) == 0:
        return vd * (lam_f / (lam_f if lam is None else float(lam)))
    return vd * (lam_f / np.asarray(lam, np.float64))


def default_trunc(p: TrackParams) -> str:
    """MACS2's per-million truncation is emulated exactly when T (and C) are known to the read: "macs2_ceil1", the
    corrected integer step (the scored pileup is the largest integer strictly below the exact round-trip product; line
    deep, notes/deep.md 2026-12-01; added to mmlib at 07:00, its README), which reproduces all 45 ChIP-seq lattices of
    the 2019 truth and six test-bed libraries; "macs2" (line starts' first emulation) is off by one at pileups 15, 21,
    27, 30, ... (changed 2026-12-01 07:20 MST). Without exact depths, sprint 10's approximation ("s10", mmlib's
    default)."""
    return "macs2_ceil1" if p.exact_depth else "s10"


def pvalue(v, p: TrackParams, lam=None, sc=None, trunc: str | None = None, dedup: bool = True, tb=None,
           kappa_offset=KAPPA_OFFSET_MMLIB):
    """Expected asinh(-log10 p) of track p at the point core v (the formula on the point, arm c)."""
    vd = dedup_core(v, p, kappa_offset) if dedup else np.maximum(np.asarray(v, np.float64), 0.0)
    if lam is None:
        lam, sc = flat_background(p)
    return F.render_point(_fe_core(vd, p, lam), "pval", p.T, p.read_length, p.frag_len, lam=lam, sc=sc, tb=tb,
                          trunc=trunc or default_trunc(p))


def fold_enrichment(v, p: TrackParams, lam=None, sc=None, expectation: bool = True, dedup: bool = True,
                    kappa_offset=KAPPA_OFFSET_MMLIB):
    """Fold enrichment of track p at the point core v: the expectation of asinh(FE) over read sampling
    (expectation=True, the scored unit) or the plain FE v' lambda_flat / lambda (no sampling)."""
    vd = dedup_core(v, p, kappa_offset) if dedup else np.maximum(np.asarray(v, np.float64), 0.0)
    if lam is None:
        lam, sc = flat_background(p)
    vfe = _fe_core(vd, p, lam)
    if not expectation:
        return vfe
    return F.render_point(vfe, "fe", p.T, p.read_length, p.frag_len, lam=lam, sc=sc)


def pileup(v, p: TrackParams, dedup: bool = True, kappa_offset=KAPPA_OFFSET_MMLIB):
    """Expected MACS2 fragment pileup per base (fragments covering a base, scaled to MACS2's depth m): v' d m / G."""
    vd = dedup_core(v, p, kappa_offset) if dedup else np.maximum(np.asarray(v, np.float64), 0.0)
    lam_f, _ = flat_background(p)
    return vd * lam_f


GATE_RULES = ("pe", "all", "none")


def gate(p: TrackParams, T_typ: float, rule: str = "pe") -> TrackParams:
    """The parameters at which to render a request's p-value: the deep-side gate (added 2026-12-02).

    A request whose MACS2 depth m = `p.macs2_depth()` is at least 2-fold deeper than the assay's typical training
    depth T_typ (s = log2(m / T_typ) >= 1) is rendered at the typical depth instead of its own: T = round(T_typ),
    sval_rule "chip" and control_depth_used NaN (MACS2's depth is T_typ, no control limitation), everything else
    (read length, fragment length, run type, ...) unchanged. T_typ is the median T of the assay's training tracks
    (`params.typical_depths`). Rules: "pe" (default, the report's recommendation) gates paired-end requests only;
    "all" gates every request with s >= 1 (the gate as pre-registered on fresh tracks); "none" never gates. Returns
    a new object (`dataclasses.replace`); the input is not changed.

    Deduplication. The tested arm (line fresh's `d_typ`, `scripts/fresh/score.py`: `table(v, T_typ, L, d, None)` and
    `mmlib.mixture.render_mixture` on the core v) applied no deduplication: mmlib has no such step and the core was
    rendered as is. So the gated copy has `dedup_rule` "none", which `dedup_nb` and `dedup_core` recognize as inactive
    (a single-end request under rule "all" would otherwise be thinned by the collision formula at T_typ, which
    was not tested). The `reads_*` fields are then ignored.

    Evidence: report section 5, `notes/runtype.md` and `notes/fresh.md`: on fresh deep tracks rendering at the typical
    depth beat rendering at the track's own by +0.038 [+0.002, +0.068] (s >= 1, 46 tracks, 10 clusters); the gain sits
    on paired-end tracks, while single-end tracks do best at their own depth (7 deep tracks, not resolved).
    This is an empirical correction for over-confident predictions of poorly predicted (weakly enriched) libraries,
    not a physical step: rendering at a shallower depth shrinks the rendered spread. Apply it to p-values only."""
    if rule not in GATE_RULES:
        raise ValueError(f"gate rule {rule!r} not in {GATE_RULES}")
    m = p.macs2_depth()
    for name, x in (("T_typ", T_typ), ("MACS2 depth", m)):
        if x is None or not isinstance(x, (int, float, np.floating)) or not math.isfinite(x) or x <= 0:
            raise ValueError(f"gate: {name} must be positive and known, got {x!r} (track {p.track_id})")
    if rule == "none" or math.log2(m / T_typ) < 1.0:
        return p
    if rule == "pe" and p.run_type != "pe":
        return p
    return dataclasses.replace(p, T=float(round(T_typ)), sval_rule="chip", control_depth_used=float("nan"),
                               dedup_rule="none", source=dict(p.source))


__all__ = ["gate", "GATE_RULES", "counts_per_core", "kappa", "dedup_nb", "counts", "dedup_core", "flat_background", "background",
           "default_trunc", "pvalue", "fold_enrichment", "pileup"]
