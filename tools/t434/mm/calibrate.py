# (Written by Claude for Max 2026-12-01)
"""The calibrated predictive distribution of the core, a post-hoc layer (sprint 24, line spec; method and evidence:
line calib, notes/calib.md; code: mmlib, imported unchanged).

Ratio model (mmlib.mixture): a bin's true core is r x vhat (vhat = the network's predicted core floored at 0.05), with r
drawn from a discrete mixing distribution G_k on 30 fixed ratios (0 and 1/64 to 64); k = the bin's stratum, one of 30
quantile strata of vhat per assay. G_k is the nonparametric maximum-likelihood fit (EM) to VALIDATION libraries' overlap
counts y ~ Poisson(counts_per_core(T, L) x r x vhat) at each library's own depth: the Poisson kernel takes read
sampling out, so G_k is uncertainty about the core itself. Never fitted on the scored target; at least
MIN_LIBRARIES libraries of the assay (else the assay group's fit).

Use (notes/measurement_model_v2.md section 5): p-value rendering (each grid value rendered, then the mean in the
asinh unit) and confidence (intervals, PIT, log-likelihood of counts). Point predictions of counts and fold enrichment
stay the network's own mean rendered by the formulas.

Deduplication: when the requested track's single-end formula is active, each grid value r_j vhat is deduplicated
(point formula) before it is rendered, in every unit; otherwise this calls mmlib's own functions.
"""
from __future__ import annotations

import numpy as np
from scipy.special import gammaln, pdtr

from . import render as R
from ._mmlib import F, M
from .params import KAPPA_OFFSET_MMLIB, TrackParams

MIN_LIBRARIES = 5        # line calib round 2: the mixture's mean needs about 5 or more libraries per assay
#: assay groups for the fallback fit (sprint 23's and sprint 24's groups)
ASSAY_GROUP = {"H3K4me3": "H3K4me3", "H3K27ac": "H3K27ac_H3K9ac", "H3K9ac": "H3K27ac_H3K9ac", "H3K4me1": "H3K4me1",
               "H3K27me3": "broad", "H3K9me3": "broad", "H3K36me3": "broad", "H3K79me2": "broad", "H4K20me1": "broad",
               "H3K9me2": "broad", "CTCF": "ctcf_other", "EZH2": "ctcf_other", "H3K4me2": "ctcf_other",
               "H2AFZ": "ctcf_other", "H3F3A": "ctcf_other", "ATAC-seq": "ctcf_other", "DNase-seq": "dnase"}


def group_of(assay: str) -> str:
    return ASSAY_GROUP.get(assay, "other")


def fit(tracks: list, scale: str = "bin", grid=M.RATIO_GRID, min_libraries: int = MIN_LIBRARIES,
        kappa_offset=KAPPA_OFFSET_MMLIB, **em_kw) -> dict:
    """Fit G per stratum on validation tracks of one assay (or one assay group). Each track: dict(y = overlap counts,
    vhat = predicted core, T, L, library = id of the library (replicates of one library count once), and for
    scale "block" valid = bool mask; arrays of whole chromosomes for "block", of valid bins for "bin").
    scale "bin": single 25 bp bins (counts unit, log-likelihood, coverage); "block": 200 bp blocks of read starts (the
    pileup units; mmlib.mixture.block_stats). Returns dict(edges, G, info, scale, n_libraries, enough)."""
    libs = {t.get("library", i) for i, t in enumerate(tracks)}
    stats = []
    for t in tracks:
        if scale == "bin":
            c = R.counts_per_core(t["T"], t["L"], kappa_offset)
            stats.append(M.suff_stats(np.asarray(t["y"]), np.asarray(t["vhat"]), c))
        elif scale == "block":
            stats.append(M.block_stats(np.asarray(t["y"]), np.asarray(t["vhat"]), np.asarray(t["valid"], bool),
                                       t["L"], t["T"]))
        else:
            raise ValueError(scale)
    pooled = M.merge_stats(stats)
    edges = M.strata_edges(pooled["lv"], pooled["n"])
    G, info = M.fit_strata(pooled, edges, grid, **em_kw)
    return dict(edges=edges, G=G, info=info, scale=scale, n_libraries=len(libs), enough=len(libs) >= min_libraries,
                grid=np.asarray(grid))


def choose(assay: str, fits_by_assay: dict, fits_by_group: dict) -> dict:
    """The assay's own fit when it had at least MIN_LIBRARIES libraries, else its group's (line calib's rule)."""
    f = fits_by_assay.get(assay)
    if f is not None and f["enough"]:
        return f
    g = fits_by_group.get(group_of(assay))
    if g is None:
        raise KeyError(f"no fit for {assay} or its group {group_of(assay)}")
    return g


def strata(fitres: dict, vhat) -> np.ndarray:
    """Each bin's stratum: from vhat (bin fit) or from its 200 bp moving mean (block fit; full-chromosome arrays)."""
    v = M.block_core(vhat) if fitres["scale"] == "block" else np.asarray(vhat, np.float64)
    return M.assign(v, fitres["edges"])


def _grid_means(vhat, p: TrackParams, grid, kappa_offset, dedup: bool):
    """[N, J] mean overlap count of each grid value r_j max(vhat, V_FLOOR), deduplicated (point formula) if active."""
    c = R.counts_per_core(p.T, p.read_length, kappa_offset)
    base = c * np.maximum(np.asarray(vhat, np.float64), M.V_FLOOR)
    out = np.empty((len(base), len(grid)))
    for j, r in enumerate(grid):
        out[:, j] = R.dedup_nb(base * r, None, p, "point", "keep", False, kappa_offset)[0] if (dedup and r > 0) \
            else base * r
    return out


def _active(p: TrackParams, dedup: bool) -> bool:
    return bool(dedup and p.dedup_inputs()["active"])


def counts_mean(vhat, strata_, G, p: TrackParams, grid=M.RATIO_GRID, dedup: bool = True,
                kappa_offset=KAPPA_OFFSET_MMLIB):
    """Mean overlap count per bin under the mixture, at the requested track p (counts unit)."""
    if not _active(p, dedup):
        return M.counts_mixture_mean(vhat, strata_, G, R.counts_per_core(p.T, p.read_length, kappa_offset), grid)
    mj = _grid_means(vhat, p, grid, kappa_offset, True)
    return (np.asarray(G)[strata_] * mj).sum(1)


def counts_loglik(y, vhat, strata_, G, p: TrackParams, grid=M.RATIO_GRID, dedup: bool = True,
                  kappa_offset=KAPPA_OFFSET_MMLIB, chunk: int = 400000):
    """Per-bin log P(y) under the Poisson mixture at track p (the proper score)."""
    if not _active(p, dedup):
        return M.mix_loglik(y, vhat, strata_, G, R.counts_per_core(p.T, p.read_length, kappa_offset), grid)
    y = np.asarray(y, np.float64)
    lG = np.log(np.maximum(np.asarray(G), 1e-300))
    out = np.empty(len(y))
    for a in range(0, len(y), chunk):
        sl = slice(a, a + chunk)
        mj = np.maximum(_grid_means(np.asarray(vhat)[sl], p, grid, kappa_offset, True), 1e-300)
        yy = y[sl][:, None]
        Lm = np.where(mj > 1e-299, yy * np.log(mj) - mj - gammaln(yy + 1), np.where(yy == 0, 0.0, -np.inf))
        Lm = Lm + lG[strata_[sl]]
        mx = Lm.max(1)
        out[sl] = mx + np.log(np.exp(Lm - mx[:, None]).sum(1))
    return out


def counts_pit(y, vhat, strata_, G, p: TrackParams, rng, grid=M.RATIO_GRID, dedup: bool = True,
               kappa_offset=KAPPA_OFFSET_MMLIB):
    """Randomized PIT per bin under the mixture at track p."""
    if not _active(p, dedup):
        return M.mix_pit(y, vhat, strata_, G, R.counts_per_core(p.T, p.read_length, kappa_offset), rng, grid)
    y = np.asarray(y, np.float64)
    mj = _grid_means(vhat, p, grid, kappa_offset, True)
    Gk = np.asarray(G)[strata_]
    lo = np.zeros(len(y)); hi = np.zeros(len(y))
    for j in range(len(grid)):
        hi += Gk[:, j] * (pdtr(y, mj[:, j]) if grid[j] > 0 else 1.0)
        ok = y >= 1
        lo[ok] += Gk[ok, j] * (pdtr(y[ok] - 1, mj[ok, j]) if grid[j] > 0 else 1.0)
    return lo + rng.random(len(y)) * (hi - lo)


def coverage(pit, level: float = 0.9) -> float:
    """Share of bins whose PIT falls in the central interval of probability `level` (0.9 -> [0.05, 0.95])."""
    a = (1.0 - level) / 2.0
    u = np.asarray(pit)
    return float(np.mean((u >= a) & (u <= 1.0 - a)))


def render(vhat, strata_, G, p: TrackParams, kind: str, lam=None, sc=None, trunc: str | None = None,
           grid=M.RATIO_GRID, dedup: bool = True, kappa_offset=KAPPA_OFFSET_MMLIB):
    """Arm d: per bin, the mean over r ~ G_k of the rendered value of the core r vhat in the unit of `kind` ("pval":
    asinh(-log10 p); "fe": asinh(FE)), at track p, background `lam` (per bin, from render.background) or flat.
    With a flat background and no active deduplication this is mmlib.mixture.render_mixture itself."""
    trunc = trunc or R.default_trunc(p)
    vf = np.maximum(np.asarray(vhat, np.float64), M.V_FLOOR)
    if lam is None and not _active(p, dedup):
        lam_f, sc_f = R.flat_background(p)
        C = p.control_depth_used if (p.sval_rule == "min" and np.isfinite(p.control_depth_used)) else None
        return M.render_mixture(vf, strata_, G, kind, p.T, p.read_length, p.frag_len, C=C, trunc=trunc, grid=grid)
    if lam is None:
        lam, sc = R.flat_background(p)
    lam_f, _ = R.flat_background(p)
    lam_b = np.broadcast_to(np.asarray(lam, np.float64), vf.shape)
    er_max = float(F.er_of_core(vf * (lam_f / lam_b), lam_b, p.read_length, p.frag_len, sc).max()) * float(grid.max())
    const = np.ndim(lam) == 0
    _, _, tb = F.setup(er_max, kind, p.T, p.read_length, p.frag_len,
                       lam=np.asarray([float(lam)]) if const else lam_b, sc=sc, nl=2 if const else None, trunc=trunc)
    Gk = np.asarray(G)[strata_]
    out = np.zeros(len(vf))
    c = R.counts_per_core(p.T, p.read_length, kappa_offset)
    for j, r in enumerate(grid):
        vj = vf * r
        if dedup and r > 0 and _active(p, True):
            vj = R.dedup_nb(vj * c, None, p, "point", "keep", False, kappa_offset)[0] / c
        er = F.er_of_core(vj * (lam_f / lam_b), lam_b, p.read_length, p.frag_len, sc)
        out += Gk[:, j] * F.table_eval(tb, er, lam_b)
    return out


__all__ = ["MIN_LIBRARIES", "ASSAY_GROUP", "group_of", "fit", "choose", "strata", "counts_mean", "counts_loglik",
           "counts_pit", "coverage", "render"]
