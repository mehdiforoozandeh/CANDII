# (Written by Claude for Max 2026-11-30)
"""MACS2's formula and the core-to-track mappings of the measurement model (sprint 24, line calib).

Ported from sprint 10 `scripts/counts/cnt_lib.py` (box, mlog10_sf, trunc_eff, round_lam, macs2_lambda) and sprint 19
`scripts/cov/t2/r4_score.py` (etab, fwd) with sprint 19's conventions (MACS2's strict upper tail, bdgcmp's truncation of
the pileup, rounding of a control-based lambda; a flat lambda is not rounded, as sprint 19's `fc_score.py`). The one
generalization: `sampling_table` also tabulates the expectation of asinh(FE) = asinh(scaled pileup / lambda) over read
sampling (kind "fe"), beside asinh(-log10 p) (kind "pval").

Core v = fold enrichment over a flat background (FE). With depth T (reads in the track), read length L, fragment length d,
control depth C (None without a control):
  25 bp read-overlap counts      mu = v T (L + 24) / G_HS                            (counts_per_core)
  MACS2's scaled pileup          v * lambda;  reads overlapping the pileup window R ~ Poisson(ER), ER = v lambda / k,
                                 k = E[overlapped window bins per read] d / (nd (L + 24)) * (m / T), m = min(T, C)
numpy and scipy only.
"""
import numpy as np
from scipy.special import gammainc, gammaln

G_HS = 2.7e9
LN10 = np.log(10.0)
ER_HI = 3.0e4
ER_CAP = 2.0e6          # tables never extend beyond this many reads per window (values above are clipped to it)


def counts_per_core(T, L):
    """Expected 25 bp read-overlap count per unit core (FE 1) at depth T and read length L: T (L + 24) / G_HS."""
    return float(T) * (float(L) + 24.0) / G_HS


def kappa(L):
    """Bins of 25 bp overlapped per read of length L, on average: (L + 24) / 25."""
    return (float(L) + 24.0) / 25.0


def box(v, nb):
    """Centred moving sum over nb bins (zeros outside)."""
    nb = max(1, int(nb))
    v = np.asarray(v, np.float64)
    cs = np.concatenate([[0.0], np.cumsum(v)])
    i = np.arange(len(v))
    lo = np.clip(i - nb // 2, 0, len(v)); hi = np.clip(i - nb // 2 + nb, 0, len(v))
    return cs[hi] - cs[lo]


def trunc_eff(x, T):
    """Pileup as bdgcmp scores it (per million treatment reads, 5 decimals, back-scaled and truncated to an integer)."""
    tm = float(T) / 1e6
    k = np.round(np.asarray(x, np.float64))
    keff = np.floor(np.round(k / tm, 5) * tm + 1e-9)
    return np.maximum(np.asarray(x, np.float64) - (k - keff), 0.0)


def round_lam(lam, T):
    tm = float(T) / 1e6
    return np.round(np.asarray(lam, np.float64) / tm, 5) * tm


def mlog10_sf(k, lam, strict=True):
    """-log10 P(N > k) (strict, MACS2's convention) or -log10 P(N >= k), N ~ Poisson(lam), k >= 0 real."""
    k, lam = np.broadcast_arrays(np.asarray(k, np.float64) + (1.0 if strict else 0.0), np.asarray(lam, np.float64))
    out = np.zeros(k.shape)
    pos = k > 0
    kk, ll = k[pos], lam[pos]
    g = gammainc(kk, ll)
    v = np.empty_like(g)
    ok = g > 1e-280
    v[ok] = -np.log10(g[ok])
    bad = ~ok
    if bad.any():
        a, xx = kk[bad], ll[bad]
        lp = a * np.log(xx) - xx - gammaln(a + 1) - np.log1p(-np.minimum(xx / (a + 1), 0.999))
        v[bad] = -lp / LN10
    out[pos] = v
    return np.maximum(out, 0.0)


def window(L, d):
    """MACS2's pileup window in 25 bp bins (nd = round(d / 25)) and the distribution q of the number of window bins a
    read overlaps, over all reads that overlap the window (uniform start positions): mean Ek, second moment Ek2."""
    nd = max(1, round(float(d) / 25.0))
    Li = int(L)
    st = np.arange(-Li + 1, 25 * nd)
    kb = np.array([min(a + Li - 1, 25 * nd - 1) // 25 - max(a, 0) // 25 + 1 for a in st], int)
    q = np.bincount(kb).astype(float); q /= q.sum()
    j = np.arange(len(q))
    return dict(nd=nd, Ek=float((j * q).sum()), Ek2=float((j ** 2 * q).sum()), q=q)


def flat_lambda(T, d, C=None):
    """(lambda, sc): the genome-wide background d m / G_HS at MACS2's depth m = min(T, C) (m = T without a control),
    and the treatment scale m / T."""
    T = float(T)
    m = T if (C is None or not np.isfinite(float(C))) else min(T, float(C))
    return d * m / G_HS, m / T


def control_lambda(T, d, ctl, Lc, C, trunc=True):
    """(lambda per bin, sc) from a control's 25 bp overlap counts `ctl` (full chromosome, already at depth C) as MACS2:
    max of the genome background and the control's d, 1 kb and 10 kb windows, scaled to m = min(T, C); rounded as
    bdgcmp writes it (trunc=True, sprint 19's lam_of)."""
    T, C = float(T), float(C)
    m = min(T, C)
    ctl = np.asarray(ctl, np.float64)
    lam = np.full(len(ctl), d * m / G_HS)
    c5 = ctl / ((float(Lc) + 24.0) / 25.0)
    for w in (float(d), 1000.0, 10000.0):
        lam = np.maximum(lam, (m / C) * (d / w) * box(c5, max(1, round(w / 25.0))))
    if trunc:
        lam = round_lam(lam, T)
    return lam, m / T


def cfac(L, d, sc, Ek=None):
    """Scaled pileup per read overlapping the window: E[k] d / (nd (L + 24)) * sc (sprint 19's cfac)."""
    w = window(L, d)
    Ek = w["Ek"] if Ek is None else Ek
    return Ek * d / (w["nd"] * (float(L) + 24.0)) * sc


def er_of_core(v, lam, L, d, sc):
    """Expected reads overlapping the pileup window for core v: ER = v lambda / cfac."""
    return np.asarray(v, np.float64) * np.asarray(lam, np.float64) / cfac(L, d, sc)


def macs2_roundtrip(x, sval):
    """ENCODE's MACS2 per-million round trip (line starts, scripts/starts/pileup_truth.py, the lines after "The product
    went through MACS2's per-million bedGraphs"): callpeak --SPMR writes a value per million reads with 5 decimals,
    bdgcmp -S sval multiplies it back in 32-bit floats; sval = MACS2's depth m / 10^6 (m = min(T, C)). Returns float32."""
    s32 = np.float32(sval)
    return np.round(np.asarray(x, np.float64) / float(s32), 5).astype(np.float32) * s32


def macs2_pileup(k, sc, sval):
    """The pileup bdgcmp scores: the integer part of the round-tripped scaled pileup k sc (k = fragments covering a base
    at the treatment's depth). With sc = 1: k - 1 whenever k 10^6 / T is not exact in 5 decimals (T = 30 M: k = 1, 4, 7,
    ...; T = 60 M: k = 2, 5, 8, ...; T = 50 M: never)."""
    return np.floor(macs2_roundtrip(np.asarray(k, np.float64) * sc, sval) + np.float32(0.0)).astype(np.float64)


def macs2_pileup_ceil1(k, sc, sval):
    """The integer pileup bdgcmp scores, corrected (added 2026-12-01 by line h2h from line deep's finding,
    notes/deep.md 06:25 and 06:41; deep's implementations scripts/deep/rescore.py pileup_rule(..., "ceil1") and
    scripts/deep/lattice.py levels(..., "ceil1")): the largest integer strictly below the exact product of the float32
    round-tripped per-million value and sval. It differs from macs2_pileup at pileups whose round trip is exact or a hair
    below (at 30 M and 60 M tags: 15, 21, 27, 30, ...), which are scored one lower; it reproduces the absent floor levels
    of all 45 ChIP-seq tracks of the 2019 truth and the level masses of six 2026 test-bed libraries."""
    s32 = np.float32(sval)
    x = np.round(np.asarray(k, np.float64) * sc / float(s32), 5).astype(np.float32).astype(np.float64)
    p = x * float(sval)
    return np.where(p > 0, np.ceil(p) - 1.0, 0.0)


TRUNC_MODES = ("s10", "none", "macs2", "macs2_raw", "macs2_ceil1")


def sampling_table(kind, L, T, d, sc, lam_lo, lam_hi, er_hi=ER_HI, nm=240, nl=90, mono=False, trunc="s10"):
    """E over read sampling of asinh(-log10 p) (kind "pval") or of asinh(FE) = asinh(scaled pileup / lambda) (kind "fe")
    on a grid of (ER, lambda). trunc (p-value only; added 2026-12-01):
      "s10"       (default) sprint 19's etab: the window's compound-Poisson overlap sum (Panjer recursion when ER <= 150,
                  24-node Gauss-Hermite above) as the pileup, with sprint 10's approximate truncation (trunc_eff at T)
      "none"      the same window model without truncation
      "macs2"     line starts' emulation of ENCODE's pipeline: the fragment pileup at a base is Poisson with mean
                  ER E[k] d / (nd (L + 24)) (the same expected pileup), scaled by sc, sent through MACS2's per-million
                  round trip at sval = T sc / 10^6 and truncated (macs2_pileup); lambda through the same round trip.
                  Needs the track's exact T and C (the truncation pattern changes with the last digits of m).
      "macs2_raw" the same per-base model without the round trip
      "macs2_ceil1" (added 2026-12-01) as "macs2" with the corrected integer step (macs2_pileup_ceil1); "macs2" is off by
                  one at pileups whose round trip is exact or a hair below and is kept only so recorded outputs reproduce
    The FE kind uses the untruncated window pileup."""
    if kind not in ("pval", "fe"):
        raise ValueError(kind)
    if trunc not in TRUNC_MODES:
        raise ValueError(trunc)
    w = window(L, d)
    nd, q, Ek, Ek2 = w["nd"], w["q"], w["Ek"], w["Ek2"]
    c_ = d / (nd * (float(L) + 24.0)) * sc
    er_hi = float(min(max(er_hi, 2e-3), ER_CAP))
    mg = np.concatenate([[0.0], np.geomspace(1e-3, er_hi, nm)])
    lg = np.geomspace(max(lam_lo, 1e-6) * 0.999, lam_hi * 1.001 + 1e-9, max(2, int(nl)))
    if kind == "pval" and trunc in ("macs2", "macs2_raw", "macs2_ceil1"):
        from scipy.stats import poisson
        sval = float(T) * sc / 1e6
        mu_per_er = Ek * d / (nd * (float(L) + 24.0))           # unscaled expected pileup per expected read in the window
        lam_e = macs2_roundtrip(lg, sval).astype(np.float64) if trunc in ("macs2", "macs2_ceil1") else lg
        gx, gw = np.polynomial.hermite_e.hermegauss(40)
        gw = gw / gw.sum()
        tab = np.zeros((len(mg), len(lg)))
        for i, er in enumerate(mg):
            mu = er * mu_per_er
            if mu <= 400:
                k = np.arange(int(mu + 12 * np.sqrt(mu) + 30) + 1, dtype=np.float64)
                pmf = poisson.pmf(k, mu) if mu > 0 else (k == 0).astype(float)
            else:
                k = np.maximum(np.round(mu + np.sqrt(mu) * gx), 0.0); pmf = gw
            ke = (macs2_pileup(k, sc, sval) if trunc == "macs2" else
                  macs2_pileup_ceil1(k, sc, sval) if trunc == "macs2_ceil1" else k * sc)
            tab[i] = (pmf[:, None] * np.arcsinh(mlog10_sf(ke[:, None], lam_e[None, :]))).sum(0) / max(pmf.sum(), 1e-300)
        return dict(mg=mg, lg=lg, tab=tab, Ek=Ek, nd=nd, kind=kind, mono_fix=0.0, trunc=trunc)
    if kind == "pval" and trunc == "s10":
        f = lambda S: np.arcsinh(mlog10_sf(trunc_eff(S * c_, T)[:, None], lg[None, :]))
    elif kind == "pval":
        f = lambda S: np.arcsinh(mlog10_sf((S * c_)[:, None], lg[None, :]))
    else:
        f = lambda S: np.arcsinh((S * c_)[:, None] / lg[None, :])
    tab = np.zeros((len(mg), len(lg)))
    gx, gw = np.polynomial.hermite_e.hermegauss(24)
    gw = gw / gw.sum()
    jj = np.arange(len(q))
    for i, m in enumerate(mg):
        if m <= 150:
            smax = int(m * Ek + 12 * np.sqrt(m * Ek2) + 30)
            fpm = np.zeros(smax + 1); fpm[0] = np.exp(-m)
            for s_ in range(1, smax + 1):
                j = jj[1:min(len(q), s_ + 1)]
                fpm[s_] = m / s_ * (j * q[j] * fpm[s_ - j]).sum()
            S_ = np.arange(smax + 1, dtype=np.float64)
            tab[i] = (fpm[:, None] * f(S_)).sum(0) / max(fpm.sum(), 1e-300)
        else:
            Sv = np.maximum(m * Ek + np.sqrt(m * Ek2) * gx, 0)
            tab[i] = (gw[:, None] * f(Sv)).sum(0)
    mono_fix = 0.0
    if mono:
        t2 = np.maximum.accumulate(tab, axis=0); mono_fix = float(np.abs(t2 - tab).max()); tab = t2
    return dict(mg=mg, lg=lg, tab=tab, Ek=Ek, nd=nd, kind=kind, mono_fix=mono_fix, trunc=trunc)


def _li(lg, lam):
    ll = np.log(np.clip(lam, lg[0], lg[-1])); lgl = np.log(lg)
    il = np.clip(np.searchsorted(lgl, ll) - 1, 0, len(lg) - 2)
    fl = np.clip((ll - lgl[il]) / (lgl[il + 1] - lgl[il]), 0, 1)
    return il, fl


def table_eval(tb, ER, lam):
    """Bilinear interpolation of a table (keys mg, lg, tab) at (ER, lambda): linear in ER, in log lambda (r4 fwd)."""
    mg, lg, tab = tb["mg"], tb["lg"], tb["tab"]
    ER = np.asarray(ER, np.float64)
    lam = np.broadcast_to(np.asarray(lam, np.float64), ER.shape)
    im = np.clip(np.searchsorted(mg, ER) - 1, 0, len(mg) - 2)
    fm = np.clip((ER - mg[im]) / (mg[im + 1] - mg[im]), 0, 1)
    il, fl = _li(lg, lam)
    return ((1 - fm) * (1 - fl) * tab[im, il] + fm * (1 - fl) * tab[im + 1, il]
            + (1 - fm) * fl * tab[im, il + 1] + fm * fl * tab[im + 1, il + 1])


def setup(v_max_er, kind, T, L, d, C=None, lam=None, sc=None, er_mult=1.0, nl=None, trunc="s10"):
    """(lambda array or scalar, sc, table) for rendering at (T, L, d): flat lambda unless `lam` (per bin) is given.
    The table covers ER up to er_mult times `v_max_er` (the largest ER that will be asked for)."""
    if lam is None:
        lam, sc = flat_lambda(T, d, C)
        lo = hi = lam
        nl = 2 if nl is None else nl
    else:
        lam = np.asarray(lam, np.float64)
        lo, hi = float(lam.min()), float(lam.max())
        nl = 90 if nl is None else nl
    tb = sampling_table(kind, L, T, d, sc, lo, hi, er_hi=max(ER_HI, float(v_max_er) * er_mult * 1.01), nl=nl, trunc=trunc)
    return lam, sc, tb


def render_point(v, kind, T, L, d, C=None, lam=None, sc=None, tb=None, trunc="s10"):
    """Arm (c): the formula's expectation over read sampling at the point prediction v (core, floored at 0), in the
    unit of `kind` ("pval": asinh(-log10 p); "fe": asinh(FE)). With lam=None the background is flat."""
    v = np.maximum(np.asarray(v, np.float64), 0.0)
    if lam is None:
        lam_, sc_ = flat_lambda(T, d, C)
    else:
        lam_, sc_ = np.asarray(lam, np.float64), sc
    ER = er_of_core(v, lam_, L, d, sc_)
    if tb is None:
        lam_, sc_, tb = setup(float(ER.max()), kind, T, L, d, C, lam, sc, trunc=trunc)
    return table_eval(tb, ER, lam_)
