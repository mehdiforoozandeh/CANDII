# (Written by Claude for Max 2026-11-30)
"""The calibrated predictive distribution of the core (sprint 24, line calib), its fit and its rendering.

Ratio model. A bin's true core is r * vhat, vhat = max(predicted core, V_FLOOR), r ~ G_k on the fixed grid RATIO_GRID,
k = the bin's stratum of vhat (quantile strata of the fitting tracks' predictions, STRATA_Q). G_k is the nonparametric
maximum-likelihood mixing distribution (EM) of validation counts y ~ Poisson(mu_hat * r), mu_hat the counts implied by
vhat at the validation track's known depth. The Poisson kernel removes read-sampling noise, so G_k is uncertainty about
the core itself. Sufficient statistics (counts of identical (quantized log mu_hat, y) pairs) make the fit cheap.

Two scales: single 25 bp bins (`suff_stats` on overlap counts) and 200 bp blocks of read starts (`block_stats`), the
latter for units computed from MACS2's pileup, which averages the core over the fragment window.
"""
import numpy as np
from scipy.special import gammaln, pdtr

from . import formula as F

RATIO_GRID = np.concatenate([[0.0], np.geomspace(1.0 / 64, 64.0, 29)])
STRATA_Q = np.array([0, .05, .10, .15, .20, .25, .30, .35, .40, .45, .50, .55, .60, .65, .70, .75, .80, .85, .90,
                     .93, .95, .97, .98, .99, .993, .995, .997, .998, .999, .9995, 1.0])
V_FLOOR = 0.05
QSTEP = 0.01


def _lv(v, qstep=QSTEP):
    return np.round(np.log(np.maximum(np.asarray(v, np.float64), V_FLOOR)) / qstep).astype(np.int64)


def _compress(lv, y, lc, w=None, qstep=QSTEP):
    """Merge entries with identical (lv, y, quantized lc)."""
    lcq = np.round(np.asarray(lc, np.float64) / qstep).astype(np.int64)
    y = np.asarray(y, np.int64)
    w = np.ones(len(y), np.float64) if w is None else np.asarray(w, np.float64)
    if len(y) == 0:
        return dict(lv=lv.astype(np.int64), y=y, lc=lcq * qstep, n=w)
    key = np.stack([np.asarray(lv, np.int64), y, lcq], 1)
    u, inv = np.unique(key, axis=0, return_inverse=True)
    n = np.bincount(inv.ravel(), weights=w, minlength=len(u))
    return dict(lv=u[:, 0], y=u[:, 1], lc=u[:, 2] * qstep, n=n)


LSTEP = 0.05                     # quantization step of log(ell) in the sufficient statistics


def local_ratio(counts, L, depth, d=200.0, control=True):
    """ell per bin (full chromosome): MACS2's local background over its genome background, i.e. the factor by which
    ENCODE's fold enrichment (pileup / local lambda) understates the read density relative to a flat spread. From a
    control's 25 bp overlap counts at the control's depth: max(1, max over windows w of d, 1 kb and 10 kb of the
    control's read starts in w times G / (w depth)); with control=False from the treatment's own counts and the 10 kb
    window only (MACS2 without a control, as ENCODE's ATAC-seq). Depth-free: only the profile's shape matters."""
    c5 = np.asarray(counts, np.float64) / F.kappa(L)
    ws = (float(d), 1000.0, 10000.0) if control else (10000.0,)
    ell = np.ones(len(c5))
    for w in ws:
        nbw = max(1, round(w / 25.0))
        ell = np.maximum(ell, F.box(c5, nbw) * F.G_HS / (nbw * 25.0 * float(depth)))
    return ell


def suff_stats(y, vhat, c, qstep=QSTEP, ell=None, lstep=LSTEP):
    """Sufficient statistics of one track at 25 bp: y integer overlap counts, vhat predicted core, c counts_per_core of
    the track, optionally ell per bin (local_ratio; the kernel's mean is then c ell vhat r). Returns dict(lv, y, lc, n):
    quantized log core (strata), count, log of the per-unit-core factor c ell, multiplicity."""
    y = np.asarray(y)
    lv = _lv(vhat, qstep)
    yi = np.asarray(np.round(y), np.int64)
    lo = lv.min() if len(lv) else 0
    ymax = int(yi.max()) + 1 if len(yi) else 1
    if ell is None:
        # one c per track: compress on (lv, y) with an integer key
        key = (lv - lo) * ymax + yi
        u, n = np.unique(key, return_counts=True)
        return dict(lv=u // ymax + lo, y=u % ymax, lc=np.full(len(u), np.round(np.log(c) / qstep) * qstep), n=n.astype(np.float64))
    le = np.round(np.log(np.maximum(np.asarray(ell, np.float64), 1e-12)) / lstep).astype(np.int64)
    le0 = le.min(); nle = int(le.max() - le0) + 1
    key = ((lv - lo) * ymax + yi) * nle + (le - le0)
    u, n = np.unique(key, return_counts=True)
    lei = u % nle + le0; rest = u // nle
    return dict(lv=rest // ymax + lo, y=rest % ymax, lc=np.log(c) + lei * lstep, n=n.astype(np.float64))


def block_stats(y, vhat, valid, L, T, nb=8, qstep=QSTEP, ell=None):
    """Sufficient statistics of one track on non-overlapping blocks of nb bins (200 bp for nb = 8), full-chromosome
    arrays: blocks with all nb bins valid; Y = round(sum of overlap counts / kappa) (read starts), block core = mean
    vhat (the stratum); factor per unit core nb * 25 * T / G_HS, times the block's vhat-weighted mean ell when ell (per
    bin) is given. Returns the same dict as suff_stats."""
    y = np.asarray(y, np.float64); vhat = np.maximum(np.asarray(vhat, np.float64), 0.0); valid = np.asarray(valid, bool)
    nbk = len(y) // nb
    yb = y[:nbk * nb].reshape(nbk, nb).sum(1)
    vb = vhat[:nbk * nb].reshape(nbk, nb).mean(1)
    ok = valid[:nbk * nb].reshape(nbk, nb).all(1)
    Yb = np.round(yb[ok] / F.kappa(L)).astype(np.int64)
    cb = nb * 25.0 * float(T) / F.G_HS
    if ell is None:
        return suff_stats(Yb, vb[ok], cb, qstep)
    e = np.asarray(ell, np.float64)[:nbk * nb].reshape(nbk, nb)
    eb = np.where(vb > 0, (e * vhat[:nbk * nb].reshape(nbk, nb)).mean(1) / np.where(vb > 0, vb, 1.0), e.mean(1))
    return suff_stats(Yb, vb[ok], cb, qstep, ell=eb[ok])


def block_core(vhat, nb=8):
    """Centred moving mean of the predicted core over nb bins (the window-level prediction used to pick a bin's
    stratum under a block fit)."""
    return F.box(np.maximum(np.asarray(vhat, np.float64), 0.0), nb) / nb


def merge_stats(stats_list, qstep=QSTEP):
    """Pool several tracks' statistics (compressing identical entries)."""
    stats_list = [s for s in stats_list if s is not None and len(s["y"])]
    if not stats_list:
        return dict(lv=np.zeros(0, np.int64), y=np.zeros(0, np.int64), lc=np.zeros(0), n=np.zeros(0))
    cat = {k: np.concatenate([s[k] for s in stats_list]) for k in ("lv", "y", "lc", "n")}
    return _compress(cat["lv"], cat["y"], cat["lc"], cat["n"], qstep)


def strata_edges(lv, n, q=STRATA_Q, qstep=QSTEP):
    """Edges (in log core) at the weighted quantiles q of the pooled statistics; duplicates removed, so a heavily tied
    prediction (for example at the floor) gives fewer strata. The outer edges are -inf and +inf."""
    lv = np.asarray(lv); n = np.asarray(n, np.float64)
    o = np.argsort(lv, kind="stable")
    x = lv[o] * qstep; cw = np.cumsum(n[o]); cw /= cw[-1]
    inner = np.array([x[min(np.searchsorted(cw, qq), len(x) - 1)] for qq in q[1:-1]])
    inner = np.unique(inner) + 0.5 * qstep            # half-step offset: quantized values never sit on an edge
    return np.concatenate([[-np.inf], inner, [np.inf]])


def assign(vhat, edges):
    """Stratum of each bin from its predicted core (floored at V_FLOOR), given edges in log core."""
    x = np.log(np.maximum(np.asarray(vhat, np.float64), V_FLOOR))
    return np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(edges) - 2)


def _assign_lv(lv, edges, qstep=QSTEP):
    return np.clip(np.searchsorted(edges, np.asarray(lv) * qstep, side="right") - 1, 0, len(edges) - 2)


def em_fit(y, logmu, w, grid=RATIO_GRID, max_iter=3000, tol=1e-9, pi0=None):
    """Nonparametric maximum-likelihood mixing weights pi on `grid` for y_i ~ sum_j pi_j Poisson(exp(logmu_i) grid_j),
    entries weighted by multiplicities w (EM). Returns (pi, info) with the log-likelihood (summed, weighted), the number
    of iterations and whether max |change of pi| fell below tol."""
    y = np.asarray(y, np.float64); logmu = np.asarray(logmu, np.float64); w = np.asarray(w, np.float64)
    J = len(grid)
    pos = grid > 0
    L = np.full((len(y), J), -np.inf)
    lr = np.log(grid[pos])
    lm = logmu[:, None] + lr[None, :]
    L[:, pos] = y[:, None] * lm - np.exp(lm) - gammaln(y + 1)[:, None]
    if (~pos).any():
        L[:, ~pos] = np.where(y == 0, 0.0, -np.inf)[:, None]
    Lmax = L.max(1)
    K = np.exp(L - Lmax[:, None])
    pi = np.full(J, 1.0 / J) if pi0 is None else np.asarray(pi0, np.float64) / np.sum(pi0)
    W = w.sum()
    conv = False
    it = 0
    for it in range(1, max_iter + 1):
        den = K @ pi
        new = pi * (K.T @ (w / np.maximum(den, 1e-300))) / W
        new /= new.sum()
        dmax = np.abs(new - pi).max()
        pi = new
        if dmax < tol:
            conv = True
            break
    ll = float((w * (np.log(np.maximum(K @ pi, 1e-300)) + Lmax)).sum())
    return pi, dict(loglik=ll, iterations=it, converged=conv, n=float(W), n_entries=len(y))


def fit_strata(stats, edges, grid=RATIO_GRID, min_n=200.0, **kw):
    """One EM per stratum on pooled statistics. Strata with less than min_n bins borrow the nearest fitted stratum's
    weights. Returns (G (n_strata, n_grid), info list)."""
    S = len(edges) - 1
    k = _assign_lv(stats["lv"], edges)
    G = np.full((S, len(grid)), np.nan)
    info = []
    for s in range(S):
        sel = k == s
        nsum = float(stats["n"][sel].sum())
        if nsum < min_n:
            info.append(dict(stratum=s, n=nsum, fitted=False)); continue
        logmu = stats["lv"][sel] * QSTEP + stats["lc"][sel]
        pi, inf = em_fit(stats["y"][sel], logmu, stats["n"][sel], grid, **kw)
        G[s] = pi
        inf.update(stratum=s, fitted=True, mean_r=float((pi * grid).sum()))
        info.append(inf)
    ok = np.flatnonzero(~np.isnan(G[:, 0]))
    if len(ok) == 0:
        raise ValueError("no stratum had enough bins")
    for s in range(S):
        if np.isnan(G[s, 0]):
            G[s] = G[ok[np.argmin(np.abs(ok - s))]]
    return G, info


def mix_mean(G, grid=RATIO_GRID):
    """E[r] per stratum."""
    return np.asarray(G) @ grid


def mix_table(tb, G, grid=RATIO_GRID):
    """Per-stratum mixed tables M_k(ER, lam) = sum_j G_kj tab(r_j ER, lam) on the table's own grid. Returns a list of
    tables (dicts with mg, lg, tab), one per stratum."""
    mg, lg = tb["mg"], tb["lg"]
    EE, LL = np.meshgrid(mg, lg, indexing="ij")
    Tj = np.stack([F.table_eval(tb, r * EE.ravel(), LL.ravel()) for r in grid])     # (J, nm * nl)
    M = np.asarray(G) @ Tj
    return [dict(mg=mg, lg=lg, tab=M[s].reshape(len(mg), len(lg))) for s in range(len(G))]


def render_mixture(v, strata, G, kind, T, L, d, C=None, lam=None, sc=None, tb=None, grid=RATIO_GRID, trunc="s10"):
    """Arm (d): per bin, the mean over r ~ G_k (k = strata[i]) of the rendered value at core r * max(v, V_FLOOR), in the
    unit of `kind` ("pval" or "fe"), at depth T (flat background unless a per-bin `lam` with its `sc` is given). The
    ratio is shared by the whole pileup window."""
    vf = np.maximum(np.asarray(v, np.float64), V_FLOOR)
    if lam is None:
        lam_, sc_ = F.flat_lambda(T, d, C)
    else:
        lam_, sc_ = np.asarray(lam, np.float64), sc
    ER = F.er_of_core(vf, lam_, L, d, sc_)
    if tb is None:
        lam_, sc_, tb = F.setup(float(ER.max()), kind, T, L, d, C, lam, sc, er_mult=float(grid.max()), trunc=trunc)
    tabs = mix_table(tb, G, grid)
    out = np.empty(len(vf))
    lam_b = np.broadcast_to(np.asarray(lam_, np.float64), vf.shape)
    for s in np.unique(strata):
        i = strata == s
        out[i] = F.table_eval(tabs[s], ER[i], lam_b[i])
    return out


def _gh(n_nodes):
    z, w = np.polynomial.hermite_e.hermegauss(n_nodes)
    return z, w / w.sum()


def render_gauss(m, s, kind, T, L, d, C=None, lam=None, sc=None, tb=None, n_nodes=16):
    """Arm (e): core = max(sinh(m + s z), 0), z ~ N(0, 1) (the network's Gaussian in asinh space, m = asinh(signal_mu),
    s = signal_sigma / cosh(m)); the mean of the rendered value over z (Gauss-Hermite)."""
    m = np.asarray(m, np.float64); s = np.maximum(np.asarray(s, np.float64), 0.0)
    z, wz = _gh(n_nodes)
    if lam is None:
        lam_, sc_ = F.flat_lambda(T, d, C)
    else:
        lam_, sc_ = np.asarray(lam, np.float64), sc
    vmax = float(np.sinh(np.minimum(m + s * z[-1], 30.0)).max())
    if tb is None:
        lam_, sc_, tb = F.setup(float(F.er_of_core(max(vmax, 0.0), np.max(lam_), L, d, sc_)), kind, T, L, d, C, lam, sc)
    out = np.zeros(len(m))
    for zq, wq in zip(z, wz):
        vq = np.maximum(np.sinh(np.minimum(m + s * zq, 30.0)), 0.0)
        out += wq * F.table_eval(tb, F.er_of_core(vq, lam_, L, d, sc_), lam_)
    return out


def counts_mixture_mean(v, strata, G, c, grid=RATIO_GRID):
    """Mean count per bin under the mixture: c max(v, V_FLOOR) E[r | stratum]."""
    return c * np.maximum(np.asarray(v, np.float64), V_FLOOR) * mix_mean(G, grid)[strata]


def _pois_logpmf(y, mu):
    mu = np.maximum(mu, 1e-300)
    return y * np.log(mu) - mu - gammaln(y + 1)


def mix_loglik(y, v, strata, G, c, grid=RATIO_GRID, chunk=500000):
    """Per-bin log P(y) under sum_j G_kj Poisson(c max(v, V_FLOOR) r_j)."""
    y = np.asarray(y, np.float64); base = c * np.maximum(np.asarray(v, np.float64), V_FLOOR)
    lG = np.log(np.maximum(np.asarray(G), 1e-300))
    out = np.empty(len(y))
    pos = grid > 0
    for a in range(0, len(y), chunk):
        sl = slice(a, a + chunk)
        yy, bb, kk = y[sl], base[sl], strata[sl]
        Lm = np.full((len(yy), len(grid)), -np.inf)
        Lm[:, pos] = _pois_logpmf(yy[:, None], bb[:, None] * grid[None, pos])
        if (~pos).any():
            Lm[:, ~pos] = np.where(yy == 0, 0.0, -np.inf)[:, None]
        Lm += lG[kk]
        mx = Lm.max(1)
        out[sl] = mx + np.log(np.exp(Lm - mx[:, None]).sum(1))
    return out


def _mix_cdf(k, base, Gk, grid):
    """P(Y <= k) under the mixture, per bin (k may be -1)."""
    out = np.zeros(len(k))
    ok = k >= 0
    for j, r in enumerate(grid):
        if r == 0:
            out[ok] += Gk[ok, j]
        else:
            out[ok] += Gk[ok, j] * pdtr(k[ok], base[ok] * r)
    return out


def mix_pit(y, v, strata, G, c, rng, grid=RATIO_GRID):
    """Randomized PIT per bin under the Poisson mixture: F(y - 1) + U (F(y) - F(y - 1))."""
    y = np.asarray(y, np.float64); base = c * np.maximum(np.asarray(v, np.float64), V_FLOOR)
    Gk = np.asarray(G)[strata]
    lo = _mix_cdf(y - 1, base, Gk, grid); hi = _mix_cdf(y, base, Gk, grid)
    return lo + rng.random(len(y)) * (hi - lo)


def gauss_counts(y, m, s, c, rng=None, n_nodes=16):
    """Arm (e) in the counts unit: core = max(sinh(m + s z), V_FLOOR), z ~ N(0, 1); returns dict(mean, loglik, pit)
    (pit only with an rng) of the Poisson mixture over the Gauss-Hermite nodes."""
    y = np.asarray(y, np.float64); m = np.asarray(m, np.float64); s = np.maximum(np.asarray(s, np.float64), 0.0)
    z, wz = _gh(n_nodes)
    mus = [c * np.maximum(np.sinh(np.minimum(m + s * zq, 30.0)), V_FLOOR) for zq in z]
    mean = sum(wq * mq for wq, mq in zip(wz, mus))
    Lm = np.stack([np.log(wq) + _pois_logpmf(y, mq) for wq, mq in zip(wz, mus)], 1)
    mx = Lm.max(1)
    ll = mx + np.log(np.exp(Lm - mx[:, None]).sum(1))
    out = dict(mean=mean, loglik=ll)
    if rng is not None:
        lo = sum(wq * np.where(y >= 1, pdtr(np.maximum(y - 1, 0), mq), 0.0) for wq, mq in zip(wz, mus))
        hi = sum(wq * pdtr(y, mq) for wq, mq in zip(wz, mus))
        out["pit"] = lo + rng.random(len(y)) * (hi - lo)
    return out
