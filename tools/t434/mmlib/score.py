# (Written by Claude for Max 2026-11-30)
"""Scores in the three units, the proper score, isotonic calibration and the bootstrap (sprint 24, line calib).

R² = 1 - SSE / SS of the truth about its own mean, per track (the project's convention; can be below 0).
Poisson deviance per bin at 25 bp: 2 (y log(y / mu) - y + mu); its expectation under Poisson(mu) is the read-noise floor.
Deviance skill = (D_ref - D_arm) / (D_ref - D_floor).
Isotonic calibration: pool-adjacent-violators on binned means (fast on whole chromosomes; the binning is fixed by the
caller in the prediction's unit).
Bootstrap: resample clusters (biosamples) with replacement, the statistic being the mean over all tracks of the drawn
clusters; seeded from a hash of the comparison's label (sprint 23's lesson 14).
"""
import hashlib

import numpy as np
from scipy.special import gammaln, pdtr
from scipy.stats import poisson

# expected unit deviance of Y ~ Poisson(mu) against its own mean (sprint 10 cnt_lib.exp_dev), tabulated
_GRID = np.concatenate([[0.0], np.geomspace(1e-4, 3e4, 2400)])


def _udev(y, m):
    y = np.asarray(y, np.float64); m = np.maximum(np.asarray(m, np.float64), 1e-9)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(y > 0, y * np.log(np.where(y > 0, y, 1.0) / m), 0.0)
    return 2.0 * (t - (y - m))


def _edev_table():
    e = np.zeros(len(_GRID))
    for i, m in enumerate(_GRID):
        if m <= 0:
            continue
        kmax = int(m + 12 * np.sqrt(m) + 40)
        k = np.arange(kmax + 1)
        e[i] = (poisson.pmf(k, m) * _udev(k, m)).sum()
    return e


_EDEV = None


def r2(pred, truth):
    pred = np.asarray(pred, np.float64); truth = np.asarray(truth, np.float64)
    v = truth.var()
    return float(1.0 - np.mean((pred - truth) ** 2) / v) if v > 0 else float("nan")


def pois_dev(y, mu):
    """Per-bin Poisson unit deviance (mu floored at 1e-9)."""
    return _udev(y, mu)


def exp_pois_dev(mu):
    """E[pois_dev(Y, mu)], Y ~ Poisson(mu): the deviance a perfect rate still has from read sampling."""
    global _EDEV
    if _EDEV is None:
        _EDEV = _edev_table()
    return np.interp(np.maximum(np.asarray(mu, np.float64), 0.0), _GRID, _EDEV, right=1.0)


def dev_skill(D_ref, D_arm, D_floor):
    den = D_ref - D_floor
    return float((D_ref - D_arm) / den) if den > 0 else float("nan")


def pois_loglik(y, mu):
    y = np.asarray(y, np.float64); mu = np.maximum(np.asarray(mu, np.float64), 1e-300)
    return y * np.log(mu) - mu - gammaln(y + 1)


def pit_pois(y, mu, rng):
    y = np.asarray(y, np.float64); mu = np.maximum(np.asarray(mu, np.float64), 1e-300)
    lo = np.where(y >= 1, pdtr(np.maximum(y - 1, 0), mu), 0.0); hi = pdtr(y, mu)
    return lo + rng.random(len(y)) * (hi - lo)


def pit_hist(u, nbins=10):
    """Share of PIT values in each of nbins equal-width bins of [0, 1]."""
    h = np.histogram(np.clip(u, 0, 1 - 1e-12), bins=nbins, range=(0, 1))[0].astype(np.float64)
    return h / max(h.sum(), 1.0)


def binned_xy(x, y, edges):
    """Sufficient statistics for a monotone fit of y on x: per bin of x (edges; values outside are clipped into the
    first and last bins) the number of points, sum of x and sum of y."""
    x = np.asarray(x, np.float64); y = np.asarray(y, np.float64)
    i = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(edges) - 2)
    nb = len(edges) - 1
    return (np.bincount(i, minlength=nb).astype(np.float64), np.bincount(i, weights=x, minlength=nb),
            np.bincount(i, weights=y, minlength=nb))


def iso_fit(sum_w, sum_x, sum_y):
    """Non-decreasing least-squares fit of y on x from binned sums (PAVA). Returns (knots, values): knots the bins'
    mean x, values the fitted means (non-decreasing). The same solution minimizes Poisson deviance (any Bregman loss)."""
    w = np.asarray(sum_w, np.float64); ok = w > 0
    w, sx, sy = w[ok], np.asarray(sum_x, np.float64)[ok], np.asarray(sum_y, np.float64)[ok]
    xm, ym = sx / w, sy / w
    vals, wts, cnt = [], [], []
    for yi, wi in zip(ym, w):
        vals.append(yi); wts.append(wi); cnt.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            wt = wts[-2] + wts[-1]
            v = (vals[-2] * wts[-2] + vals[-1] * wts[-1]) / wt
            c = cnt[-2] + cnt[-1]
            vals.pop(); wts.pop(); cnt.pop()
            vals[-1], wts[-1], cnt[-1] = v, wt, c
    fit = np.repeat(vals, cnt)
    return xm, fit


def iso_apply(model, x):
    knots, values = model
    return np.interp(np.asarray(x, np.float64), knots, values)


def seed_from_label(label):
    return int(hashlib.sha256(str(label).encode()).hexdigest()[:8], 16)


def boot_ci(values, clusters, label, n=2000, alpha=0.05):
    """Mean over tracks of `values` and its (1 - alpha) bootstrap interval over clusters (resampled with replacement;
    the statistic is the mean over all tracks of the drawn clusters). NaN values are dropped."""
    values = np.asarray(values, np.float64); clusters = np.asarray(clusters)
    ok = np.isfinite(values)
    values, clusters = values[ok], clusters[ok]
    if len(values) == 0:
        return float("nan"), float("nan"), float("nan")
    u, inv = np.unique(clusters, return_inverse=True)
    s = np.bincount(inv, weights=values, minlength=len(u)); c = np.bincount(inv, minlength=len(u)).astype(np.float64)
    rng = np.random.default_rng(seed_from_label(label))
    draws = rng.integers(0, len(u), size=(n, len(u)))
    stat = s[draws].sum(1) / np.maximum(c[draws].sum(1), 1e-12)
    lo, hi = np.quantile(stat, [alpha / 2, 1 - alpha / 2])
    return float(values.mean()), float(lo), float(hi)
