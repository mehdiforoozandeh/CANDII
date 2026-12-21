"""Stage 1: per-experiment statistics of every base view (marginals, autocorrelation, peak
widths, pseudoreplicate noise ceiling). Writes out/marg.json (one record per base row)."""
from __future__ import annotations

import sys
from multiprocessing import Pool

import numpy as np
from scipy import stats

from . import common as C

LAGS = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 400, 800, 1600, 4000]
NLAGS = list(range(0, 41))
POOLS = [1, 8, 40, 200, 400]


def lagdot(a, b, k):
    if k == 0:
        return float(np.dot(a, b))
    return 0.5 * float(np.dot(a[:-k], b[k:]) + np.dot(a[k:], b[:-k]))


def runs(mask):
    d = np.diff(np.concatenate(([0], mask.view(np.int8), [0])))
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1)


def one(i):
    v = C.valid()
    M = C.meta()
    c = np.asarray(C.mat("base")[i])
    cv = c[v].astype(np.float64)
    mean, var = cv.mean(), cv.var()
    out = {"row": i, "mean": mean, "var": var, "zero": float((cv == 0).mean()), "n": int(cv.size)}
    qs = np.quantile(cv, [0.5, 0.9, 0.99, 0.999, 0.9999])
    out.update(q50=qs[0], q90=qs[1], q99=qs[2], q999=qs[3], q9999=qs[4], max=float(cv.max()))
    srt = np.sort(cv)
    k1 = max(int(0.01 * srt.size), 1)
    out["top1_share"] = float(srt[-k1:].sum() / srt.sum())
    out["top10_share"] = float(srt[-10 * k1:].sum() / srt.sum())
    k = max(int(0.001 * srt.size), 10)
    tail = srt[-k:]
    out["hill_alpha"] = float(1.0 / max(np.mean(np.log(tail / tail[0])), 1e-9))
    r = mean * mean / max(var - mean, 1e-12)
    out["nb_size_mom"] = float(r)
    out["zero_poisson"] = float(np.exp(-mean))
    out["zero_nb"] = float((r / (r + mean)) ** r) if var > mean else float(np.exp(-mean))
    for kk in POOLS:
        s, ok = C.pool(c, v, kk)
        s = s[ok]
        m2, v2 = s.mean(), s.var()
        out[f"vmr_{kk}"] = float(v2 / max(m2, 1e-12))
        out[f"zero_{kk}"] = float((s == 0).mean())
        out[f"cv2_{kk}"] = float((v2 - m2) / max(m2 * m2, 1e-12))  # extra-Poisson CV^2 = 1/size
    # transformed signal and its autocorrelation (invalid bins set to the valid mean)
    t = C.tr(c, mean)
    tm = float(t[v].mean())
    tc = np.where(v, t - tm, 0).astype(np.float32)
    d0 = lagdot(tc, tc, 0)
    out["t_var"] = d0 / v.sum()
    out["acf"] = [lagdot(tc, tc, k) / d0 for k in LAGS]
    # pseudoreplicate halves: noise-free autocorrelation, noise autocorrelation, ceilings
    try:
        p1 = np.asarray(C.mat("pr1")[i])
        p2 = np.asarray(C.mat("pr2")[i])
        m1, m2 = p1[v].mean(), p2[v].mean()
        ok = m1 > 0 and m2 > 0
    except Exception:
        ok = False
    if ok:
        out["half_sum_matches"] = float(np.mean((p1.astype(np.int64) + p2)[v] == c[v]))
        t1, t2 = C.tr(p1, m1), C.tr(p2, m2)
        a = np.where(v, t1 - t1[v].mean(), 0).astype(np.float32)
        b = np.where(v, t2 - t2[v].mean(), 0).astype(np.float32)
        x0 = lagdot(a, b, 0)
        out["acf_signal"] = [lagdot(a, b, k) / x0 for k in LAGS]
        out["pr_pearson"] = x0 / np.sqrt(lagdot(a, a, 0) * lagdot(b, b, 0))
        dd = (a - b)
        out["noise_acf_t"] = [lagdot(dd, dd, k) / lagdot(dd, dd, 0) for k in NLAGS]
        dc = np.where(v, p1.astype(np.float32) - p2.astype(np.float32) * (m1 / m2), 0)
        out["noise_acf_count"] = [lagdot(dc, dc, k) / lagdot(dc, dc, 0) for k in NLAGS]
        d2 = (t1[v] - t2[v]) ** 2
        out["pr_mse_half"] = float(d2.mean())
        top = cv >= qs[2]
        out["pr_mse_half_top1"] = float(d2[top].mean())
        sub = np.flatnonzero(v)[::8]
        out["pr_spearman"] = float(stats.spearmanr(t1[sub], t2[sub])[0])
        rho = out["pr_pearson"]
        out["ceil_pearson"] = float(np.sqrt(max(2 * rho / (1 + rho), 0)))
        out["floor_mse"] = out["pr_mse_half"] / 4
        out["floor_mse_top1"] = out["pr_mse_half_top1"] / 4
        for kk in (8, 40, 400):
            s1, o1 = C.pool(p1, v, kk)
            s2, _ = C.pool(p2, v, kk)
            out[f"pr_pearson_{kk}"] = C.pearson(np.arcsinh(s1[o1] / s1[o1].mean()),
                                                np.arcsinh(s2[o1] / s2[o1].mean()))
    # enriched runs ("peaks"): Poisson tail 1e-5 against the uniform rate, gaps up to 4 bins closed
    thr = max(float(stats.poisson.isf(1e-5, mean)), 3.0)
    m = (c >= thr) & v
    s0, e0 = runs(~m)
    for a_, b_ in zip(s0, e0):
        if b_ - a_ <= 4 and a_ > 0 and b_ < m.size:
            m[a_:b_] = True
    s1, e1 = runs(m)
    w = (e1 - s1).astype(np.float64)
    if w.size:
        cs = np.concatenate(([0], np.cumsum(c, dtype=np.float64)))
        mass = cs[e1] - cs[s1]
        o = np.argsort(w)
        cm = np.cumsum(mass[o]) / mass.sum()
        out.update(peak_thr=thr, n_peaks=int(w.size), peak_cov=float(w.sum() / v.sum()),
                   peak_reads=float(mass.sum() / cv.sum()), peak_w_median=float(np.median(w)),
                   peak_w_p90=float(np.quantile(w, 0.9)), peak_w_mean=float(w.mean()),
                   peak_w_massmedian=float(w[o][np.searchsorted(cm, 0.5)]),
                   peak_w_hist=np.histogram(w, bins=[1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1e9])[0].tolist())
    return out


def main():
    idx = C.index("base")
    with Pool(max(C.NCPU - 1, 1)) as p:
        res = p.map(one, range(len(idx)), chunksize=2)
    for r, row in zip(res, idx):
        r.update({k: row[k] for k in row if k not in ("row",)})
    C.dump("marg.json", {"lags": LAGS, "noise_lags": NLAGS, "pools": POOLS, "rows": res})
    return 0


if __name__ == "__main__":
    sys.exit(main())
