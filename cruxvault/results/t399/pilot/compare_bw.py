"""Gate (a): compare two bigwigs at 25 bp (bin mean, uncovered bases = 0) on chr1-22, chrX, chrY.

usage: python compare_bw.py <out.json> "<label>=<ours.bigwig>=<theirs.bigwig>" ...

Per pair: Pearson on all bins (float64 sums); Spearman on a seeded sample of 2,000,000 bins
(scipy, average ranks); median and mean absolute difference over all bins; the ratio of means;
Pearson on the bins where either track is above 0; the lowest per-chromosome Pearson.
Bin mean: the exact integral of the bigwig step function over [25 i, 25 i + 25) divided by 25,
from the interval list (`intervals`), so a partly covered bin counts its uncovered bases as 0.
"""
import json
import sys

import numpy as np
import pyBigWig
from scipy.stats import spearmanr

RES = 25
MAIN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def bin_means(bw, chrom, n):
    ivs = bw.intervals(chrom) or []
    if not ivs:
        return np.zeros(n)
    a = np.asarray(ivs, dtype=np.float64)
    s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    fe = np.cumsum(v * (e - s))
    b = np.arange(n + 1, dtype=np.int64) * RES

    def F(x):
        k = np.searchsorted(e, x, side="right")
        base = np.where(k > 0, fe[np.maximum(k - 1, 0)], 0.0)
        kk = np.minimum(k, len(s) - 1)
        inside = (k < len(s)) & (s[kk] < x)
        return base + np.where(inside, v[kk] * (x - s[kk]), 0.0)

    return np.diff(F(b)) / RES


def compare(ours, theirs):
    A, B = pyBigWig.open(ours), pyBigWig.open(theirs)
    ca, cb = A.chroms(), B.chroms()
    chroms = [c for c in MAIN if c in ca and c in cb]
    xs, ys, per = [], [], {}
    for c in chroms:
        n = min(ca[c], cb[c]) // RES
        x, y = bin_means(A, c, n), bin_means(B, c, n)
        per[c] = float(np.corrcoef(x, y)[0, 1]) if x.std() > 0 and y.std() > 0 else float("nan")
        xs.append(x.astype(np.float32))
        ys.append(y.astype(np.float32))
    x = np.concatenate(xs).astype(np.float64)
    y = np.concatenate(ys).astype(np.float64)
    n = x.size
    mx, my = x.mean(), y.mean()
    pear = float(((x - mx) * (y - my)).sum() / np.sqrt(((x - mx) ** 2).sum() * ((y - my) ** 2).sum()))
    nz = (x > 0) | (y > 0)
    xn, yn = x[nz], y[nz]
    pear_nz = float(np.corrcoef(xn, yn)[0, 1]) if nz.sum() > 2 else float("nan")
    rng = np.random.default_rng(0)
    idx = rng.choice(n, size=min(n, 2_000_000), replace=False)
    spear = float(spearmanr(x[idx], y[idx]).correlation)
    d = np.abs(x - y)
    return {"ours": ours, "theirs": theirs, "chroms": chroms, "n_bins": int(n),
            "pearson": pear, "spearman_2M_sample": spear, "median_abs_diff": float(np.median(d)),
            "mean_abs_diff": float(d.mean()), "mean_ours": float(mx), "mean_theirs": float(my),
            "ratio_of_means": float(mx / my) if my else float("nan"),
            "pearson_nonzero_bins": pear_nz, "n_nonzero_bins": int(nz.sum()),
            "min_chrom_pearson": float(np.nanmin(list(per.values()))),
            "min_chrom": min(per, key=lambda k: per[k] if per[k] == per[k] else 9),
            "per_chrom_pearson": per}


def main():
    out = sys.argv[1]
    res = {}
    for arg in sys.argv[2:]:
        label, ours, theirs = arg.split("=")
        res[label] = compare(ours, theirs)
        print(label, {k: v for k, v in res[label].items() if k != "per_chrom_pearson"}, flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
