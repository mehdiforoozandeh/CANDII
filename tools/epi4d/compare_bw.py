"""Gate (a) numbers: compare two bigwigs at 25 bp (bin mean, uncovered bases = 0) on chr1-22,
chrX, chrY. Copied from the pilot (`cruxvault/results/t399/pilot/compare_bw.py`, the first
method, and `verify_gate.py`, the second method) with 2 changes: the Spearman sample uses the
pandas average rank instead of scipy (the cluster gate environment needs no scipy; the two are
equal), and both methods are importable functions.

    python -m epi4d.compare_bw <out.json> "<label>=<ours.bigwig>=<theirs.bigwig>" ...
    python -m epi4d.compare_bw --second-method <ours.bigwig> <theirs.bigwig>

First method (`compare`), per pair: Pearson on all bins (float64 sums); Spearman on a seeded
sample of 2,000,000 bins (average ranks); median and mean absolute difference over all bins; the
ratio of means; Pearson on the bins where either track is above 0; the lowest per-chromosome
Pearson. Bin mean: the exact integral of the bigwig step function over [25 i, 25 i + 25) divided
by 25, from the interval list, so a partly covered bin counts its uncovered bases as 0.

Second method (`pearson_by_values`): per-base values (NaN = uncovered = 0) reshaped to 25 bp
bins, Pearson sums accumulated chromosome by chromosome in float64.
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np

RES = 25
MAIN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def _open(path):
    import pyBigWig  # lazy: only the gate environment has it
    return pyBigWig.open(str(path))


def bin_means_from_intervals(ivs, n: int) -> np.ndarray:
    """Mean of a step function (list of (start, end, value), sorted, disjoint) over n 25 bp bins."""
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


def bin_means(bw, chrom, n):
    return bin_means_from_intervals(bw.intervals(chrom) or [], n)


def spearman(x: np.ndarray, y: np.ndarray) -> float:
    """Spearman correlation with average ranks (equal to scipy.stats.spearmanr)."""
    import pandas as pd
    rx = pd.Series(x).rank(method="average").to_numpy()
    ry = pd.Series(y).rank(method="average").to_numpy()
    return float(np.corrcoef(rx, ry)[0, 1])


def summarize(per_chrom_x: dict, per_chrom_y: dict) -> dict:
    """The first method's numbers from {chrom: bin means} of the two tracks (same lengths)."""
    per = {}
    xs, ys = [], []
    for c in per_chrom_x:
        x, y = per_chrom_x[c], per_chrom_y[c]
        per[c] = float(np.corrcoef(x, y)[0, 1]) if x.std() > 0 and y.std() > 0 else float("nan")
        xs.append(x.astype(np.float32))
        ys.append(y.astype(np.float32))
    x = np.concatenate(xs).astype(np.float64)
    y = np.concatenate(ys).astype(np.float64)
    n = x.size
    mx, my = x.mean(), y.mean()
    den = np.sqrt(((x - mx) ** 2).sum() * ((y - my) ** 2).sum())
    pear = float(((x - mx) * (y - my)).sum() / den) if den > 0 else float("nan")
    nz = (x > 0) | (y > 0)
    pear_nz = float(np.corrcoef(x[nz], y[nz])[0, 1]) if nz.sum() > 2 else float("nan")
    rng = np.random.default_rng(0)
    idx = rng.choice(n, size=min(n, 2_000_000), replace=False)
    d = np.abs(x - y)
    finite = {k: v for k, v in per.items() if v == v}
    return {"chroms": list(per_chrom_x), "n_bins": int(n),
            "pearson": pear, "spearman_2M_sample": spearman(x[idx], y[idx]),
            "median_abs_diff": float(np.median(d)), "mean_abs_diff": float(d.mean()),
            "mean_ours": float(mx), "mean_theirs": float(my),
            "ratio_of_means": float(mx / my) if my else float("nan"),
            "pearson_nonzero_bins": pear_nz, "n_nonzero_bins": int(nz.sum()),
            "min_chrom_pearson": float(min(finite.values())) if finite else float("nan"),
            "min_chrom": min(finite, key=finite.get) if finite else "",
            "per_chrom_pearson": per}


def compare(ours, theirs) -> dict:
    A, B = _open(ours), _open(theirs)
    ca, cb = A.chroms(), B.chroms()
    xs, ys = {}, {}
    for c in [c for c in MAIN if c in ca and c in cb]:
        n = min(ca[c], cb[c]) // RES
        xs[c], ys[c] = bin_means(A, c, n), bin_means(B, c, n)
    out = {"ours": str(ours), "theirs": str(theirs)}
    out.update(summarize(xs, ys))
    return out


def pearson_by_values(ours, theirs) -> dict:
    """Second method: r from per-base values, accumulated in float64 sums (no concatenation)."""
    A, B = _open(ours), _open(theirs)
    ca, cb = A.chroms(), B.chroms()

    def binned(bw, c, n):
        out = np.zeros(n)
        step = 4_000_000  # bases per block, a multiple of 25
        for a in range(0, n * RES, step):
            b = min(n * RES, a + step)
            v = np.array(bw.values(c, a, b), dtype=np.float64)
            v[np.isnan(v)] = 0.0
            out[a // RES: b // RES] = v.reshape(-1, RES).mean(axis=1)
        return out

    S = dict(n=0.0, x=0.0, y=0.0, xx=0.0, yy=0.0, xy=0.0)
    for c in [c for c in MAIN if c in ca and c in cb]:
        n = min(ca[c], cb[c]) // RES
        x, y = binned(A, c, n), binned(B, c, n)
        S["n"] += n
        S["x"] += x.sum()
        S["y"] += y.sum()
        S["xx"] += (x * x).sum()
        S["yy"] += (y * y).sum()
        S["xy"] += (x * y).sum()
    n = S["n"]
    cov = S["xy"] - S["x"] * S["y"] / n
    r = cov / math.sqrt((S["xx"] - S["x"] ** 2 / n) * (S["yy"] - S["y"] ** 2 / n))
    return {"pearson": float(r), "n_bins": int(n)}


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["--second-method"] and len(argv) == 3:
        res = pearson_by_values(argv[1], argv[2])
        print(f"pearson={res['pearson']:.6f} n_bins={res['n_bins']}")
        return 0
    if len(argv) < 2:
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    out, res = argv[0], {}
    for arg in argv[1:]:
        label, ours, theirs = arg.split("=")
        res[label] = compare(ours, theirs)
        print(label, {k: v for k, v in res[label].items() if k != "per_chrom_pearson"}, flush=True)
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
