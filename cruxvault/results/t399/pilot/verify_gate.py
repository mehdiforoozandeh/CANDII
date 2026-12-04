"""Second method for gate (a): recompute the 25 bp Pearson r of two bigwigs another way.

usage: python verify_gate.py <ours.bigwig> <theirs.bigwig>

`compare_bw.py` integrates the interval list. This script instead reads per-base values
(`pyBigWig.values`, NaN = uncovered = 0), reshapes them to 25 bp bins, takes the mean, and
accumulates Pearson's sums chromosome by chromosome in float64 (no concatenation, no
np.corrcoef). It prints r, and the same r restricted to chr1.
"""
import math
import sys

import numpy as np
import pyBigWig

MAIN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def binned(bw, c, n):
    out = np.zeros(n)
    step = 4_000_000  # bases per block, a multiple of 25
    for a in range(0, n * 25, step):
        b = min(n * 25, a + step)
        v = np.array(bw.values(c, a, b), dtype=np.float64)
        v[np.isnan(v)] = 0.0
        out[a // 25: b // 25] = v.reshape(-1, 25).mean(axis=1)
    return out


def main(ours, theirs):
    A, B = pyBigWig.open(ours), pyBigWig.open(theirs)
    ca, cb = A.chroms(), B.chroms()
    S = dict(n=0.0, x=0.0, y=0.0, xx=0.0, yy=0.0, xy=0.0)
    r1 = None
    for c in [c for c in MAIN if c in ca and c in cb]:
        n = min(ca[c], cb[c]) // 25
        x, y = binned(A, c, n), binned(B, c, n)
        if c == "chr1":
            r1 = float(np.sum((x - x.mean()) * (y - y.mean())) /
                       math.sqrt(np.sum((x - x.mean()) ** 2) * np.sum((y - y.mean()) ** 2)))
        S["n"] += n
        S["x"] += x.sum()
        S["y"] += y.sum()
        S["xx"] += (x * x).sum()
        S["yy"] += (y * y).sum()
        S["xy"] += (x * y).sum()
    n = S["n"]
    cov = S["xy"] - S["x"] * S["y"] / n
    r = cov / math.sqrt((S["xx"] - S["x"] ** 2 / n) * (S["yy"] - S["y"] ** 2 / n))
    print(f"pearson={r:.6f} chr1_pearson={r1:.6f} n_bins={int(n)}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
