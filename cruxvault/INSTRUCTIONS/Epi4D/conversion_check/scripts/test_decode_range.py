"""Checks of the range decoder (recipe.decode_range) on simulated coverage.
1. With Lmin == Lmax it gives the same leftmost positions and counts as the current decoder, on a single-span
   read set with 1.5% odd spans (the set of test_recipe.py) and on a mixed-span set.
2. On reads of span 100 (read 1) and 102 (read 2), at the depth of a CTCF peak and of the background, it
   recovers the reads; the current decoder with the fitted span loses reads where the depth is high.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import recipe as R


def cov(st, en, G):
    D = np.zeros(G + 1, np.int64); np.add.at(D, st, 1); np.add.at(D, en, -1)
    return np.cumsum(D)[:G].astype(np.int32)


rng = np.random.default_rng(0); G = 2_000_000
st = rng.integers(0, G - 300, 200_000); en = st + 50; en[:3000] += rng.choice([-2, -1, 1, 2], 3000)
D = cov(st, en, G)
n0, s0 = R.decode(D, 50); n1, s1 = R.decode_range(D, 50, 50)
print("single span: identical n", bool((n0 == n1).all()), "corrected", s0["cancelled"], s1["cancelled"],
      "rebuilt", s0["share_bases_rebuilt_equal"], s1["share_bases_rebuilt_equal"])
st = rng.integers(0, G - 300, 200_000); en = st + rng.choice([100, 102], st.size)
D = cov(st, en, G)
n0, s0 = R.decode(D, 102); n1, s1 = R.decode_range(D, 102, 102)
print("mixed set, Lmin == Lmax == 102: identical n", bool((n0 == n1).all()))
for reads, label in ((40_000, "background depth (2 per kb)"), (2_000_000, "peak depth (1 per base)")):
    G2 = 2_000_000
    st = rng.integers(0, G2 - 300, reads); en = st + rng.choice([100, 102], reads)
    D = cov(st, en, G2); tl = np.bincount(st, minlength=G2)
    for name, (n, s) in (("current, L 102", R.decode(D, 102)), ("current, L 100", R.decode(D, 100)),
                         ("range 100-102", R.decode_range(D, 100, 102))):
        e = n.astype(np.int64) - tl
        # count error per read, and the position error after 25 bp binning
        b = np.abs(np.add.reduceat(e, np.arange(0, G2, 25))).sum()
        print(f"{label:28s} {name:16s} reads {n.sum() / reads:.4f} x truth; |error| per read {np.abs(e).sum() / reads:.3f};"
              f" |error| per read after 25 bp bins {b / reads:.4f}")
lo, hi, sp = R.span_range(D, 101)
print("span_range on the peak-depth set (L0 = 101):", lo, hi, {k: round(v, 2) for k, v in sp.items()})
