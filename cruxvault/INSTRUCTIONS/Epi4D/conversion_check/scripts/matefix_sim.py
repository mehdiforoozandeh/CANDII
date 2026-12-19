"""Mate fix, design check on simulated paired-end reads (MATEFIX.md section 3).

usage: matefix_sim.py [G] [seed]
Simulates fragments (lognormal length, median 200 bp) on G bases with peaks, both mates of span L = 76, the reference
pileup (both mates extended by d from their 5' end), the unstranded coverage, the decoder, then each strand rule.
Prints the strand accuracy, the odd and zero shares of 1,000-bin windows, and nMSE against the reference.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_pair as B  # noqa: E402
import recipe as R  # noqa: E402

G = int(sys.argv[1]) if len(sys.argv) > 1 else 5_000_000
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
L, d = 76, 200
dens = np.full(G, 1.0)
for c in rng.integers(0, G, 400):
    dens[c:c + int(rng.integers(300, 3000))] += rng.exponential(30)
dens /= dens.sum()
nf = int(G / 25 * 0.3)
left = rng.choice(G, nf, p=dens)
f = np.clip(np.rint(rng.lognormal(np.log(200), 0.3, nf)), L, 800).astype(np.int64)
ok = left + f < G
left, f = left[ok], f[ok]
st = np.r_[left, left + f - L]; en = st + L; rv = np.r_[np.zeros(left.size, bool), np.ones(left.size, bool)]
ref = B.ref_bins(st, en, rv, G, "chip", d).astype(np.float64)
D = B.coverage(st, en, G).astype(np.int32)
n, s = R.decode(D, L)
tp = np.bincount(st[~rv], minlength=G)[:G]; tm = np.bincount(st[rv], minlength=G)[:G]
print(f"fragments {left.size}, reads {st.size}, decoded {s['reads']}, corrected {s['share_corrected']:.4f}")


def shares(x):
    W = 1000; nw = x.size // W; X = np.rint(x[:nw * W]).astype(np.int64).reshape(nw, W)
    nz = X != 0
    return float((((X % 2) == 1) & nz).sum() / nz.sum()), float((X == 0).mean())


def acc_of(plus):
    minus = n - plus
    return float((np.minimum(plus, tp) + np.minimum(minus, tm)).sum() / n.sum())


def nmse(e):
    m = ref > np.quantile(ref, 0.95)
    return float(((e[m] - ref[m]) ** 2).sum() / ((ref[m] - ref[m].mean()) ** 2).sum())


o, z = shares(ref)
print(f"{'ref':28s} odd {o:.3f} zero {z:.3f}")
pos = np.flatnonzero(n)
p = R.local_plus_share(n, pos, L, d, prior=1.0)
k = np.random.default_rng(19).binomial(n[pos], p)
pl = np.zeros(G, np.int64); pl[pos] = k
x = R.extend_bins(n, L, d, "chip", "localp1", seed=19)
print(f"{'localp1':28s} odd {shares(x)[0]:.3f} zero {shares(x)[1]:.3f} acc {acc_of(pl):.3f} nmse {nmse(x):.4f}")
for rule in ("fifo", "fifog", "fifos1", "fifos2", "fifos4"):
    for lo_f, hi_f in ((0.5, 2.0), (0.5, 1.5), (0.75, 1.5), (0.4, 3.0)):
        st_ = {}
        gate, k = (1, 1) if rule[4:] == "g" else ((2, int(rule[5:])) if rule[4:] else (0, 1))
        x = R.extend_bins_pe(n, L, d, seed=19, rule=rule[:4], lo_f=lo_f, hi_f=hi_f, gate=gate, sparse_k=k, stats=st_)
        pl = np.zeros(G, np.int64); pl[st_["_pos"]] = st_["_plus"].astype(np.int64)
        o, z = shares(x)
        print(f"{rule} {lo_f}-{hi_f}d{'':16s} odd {o:.3f} zero {z:.3f} paired {st_['paired_reads'] / st_['reads']:.3f} "
              f"acc {acc_of(pl):.3f} nmse {nmse(x):.4f}")
