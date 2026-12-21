"""Stage 2: biological replicate pairs (pairs.tsv rungs isogenic and anisogenic).
Agreement in the study transform, and the mean-variance law between replicates.
Writes out/reps.json."""
from __future__ import annotations

import sys
from multiprocessing import Pool

import numpy as np
from scipy import stats

from . import common as C

EDGES = np.array([1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 512, 1 << 20])
_IDX = None


def one(job):
    ia, ib, pair = job
    v = C.valid()
    R = C.mat("rep")
    a, b = np.asarray(R[ia])[v].astype(np.float64), np.asarray(R[ib])[v].astype(np.float64)
    sa, sb = a.mean(), b.mean()
    if sa <= 0 or sb <= 0:
        return None
    ta, tb = np.arcsinh(a / sa), np.arcsinh(b / sb)
    out = dict(pair, mean_a=sa, mean_b=sb, pearson=C.pearson(ta, tb),
               spearman=float(stats.spearmanr(ta[::8], tb[::8])[0]),
               mse=float(np.mean((ta - tb) ** 2)))
    top = b >= np.quantile(b, 0.99)
    out["mse_top1"] = float(np.mean((ta[top] - tb[top]) ** 2))
    for kk in (8, 40, 400):
        n = (a.size // kk) * kk
        pa, pb = a[:n].reshape(-1, kk).sum(1), b[:n].reshape(-1, kk).sum(1)
        out[f"pearson_{kk}"] = C.pearson(np.arcsinh(pa / pa.mean()), np.arcsinh(pb / pb.mean()))
    # overdispersion against a binomial split of the pair sum (exact under shared-rate Poisson)
    s = a + b
    p = sa / (sa + sb)
    d2 = (a - s * p) ** 2
    which = np.digitize(s, EDGES) - 1
    F, S, N = [], [], []
    for k in range(len(EDGES) - 1):
        m = which == k
        n = int(m.sum())
        N.append(n)
        if n < 200:
            F.append(None)
            S.append(None)
            continue
        S.append(float(s[m].mean()))
        F.append(float(d2[m].mean() / (s[m].mean() * p * (1 - p))))
    out.update(F=F, S=S, N=N, p=p)
    # the same at 1 kb (40 bins): does the excess grow with the window count?
    n = (a.size // 40) * 40
    pa, pb = a[:n].reshape(-1, 40).sum(1), b[:n].reshape(-1, 40).sum(1)
    s = pa + pb
    d2 = (pa - s * p) ** 2
    qs = np.quantile(s, np.linspace(0, 1, 13))
    F40, S40 = [], []
    for lo, hi in zip(qs[:-1], qs[1:]):
        m = (s >= lo) & (s <= hi) & (s > 0)
        if m.sum() < 200:
            continue
        S40.append(float(s[m].mean()))
        F40.append(float(d2[m].mean() / (s[m].mean() * p * (1 - p))))
    out.update(F40=F40, S40=S40)
    return out


def main():
    idx = C.index("rep")
    row = {r["measurement_id"]: i for i, r in enumerate(idx) if not r["error"]}
    jobs = []
    for q in C.read_tsv(C.TABLES / "pairs.tsv"):
        if q["rung"] in ("isogenic", "anisogenic") and q["split"] in C.ROLES \
                and q["a"] in row and q["b"] in row:
            ra = idx[row[q["a"]]]
            jobs.append((row[q["a"]], row[q["b"]],
                         {"pair_id": q["pair_id"], "a": q["a"], "b": q["b"], "rung": q["rung"],
                          "assay": q["assay"], "cell": q["cell"], "split": q["split"],
                          "assay_class": ra["assay_class"], "lab": ra["lab"],
                          "depth_a": ra["depth_reads"], "depth_b": idx[row[q["b"]]]["depth_reads"]}))
    with Pool(max(C.NCPU - 1, 1)) as p:
        res = [r for r in p.map(one, jobs, chunksize=2) if r]
    C.dump("reps.json", {"edges": EDGES.tolist(), "rows": res})
    return 0


if __name__ == "__main__":
    sys.exit(main())
