"""Shape diagnostic of the stored chr21 predictions: the coarse-loss run against the unchanged
model (seed 0). Self-contained (numpy, h5py). Usage: diag_shape.py <out.tsv> [arm val folder]
For each target and each stored track (v: the predicted depth-free signal; n: the size;
ctl_v: the control): agreement of the two runs at 25 bp and after 1 kb averaging, the share of
variance at scales below 1 kb, the lag-1 autocorrelation, the tail, and the variation of the
mean with the bin position inside the prediction stride (512 bins) and inside the coarse blocks."""
import sys

import h5py
import numpy as np

X = "/scratch/mforooz/t434/leads/coarse-loss"
BASE = "/scratch/mforooz/t434/cores/base_mm_nd_trainonly/seed0/val/{}.h5"
ARM = X + "/store_chr21/base_mm_nd_trainonly_coarse/seed0/val/{}.h5"
if len(sys.argv) > 2:          # another run's chr21 store folder (.../seed0/val)
    ARM = sys.argv[2].rstrip("/") + "/{}.h5"
TARGETS = {"C36M18": "H3K36me3", "C10M17": "H3K27me3", "C02M22": "H3K4me3", "C03M02": "DNase-seq"}


def pool(x, k):
    n = len(x) // k
    return x[:n * k].reshape(n, k).mean(1)


def phase_cv(x, k):
    n = len(x) // k
    m = x[:n * k].reshape(n, k).mean(0)
    return float(m.std() / m.mean()), int(m.argmax()), float(m.max() / m.mean())


def stats(x):
    x = x.astype(np.float64)
    sm = np.repeat(pool(x, 40), 40)
    r = x[:len(sm)] - sm
    d = dict(mean=x.mean(), median=np.median(x), p9999_over_mean=np.quantile(x, 0.9999) / x.mean(),
             max_over_mean=x.max() / x.mean(), var_share_below_1kb=r.var() / x.var(),
             lag1_autocorr=np.corrcoef(x[:-1], x[1:])[0, 1])
    for k in (8, 40, 200, 512, 1024):
        cv, arg, mx = phase_cv(x, k)
        d[f"phase{k}_cv"], d[f"phase{k}_argmax"], d[f"phase{k}_max_over_mean"] = cv, arg, mx
    return d


rows = []
for t, assay in TARGETS.items():
    with h5py.File(BASE.format(t), "r") as fb, h5py.File(ARM.format(t), "r") as fa:
        for key in ("v", "n", "ctl_v"):
            if key not in fb or "chr21" not in fb[key] or key not in fa:
                continue
            b, a = fb[key]["chr21"][:].astype(np.float64), fa[key]["chr21"][:].astype(np.float64)
            common = dict(target=t, assay=assay, track=key,
                          corr_25bp=np.corrcoef(a, b)[0, 1], corr_1kb=np.corrcoef(pool(a, 40), pool(b, 40))[0, 1],
                          corr_log_25bp=np.corrcoef(np.log(a + 1e-6), np.log(b + 1e-6))[0, 1])
            for arm, x in (("unchanged", b), ("coarse", a)):
                rows.append(dict(**common, arm=arm, **stats(x)))
cols = list(rows[0])
with open(sys.argv[1], "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(f"{r[c]:.5g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
print(open(sys.argv[1]).read())
