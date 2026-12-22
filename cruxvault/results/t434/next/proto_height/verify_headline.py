"""Second-method check of two headline numbers of RESULT.md (h5py + numpy only; shares no code
with tools/t434/proto_height.py or tools/t434/recipe.py).

    python verify_headline.py <tables dir> <render cores_train dir> <sweep cores dir> <track table of the head>

1. ATAC-seq of C02 (track C02M01), three final models: top-1% mean of the mean predicted count
   over the top-1% mean of the measured count, chr1 + chr8 + chr21, no blacklist filter.
   Predicted count = core x recorded reads x extension length / 2.7e9 (paired-end: no kept share).
2. H3K36me3 of C31 (track C31M18), chr21, per final model: top-1% mean of the core at the
   own-covariates request over the same at the standard request.
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

tables, render, sweep, mmt = (Path(x) for x in sys.argv[1:5])
RUN = "final_mm_nd_trainonly"


def top(x):
    k = max(1, x.size // 100)
    return float(np.sort(x)[-k:].mean())


rows = list(csv.DictReader(open(tables / "measurements.tsv"), delimiter="\t"))
m = next(r for r in rows if r["measurement_id"] == "ENCSR113MBR.pooled.uniform.base")
ext = float(next(r for r in csv.DictReader(open(mmt), delimiter="\t")
                 if r["measurement_id"] == m["measurement_id"])["extsize"])
reads = float(m["depth_reads"])
chroms = ("chr1", "chr8", "chr21")
vs = []
for k in range(3):
    with h5py.File(render / RUN / f"seed{k}" / "train" / "C02M01.h5", "r") as f:
        vs.append(np.concatenate([f["v"][c][:].astype(np.float64) for c in chroms]))
p = m["counts_path"]
with h5py.File(p[p.index("/"):], "r") as f:
    y = np.concatenate([f[c][:].astype(np.float64) for c in chroms])
n = min(y.size, vs[0].size)
mu = np.mean(vs, 0)[:n] * reads * ext / 2.7e9
print(f"1. C02M01 reads {reads:.0f} extension {ext:.0f}: whole-track ratio {mu.mean() / y[:n].mean():.3f}, "
      f"top-1% count ratio {top(mu) / top(y[:n]):.3f}")
for k in range(3):
    a = h5py.File(sweep / "own" / RUN / f"seed{k}" / "train" / "C31M18.h5", "r")["v"]["chr21"][:]
    b = h5py.File(render / RUN / f"seed{k}" / "train" / "C31M18.h5", "r")["v"]["chr21"][:]
    print(f"2. C31M18 seed {k}: core top-1% mean, own-covariates / standard = {top(a) / top(b):.3f}")
