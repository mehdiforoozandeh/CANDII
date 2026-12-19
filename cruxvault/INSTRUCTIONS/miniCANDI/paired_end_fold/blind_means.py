"""Paired-end fold lead, follow-up: core means of the STORED blind predictions (Nibi, h5py only).

    python blind_means.py <model core dir> <ridge counts dir> <targets.tsv> <out.tsv>

Reads only our own stored predictions: the three-seed mean model core (dataset v/<chrom>) and the
ridge prediction (dataset mu/<chrom>) of each blind target, and the targets file (track, assay,
assay class, d). It opens no truth track, renders nothing, scores nothing and writes nothing
outside <out.tsv>. Ridge core = mu * G_BP / (COMMON_DEPTH * d), as tools/t434/fusion.py ridge_core;
d = 150 for DNase-seq and ATAC-seq, else the target's d of the targets file (fusion.target_d).
Scale = sum(max(model core, 0)) / sum(max(ridge core, 0)), as the mean-matched blend.
"""
import csv, sys
from pathlib import Path
import h5py
import numpy as np
G_BP, COMMON_DEPTH, ACC_D = 2.7e9, 1e7, 150.0
PILOT = ("chr1", "chr8", "chr21")
cores, ridge, targets, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
rows = []
for t in csv.DictReader(open(targets), delimiter="\t"):
    tr = t["track"]
    d = ACC_D if t["assay_class"].startswith("accessibility") else float(t["d_xcor_encode"])
    cp, rp = cores / f"{tr}.h5", ridge / f"{tr}.h5"
    r = {"track": tr, "assay": t["assay"], "assay_class": t["assay_class"], "d": d,
         "has_model": int(cp.is_file() and Path(str(cp) + ".done").is_file()), "has_ridge": int(rp.is_file())}
    if r["has_model"] and r["has_ridge"]:
        acc = {"gw": [0.0, 0.0, 0, 0.0], "pilot": [0.0, 0.0, 0, 0.0]}
        with h5py.File(cp, "r") as f, h5py.File(rp, "r") as g:
            chroms = sorted(set(f["v"]) & set(g["mu"]))
            for c in chroms:
                v = np.maximum(f["v"][c][:].astype(np.float64), 0)
                mu = g["mu"][c][:].astype(np.float64)
                assert abs(mu.shape[0] - v.shape[0]) <= 1, (tr, c)
                y = np.zeros(v.shape[0]); k = min(v.shape[0], mu.shape[0]); y[:k] = mu[:k]
                y = np.maximum(y * G_BP / (COMMON_DEPTH * d), 0)
                for key in (("gw", "pilot") if c in PILOT else ("gw",)):
                    a = acc[key]; a[0] += v.sum(); a[1] += y.sum(); a[2] += v.shape[0]; a[3] = max(a[3], float(v.max()))
        r["n_chroms"] = len(chroms)
        for key, a in acc.items():
            r[f"model_mean_{key}"] = a[0] / a[2]; r[f"ridge_mean_{key}"] = a[1] / a[2]; r[f"scale_{key}"] = a[0] / a[1]
    rows.append(r)
    print(r, flush=True)
cols = ["track", "assay", "assay_class", "d", "has_model", "has_ridge", "n_chroms", "model_mean_gw", "ridge_mean_gw",
        "scale_gw", "model_mean_pilot", "ridge_mean_pilot", "scale_pilot"]
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", restval="")
    w.writeheader(); w.writerows(rows)
