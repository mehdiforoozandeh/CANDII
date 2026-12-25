"""gaze3 lens: oriented aggregate profiles of truth and of each predictor's residual.

    python anchor_profile.py [chr1,chr8,chr21] [tag]

Anchors (25 bp bins, oriented): strong CTCF motif matches (score >= the 1e-5 threshold), by motif
strand, +-200 bins; protein-coding TSS, by gene strand, +-400 bins. Per ladder target: mean of
truth, cross-cell mean, ladder and (validation targets, chr8 + chr21 windows) the pilot model at
each oriented offset, over anchors whose bin is valid. Output out/profile_<tag>.npz + json.
"""
import json, sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
import g3, ladder, strat_lib

CHROMS = (sys.argv[1] if len(sys.argv) > 1 else "chr1,chr8,chr21").split(","); TAG = sys.argv[2] if len(sys.argv) > 2 else "disc"
IDX = g3.index(); MEANS = g3.meta()["means"]
ANCH = {}


def anchors(c):
    thr = json.loads((g3.ANNOT / c / "motifs.json").read_text())["CTCF"]["thr_1e-5"]
    s = np.asarray(g3.ann("motif_CTCF", c), np.float32); st = np.asarray(g3.ann("motif_CTCF_strand", c))
    p = np.flatnonzero(s >= thr)
    g = pd.read_csv(g3.ANNOT / f"genes_{c}.tsv", sep="\t")
    tss = np.where(g.strand == "+", g.s, g.e - 1) // 25
    return {"ctcf": (p, st[p].astype(int), 200), "tss": (tss.values, np.where(g.strand == "+", 1, -1), 400)}


def prof(arr, ok, pos, sgn, W):
    off = np.arange(-W, W + 1)
    ix = pos[:, None] + sgn[:, None] * off[None]
    good = (ix >= 0) & (ix < arr.size); ix = np.clip(ix, 0, arr.size - 1)
    m = good & ok[ix]
    v = np.where(m, arr[ix], 0.0)
    return v.sum(0), m.sum(0)


def one(i):
    r = IDX[i]; out = {}
    for c in CHROMS:
        v = np.load(g3.CACHE / c / "valid.npy")
        y = g3.tr(g3.mat("base", c)[i], MEANS[i])
        lad = np.load(g3.CACHE / c / "lad" / f"{i}.npy").astype(np.float32)
        own = y if r["in_eic"] == "train" else 0.0
        xm = (np.load(g3.CACHE / c / f"xsum_{r['assay']}.npy") - own) / (ladder.NA[r["assay"]] - (r["in_eic"] == "train"))
        series = {"truth": (y, v), "xmean_res": (y - xm, v), "ladder_res": (y - lad, v)}
        mp = strat_lib.model_pred(i, c) if c != "chr1" else None
        if mp is not None:
            pos, mu, _ = mp
            full = np.zeros(y.size, np.float32); okm = np.zeros(y.size, bool)
            full[pos] = y[pos] - np.arcsinh(mu / np.float32(MEANS[i])); okm[pos] = v[pos]
            series["model_res"] = (full, okm); series["ladder_res_w"] = (y - lad, okm); series["truth_w"] = (y, okm)
        for an, (p, s, W) in ANCH[c].items():
            for sn, (arr, ok) in series.items():
                a, n = prof(arr, ok, p, s, W)
                k = f"{an}|{sn}"
                out[k] = out[k] + np.stack([a, n]) if k in out else np.stack([a, n])
    return i, out


if __name__ == "__main__":
    for c in CHROMS:
        ANCH[c] = anchors(c)
    print({c: {k: len(v[0]) for k, v in ANCH[c].items()} for c in CHROMS}, flush=True)
    T = ladder.targets(); res = {}
    with Pool(g3.NCPU) as p:
        for i, o in p.imap_unordered(one, T):
            for k, a in o.items():
                res[f"{i}|{k}"] = (a[0] / np.maximum(a[1], 1)).astype(np.float32)
                res[f"{i}|{k}|n"] = a[1].astype(np.float32)
    np.savez_compressed(g3.OUT / f"profile_{TAG}.npz", **res)
    print("DONE")
