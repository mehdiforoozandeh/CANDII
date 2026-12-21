"""Epi4D QC scorer (BUILD_PLAN.md step D3, section 8; ruling 33): two numbers per converted track.

    python qc.py score TRACK.npz --L 101 --assay H3K27ac --ref-dir REF/qc --mask-dir REF/masks \
        --encode-table REF/qc/encode_bg.tsv --thresholds REF/qc/qc_thresholds.json --out TRACK.qc.json
    python qc.py stats ARRAYS.npz --key ref --L 101 --ref-dir ... --mask-dir ... --out X.json   (one track's
        background statistics and source-detection score, for the frozen reference tables)

1. Source-detection score: the median probability "converted" over the 25 kb windows of the track, from the
   classifier of the MATEFIX rerun (srcdet_classifier.json: logistic regression, normalized features, trained on
   the 22 main pairs). Windows (production rule, no reference needed): the grid of 1000 consecutive bins per
   chromosome, every window that holds no excluded bin (ENCFF356LFX) and no low-mappability bin (under half of its
   25 bases in Umap k); all such windows are scored. Window features are srcdet_features.win_features with the
   near-repeat covariate of the track's mask class. Fails above the frozen 95th percentile of the same score on
   the exact reference tracks (ENCODE BAM pileups, track 1) of the 22 main pairs.
2. Background ratio: background bins are the mappable kept bins farther than 40 bins from a peak bin of the
   track's own p-score (metrics.pscore >= 5; lambda = max(track mean, 10 kb local mean)). For each ENCODE
   reference track j of the same assay (encode_bg.tsv; fewer than 3: the same assay class), the track is scaled
   to j's mappable mass (as t3@mm of the frozen pass rule), and ratio_j = var/mean(scaled track background) /
   var/mean(j's background). The background ratio is the median over j. Fails outside 0.8 to 1.4.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "frozen"))
import metrics as M  # noqa: E402
import srcdet_features as SF  # noqa: E402

RES = 25
W = 1000
NEAR = 8
BAND = (0.8, 1.4)
CHROMS = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)
BROAD = {"H3K27me3", "H3K9me3", "H3K36me3", "H3K4me1", "H3K79me2", "H4K20me1", "H3K9me2"}
NARROW = {"H3K4me3", "H3K27ac", "H3K9ac", "H3K4me2", "H2AFZ"}
CONTROL = {"Input control", "input", "Control", "control"}


def assay_class(a: str) -> str:
    if a in CONTROL:
        return "control"
    return "broad" if a in BROAD else "narrow" if a in NARROW else "tf"


def umap_k(L: int, ref_dir: str) -> int:
    """k of metrics.py (largest of 24, 36, 50, 100 not above L); k24 is not on disk, so L < 36 uses k36."""
    k = max([x for x in (24, 36, 50, 100) if x <= L] or [24])
    return k if os.path.exists(os.path.join(ref_dir, f"k{k}.umap.bed.gz")) else 36


def mask_k(L: int) -> int:
    return max([x for x in (36, 50, 75, 100) if x <= L] or [36])


def load_track(npz: str, key: str):
    z = np.load(npz)
    out = {}
    for c in CHROMS:
        k = f"{key}|{c}"
        if k in z.files:
            out[c] = z[k].astype(np.float64)
    return out


def genome_bins(track: dict, L: int, ref_dir: str, mask_dir: str):
    """Concatenated x, keep (not excluded), low (low mappability), nr (near a near-repeat bin), chrom id."""
    k = umap_k(L, ref_dir)
    excl = os.path.join(ref_dir, "exclusion_ENCFF356LFX.bed.gz")
    umap = os.path.join(ref_dir, f"k{k}.umap.bed.gz")
    nrbed = os.path.join(mask_dir, f"lowmapq_k{mask_k(L)}.bed.gz")
    xs, keep, low, nr, cid = [], [], [], [], []
    for i, (c, x) in enumerate(track.items()):
        nb = x.size; G = nb * RES
        xs.append(x)
        keep.append(M.bin_frac(M.bed_mask(excl, c, G), nb) == 0)
        low.append(M.bin_frac(M.bed_mask(umap, c, G), nb) < 0.5)
        nr.append(SF.dilate(M.bin_frac(M.bed_mask(nrbed, c, G), nb) > 0, NEAR))
        cid.append(np.full(nb, i, np.int16))
    return (np.concatenate(xs), np.concatenate(keep), np.concatenate(low), np.concatenate(nr),
            np.concatenate(cid), dict(umap_k=k, mask_k=mask_k(L)))


def windows(keep, low, cid):
    ok_bin = keep & ~low
    starts = []
    for ci in np.unique(cid):
        idx = np.flatnonzero(cid == ci); a0, nb = idx[0], idx.size
        nw = nb // W
        ok = ok_bin[a0:a0 + nw * W].reshape(nw, W).all(1)
        starts.append(a0 + np.flatnonzero(ok) * W)
    return np.concatenate(starts)


def srcdet_score(x, nr, starts, clf: dict, chunk=4000):
    c = clf["W"][str(W)]
    cols, m, s, w = c["cols"], np.array(c["mean"]), np.array(c["sd"]), np.array(c["w"])
    probs = []
    for a in range(0, starts.size, chunk):
        ii = starts[a:a + chunk, None] + np.arange(W)[None, :]
        F = SF.win_features(x[ii], nr[ii]).astype(np.float32).astype(np.float64)   # float32 as the feature files
        Xn = np.nan_to_num(F[:, cols])
        z = ((Xn - m) / s) @ w[:-1] + w[-1]
        probs.append(1 / (1 + np.exp(-np.clip(z, -30, 30))))
    p = np.concatenate(probs) if probs else np.array([])
    return dict(srcdet_score=float(np.median(p)) if p.size else float("nan"), n_windows=int(p.size),
                srcdet_q10_q90=[float(np.quantile(p, .1)), float(np.quantile(p, .9))] if p.size else None)


def background(x, keep, low):
    xk = x[keep]; lk = low[keep]
    P = M.pscore(xk, xk.mean())
    peak = (P >= M.PEAK_P) & ~lk
    near = np.convolve(peak.astype(np.int32), np.ones(81, np.int32), mode="same") > 0
    bg = ~near & ~lk
    b = xk[bg]
    return dict(bg_mean=float(b.mean()), bg_var=float(b.var()), bg_varmean=float(b.var() / max(b.mean(), 1e-9)),
                mappable_mass=float(xk[~lk].sum()), n_bg=int(bg.sum()), n_peak=int(peak.sum()))


def stats(track: dict, L: int, ref_dir: str, mask_dir: str, clf: dict | None):
    t0 = time.time()
    x, keep, low, nr, cid, info = genome_bins(track, L, ref_dir, mask_dir)
    out = dict(info, n_bins=int(x.size))
    out.update(background(x, keep, low))
    if clf is not None:
        out.update(srcdet_score(x, nr, windows(keep, low, cid), clf))
    out["qc_seconds"] = time.time() - t0
    return out


def bg_ratio(st: dict, assay: str, table_path: str):
    import pandas as pd
    T = pd.read_csv(table_path, sep="\t")
    R = T[T.assay == assay]
    basis = "assay"
    if len(R) < 3:
        R = T[T.cls == assay_class(assay)]; basis = "class"
    r = [(row.mappable_mass / st["mappable_mass"]) * st["bg_varmean"] / row.bg_varmean for row in R.itertuples()]
    return dict(bg_ratio=float(np.median(r)) if r else float("nan"), bg_ratio_n_refs=len(r), bg_ratio_basis=basis,
                bg_ratio_unscaled=float(np.median([st["bg_varmean"] / v for v in R.bg_varmean])) if r else float("nan"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("score", "stats"))
    ap.add_argument("npz")
    ap.add_argument("--key", default="extended")
    ap.add_argument("--L", type=int, required=True, help="decoder span of the track (convert.py sidecar 'L')")
    ap.add_argument("--assay", default="")
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--mask-dir", required=True)
    ap.add_argument("--classifier", default="")
    ap.add_argument("--encode-table", default="")
    ap.add_argument("--thresholds", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    clf_path = a.classifier or os.path.join(a.ref_dir, "srcdet_classifier.json")
    clf = json.load(open(clf_path))
    st = stats(load_track(a.npz, a.key), a.L, a.ref_dir, a.mask_dir, clf)
    if a.cmd == "score":
        st.update(bg_ratio(st, a.assay, a.encode_table or os.path.join(a.ref_dir, "encode_bg.tsv")))
        th = json.load(open(a.thresholds or os.path.join(a.ref_dir, "qc_thresholds.json")))
        st["srcdet_threshold"] = th["srcdet_p95"]
        st["fail_srcdet"] = bool(st["srcdet_score"] > th["srcdet_p95"])
        st["fail_bg"] = bool(not (BAND[0] <= st["bg_ratio"] <= BAND[1]))
        st["qc_fail"] = bool(st["fail_srcdet"] or st["fail_bg"])
    st.update(assay=a.assay, L=a.L, track=os.path.basename(a.npz), key=a.key)
    with open(a.out + ".tmp", "w") as f:
        json.dump(st, f, indent=1)
    os.replace(a.out + ".tmp", a.out)
    print(json.dumps({k: st.get(k) for k in ("srcdet_score", "n_windows", "bg_varmean", "bg_ratio", "qc_fail", "qc_seconds")}))


if __name__ == "__main__":
    main()
