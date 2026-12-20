"""Source-detection test, step 1: window and chromosome features of every track of one pair (SOURCE_DETECTION.md).

usage: srcdet_features.py PAIR.npz PAIR.json --ref-dir DATA/ref --mask-dir MASKS --out PAIR.feat.npz

Tracks: refthin2, refthin3 (with --bam: the reference reads thinned at read level to the mappable mass of track 2 or
track 3, so depth cannot be the tell), ref (track 1), h1, h2 (the two reference halves), t2 (t2_localp1_assay), t3 (t3_localp1_assay, the raw
integer recipe output, no depth scaling). Bins, exclusion list, low-mappability (lowmap) and the strata are those of
metrics.py (peak = reference p-score >= 5, flank = within 40 bins of a peak bin, background = the rest; lowmap and
excluded bins are dropped). The near-repeat mask is the class-K mask of recipe step 4b for the track-3 span.

Windows: a grid of W consecutive bins per chromosome (W = 100, 2.5 kb; W = 1000, 25 kb). A window is eligible when
it holds no excluded and no lowmap bin. Window stratum: peak if it holds a peak bin, else flank if it holds a flank
bin, else background. Up to NWIN[W] windows per stratum are drawn (numpy seed 0); the same windows serve every track.

Interpretable features per window (x = the W bin values):
  logmean    log(1 + mean)                                      (depth; raw set only)
  fano       var / mean                                         (raw set only)
  cv2        var / mean^2                                       (normalized set only)
  zero       share of zero bins
  maxmean    max / mean
  acf1..10   autocorrelation at lags 1..10 bins
  odd        share of odd values among nonzero bins             (integer lattice)
  flat       share of adjacent bins with equal values           (integer lattice / box structure)
  rough      mean |x[i+1] - x[i]| / mean
  nearmask   share of the window mass in bins within 8 bins (200 bp) of a near-repeat-masked bin, minus the share
             of such bins in the window
  hw         log of the width (bins) of the run above max/2 that holds the maximum
Spectral representation (second classifier; depth-free): z = x / mean - 1; log(1 + periodogram) at the 50
frequencies of W = 100, or in 25 log-spaced bands for W = 1000; plus 10 quantiles of x / mean.
Window covariate (equal for every track): nr = share of bins of the window near (8 bins) a near-repeat-masked bin.

Chromosome-level features (one row per chromosome; kept, mappable bins): logmean, fano (background bins), cv2, zero,
acf1..10, odd, flat, rough, nearmask, peakshare (mass share in peak bins), flankshare, q999 (99.9th percentile / mean).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics as M  # noqa: E402

RES = 25
TRACKS = {"ref": "ref", "h1": "h1", "h2": "h2", "t2": "t2_localp1_assay", "t3": "t3_localp1_assay"}
NWIN = {100: 1500, 1000: 400}
NEAR = 8
WIN_FEATS = ["logmean", "fano", "cv2", "zero", "maxmean"] + [f"acf{k}" for k in range(1, 11)] + \
            ["odd", "flat", "rough", "nearmask", "hw"]
CHR_FEATS = ["logmean", "fano", "cv2", "zero"] + [f"acf{k}" for k in range(1, 11)] + \
            ["odd", "flat", "rough", "nearmask", "peakshare", "flankshare", "q999"]


def dilate(m, k):
    return np.convolve(m.astype(np.int32), np.ones(2 * k + 1, np.int32), mode="same") > 0


def half_width(x):
    """Width of the run of x >= max/2 that holds the first argmax, per row."""
    n, W = x.shape
    am = x.argmax(1); mx = x[np.arange(n), am]
    above = x >= (mx / 2)[:, None]
    idx = np.arange(W)[None, :]
    left = np.where(~above & (idx < am[:, None]), idx, -1).max(1)
    right = np.where(~above & (idx > am[:, None]), idx, W).min(1)
    w = (right - left - 1).astype(np.float64)
    w[mx <= 0] = 0
    return w


def win_features(x, nm):
    """x: (n, W) float; nm: (n, W) bool near-mask. Returns (n, len(WIN_FEATS))."""
    n, W = x.shape
    mu = x.mean(1); var = x.var(1)
    safe = np.where(mu > 0, mu, 1.0)
    xc = x - mu[:, None]
    ss = (xc ** 2).sum(1); ssafe = np.where(ss > 0, ss, 1.0)
    acf = [np.where(ss > 0, (xc[:, :-k] * xc[:, k:]).sum(1) / ssafe, 0.0) for k in range(1, 11)]
    xi = np.rint(x).astype(np.int64)
    nz = xi != 0
    odd = np.where(nz.sum(1) > 0, ((xi % 2 == 1) & nz).sum(1) / np.maximum(nz.sum(1), 1), 0.0)
    dx = np.diff(x, axis=1)
    tot = x.sum(1)
    nearmask = np.where(tot > 0, (x * nm).sum(1) / np.where(tot > 0, tot, 1), 0.0) - nm.mean(1)
    F = [np.log1p(mu), np.where(mu > 0, var / safe, 0.0), np.where(mu > 0, var / safe ** 2, 0.0),
         (x == 0).mean(1), np.where(mu > 0, x.max(1) / safe, 0.0), *acf, odd, (dx == 0).mean(1),
         np.where(mu > 0, np.abs(dx).mean(1) / safe, 0.0), nearmask, np.log1p(half_width(x))]
    return np.column_stack(F)


def spectrum(x):
    n, W = x.shape
    mu = x.mean(1); safe = np.where(mu > 0, mu, 1.0)
    z = np.where(mu[:, None] > 0, x / safe[:, None] - 1, 0.0)
    P = np.abs(np.fft.rfft(z, axis=1)[:, 1:]) ** 2 / W
    if W > 100:
        edges = np.unique(np.round(np.logspace(0, np.log10(P.shape[1]), 26)).astype(int)) - 1
        P = np.column_stack([P[:, a:b].mean(1) for a, b in zip(edges[:-1], edges[1:])])
    q = np.quantile(np.where(mu[:, None] > 0, x / safe[:, None], 0.0), [.1, .2, .3, .4, .5, .6, .7, .8, .9, .99], axis=1).T
    return np.column_stack([np.log1p(P), q])


def chr_features(x, nm, peak, flank, bg):
    mu = x.mean(); xb = x[bg]
    xc = x - mu; ss = (xc ** 2).sum()
    acf = [float((xc[:-k] * xc[k:]).sum() / ss) if ss > 0 else 0.0 for k in range(1, 11)]
    xi = np.rint(x).astype(np.int64); nz = xi != 0
    tot = max(x.sum(), 1e-9)
    return [np.log1p(mu), xb.var() / max(xb.mean(), 1e-9), x.var() / max(mu, 1e-9) ** 2, (x == 0).mean(), *acf,
            ((xi % 2 == 1) & nz).sum() / max(nz.sum(), 1), (np.diff(x) == 0).mean(),
            np.abs(np.diff(x)).mean() / max(mu, 1e-9), (x * nm).sum() / tot - nm.mean(),
            x[peak].sum() / tot, x[flank].sum() / tot, np.quantile(x, 0.999) / max(mu, 1e-9)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("npz"); ap.add_argument("json"); ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--mask-dir", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--bam", default="", help="reference BAM: adds the depth-matched references refthin2, refthin3")
    a = ap.parse_args()
    meta = json.load(open(a.json)); z = np.load(a.npz)
    chroms = sorted({k.split("|")[1] for k in z.files}, key=lambda c: (len(c), c))
    L = int(meta["L_ca_fit"]); k = max([x for x in (24, 36, 50, 100) if x <= L] or [24])
    Kmask = int(meta.get("mapq_k_t3", max([x for x in (36, 50, 75, 100) if x <= L] or [36])))
    umap = os.path.join(a.ref_dir, f"k{k}.umap.bed.gz"); excl = os.path.join(a.ref_dir, "exclusion_ENCFF356LFX.bed.gz")
    nrbed = os.path.join(a.mask_dir, f"lowmapq_k{Kmask}.bed.gz")
    keep_l, low_l, nr_l, cid_l, X = [], [], [], [], {t: [] for t in TRACKS}
    for ci, c in enumerate(chroms):
        nb = z[f"ref|{c}"].size; G = nb * RES
        keep_l.append(M.bin_frac(M.bed_mask(excl, c, G), nb) == 0)
        low_l.append(M.bin_frac(M.bed_mask(umap, c, G), nb) < 0.5)
        nr_l.append(dilate(M.bin_frac(M.bed_mask(nrbed, c, G), nb) > 0, NEAR))
        cid_l.append(np.full(nb, ci, np.int16))
        for t, key in TRACKS.items():
            X[t].append(z[f"{key}|{c}"].astype(np.float64))
        print("loaded", c, flush=True)
    keep = np.concatenate(keep_l); low = np.concatenate(low_l); nr = np.concatenate(nr_l); cid = np.concatenate(cid_l)
    X = {t: np.concatenate(v) for t, v in X.items()}
    # strata exactly as metrics.py: p-score of the reference over the kept bins
    ref_k = X["ref"][keep]
    P = M.pscore(ref_k, ref_k.mean())
    lowk = low[keep]
    peak_k = (P >= M.PEAK_P) & ~lowk
    near_k = np.convolve(peak_k.astype(np.int32), np.ones(81, np.int32), mode="same") > 0
    stratum = np.full(keep.size, -1, np.int8)              # -1 dropped, 0 background, 1 flank, 2 peak
    s_k = np.where(peak_k, 2, np.where(near_k, 1, 0)).astype(np.int8); s_k[lowk] = -1
    stratum[keep] = s_k
    out = dict(chroms=np.array(chroms), win_feats=np.array(WIN_FEATS), chr_feats=np.array(CHR_FEATS),
               umap_k=k, mask_k=Kmask)
    # depth summary: mappable mass of each track over the reference
    mp = stratum >= 0
    out["mass_over_ref"] = np.array([X[t][mp].sum() / X["ref"][mp].sum() for t in TRACKS])
    # depth-matched references: the reference reads thinned to the mappable mass of track 2 and of track 3
    names = list(TRACKS)
    ratios = {"refthin2": min(1.0, out["mass_over_ref"][names.index("t2")]),
              "refthin3": min(1.0, out["mass_over_ref"][names.index("t3")])}
    if a.bam:
        X.update(thinned_refs(meta, a.bam, chroms, ratios))
        out["thin_ratio"] = np.array([ratios["refthin2"], ratios["refthin3"]])
        out["thin_mass_over_ref"] = np.array([X[t][mp].sum() / X["ref"][mp].sum() for t in ("refthin2", "refthin3")])
    out["tracks"] = np.array(list(X))
    rng = np.random.default_rng(0)
    for W in NWIN:
        starts, strat = [], []
        for ci in range(len(chroms)):
            idx = np.flatnonzero(cid == ci); a0, nb = idx[0], idx.size
            nw = nb // W
            s = stratum[a0:a0 + nw * W].reshape(nw, W)
            ok = (s >= 0).all(1)
            st = np.where((s == 2).any(1), 2, np.where((s == 1).any(1), 1, 0))
            starts.append(a0 + np.flatnonzero(ok) * W); strat.append(st[ok])
        starts = np.concatenate(starts); strat = np.concatenate(strat)
        pick = np.concatenate([rng.choice(np.flatnonzero(strat == s), size=min(NWIN[W], int((strat == s).sum())),
                                          replace=False) for s in (0, 1, 2)])
        pick.sort()
        st0 = starts[pick]
        ii = st0[:, None] + np.arange(W)[None, :]
        nmw = nr[ii]
        out[f"w{W}_start"] = st0; out[f"w{W}_stratum"] = strat[pick]; out[f"w{W}_chrom"] = cid[st0]
        out[f"w{W}_nr"] = nmw.mean(1); out[f"w{W}_n_eligible"] = np.bincount(strat, minlength=3)
        for t in X:
            xw = X[t][ii]
            out[f"w{W}_feat_{t}"] = win_features(xw, nmw).astype(np.float32)
            out[f"w{W}_spec_{t}"] = spectrum(xw).astype(np.float32)
        print(f"windows W={W}: eligible per stratum {np.bincount(strat, minlength=3)}, drawn {pick.size}", flush=True)
    for t in X:
        rows = []
        for ci in range(len(chroms)):
            m = (cid == ci) & (stratum >= 0)
            s = stratum[m]
            rows.append(chr_features(X[t][m], nr[m], s == 2, s == 1, s == 0))
        out[f"chr_feat_{t}"] = np.array(rows, np.float64)
    np.savez(a.out, **out)
    print("done", a.out, flush=True)


def thinned_refs(meta, bam_path, chroms, ratios):
    """Reference pileups from a read-level subsample of the BAM (mates together, crc32 of name + salt), one per
    target ratio: the depth-matched reference of SOURCE_DETECTION.md. Same pileup rule and d as track 1."""
    import zlib
    import pysam
    import build_pair as B
    bam = pysam.AlignmentFile(bam_path)
    pe = meta["layout"] == "PE"; d = int(meta.get("d_ref") or 150)
    out = {k: [] for k in ratios}
    for c in chroms:
        G = bam.get_reference_length(c)
        st, en, rv, u = [], [], [], []
        for r in bam.fetch(c):
            if r.flag & 0xF04:
                continue
            st.append(r.reference_start); en.append(r.reference_end); rv.append(r.is_reverse)
            u.append(zlib.crc32((r.query_name + "|thin").encode()) / 2 ** 32)
        st, en, rv, u = (np.array(st, np.int64), np.array(en, np.int64), np.array(rv, bool), np.array(u))
        for k, p in ratios.items():
            m = u < p
            out[k].append(B.ref_bins(st[m], en[m], rv[m], G, meta["mode"], d).astype(np.float64))
        print("thinned", c, flush=True)
    return {k: np.concatenate(v) for k, v in out.items()}


if __name__ == "__main__":
    main()
