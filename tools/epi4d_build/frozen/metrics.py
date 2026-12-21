"""Metrics of every track of one pair against the reference, each beside the half-against-half floor.

usage: metrics.py PAIR.npz --ref-dir DATA/ref --out PAIR.metrics.tsv

Bins: 25 bp, sampled at 25i+12. Bins in the ENCODE GRCh38 exclusion list (ENCFF356LFX) are dropped.
Strata (from the reference only):
  lowmap     fewer than half of the bin's 25 bases are in Umap k uniquely mappable regions, k = the largest of
             24, 36, 50, 100 that is not above the ChIP-Atlas read length
  peak       not lowmap and reference -log10 p >= 5 (the p-value rule below)
  flank      not lowmap, not peak, within 40 bins (1 kb) of a peak bin
  background the other mappable bins
P-value rule: MACS2 no-control rule at bin resolution (src/candi/store/pval_from_counts.py):
  lambda = max(lambda_bg, mean over a centred 401-bin (10 kb) window); score = -log10 P(Poisson(lambda) > obs).
Track 3 (ChIP-Atlas) is depth-matched before comparison in two ways, both reported:
  t3_*      x N_ref / N_ca (N_ca = 1e6 / smallest bigWig value): the read count of each pipeline
  t3_*@mm   x (mass of ref in mappable bins) / (mass of the track in mappable bins): the depth of each track
            counted only where reads map uniquely, which a ChIP-Atlas track gives without a reference
The floor compares 2 x half 1 with 2 x half 2 on the same strata.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os

import numpy as np
import pandas as pd
from scipy.special import pdtrc
from scipy.stats import poisson, spearmanr

RES = 25
PEAK_P = 5.0
F1_P = 2.0


def bed_mask(path, chrom, G, cache={}):
    """Per-base boolean mask of a BED file on one chromosome."""
    if path not in cache:
        rows = {}
        with gzip.open(path, "rt") as f:
            for line in f:
                if line.startswith(("#", "track")):
                    continue
                c, s, e = line.split("\t")[:3]
                rows.setdefault(c, []).append((int(s), int(e)))
        cache[path] = {c: np.array(v, np.int64) for c, v in rows.items()}
    iv = cache[path].get(chrom)
    d = np.zeros(G + 1, np.int32)
    if iv is not None and len(iv):
        np.add.at(d, np.clip(iv[:, 0], 0, G), 1); np.add.at(d, np.clip(iv[:, 1], 0, G), -1)
    return np.cumsum(d)[:G] > 0


def bin_frac(mask, nb):
    return mask[:nb * RES].reshape(nb, RES).mean(1)


def pscore(x, lam_bg, w=401):
    """-log10 P(Poisson(lambda) > floor(x)), lambda = max(lam_bg, centred moving mean)."""
    c = np.concatenate([[0.0], np.cumsum(x, dtype=np.float64)])
    h = w // 2
    i = np.arange(x.size)
    a = np.clip(i - h, 0, x.size); b = np.clip(i + h + 1, 0, x.size)
    loc = (c[b] - c[a]) / (b - a)
    lam = np.maximum(lam_bg, loc)
    k = np.floor(x)
    q = pdtrc(k, lam)                       # P(X > k), fast ufunc
    out = np.empty_like(q)
    ok = q > 1e-300
    out[ok] = -np.log10(q[ok])
    out[~ok] = -poisson.logsf(k[~ok], lam[~ok]) / np.log(10)   # deep tail only
    return np.minimum(out, 1000.0)          # cap: logsf itself underflows to -inf far out


def regions(mask):
    """(start, end) of runs of True."""
    m = np.concatenate([[False], mask, [False]]).astype(np.int8)
    d = np.diff(m)
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1)


def _rmax(x, st, en):
    """Maximum of x over each region [st, en) (regions are disjoint, sorted, non-empty)."""
    idx = np.column_stack([st, en]).ravel()
    if idx[-1] >= x.size:
        idx = idx[:-1]
    return np.maximum.reduceat(x, idx)[::2][: st.size]


def _rargmax(x, st, en, mx):
    """Offset of the first maximum inside each region."""
    rid = np.repeat(np.arange(st.size), en - st)
    idx = _ranges(st, en)
    hit = x[idx] == mx[rid]
    first = np.full(st.size, -1)
    h = np.flatnonzero(hit)
    u, k = np.unique(rid[h], return_index=True)
    first[u] = idx[h[k]] - st[u]
    return first


def _ranges(st, en):
    n = en - st
    return np.repeat(st - np.r_[0, np.cumsum(n)[:-1]], n) + np.arange(n.sum())


def compare(e, t, S, pe, pt, reg):
    """All metrics of track e against reference t. S: strata dict of masks; pe, pt: p-scores."""
    r = {}
    for k in ("all", "peak", "flank", "background", "lowmap"):
        m = S[k]
        r[f"mass_ratio_{k}"] = float(e[m].sum() / max(t[m].sum(), 1e-9))
    m = S["peak"]
    tt = t[m]; ee = e[m]
    r["nmse_peak"] = float(((ee - tt) ** 2).sum() / max(((tt - tt.mean()) ** 2).sum(), 1e-9))
    st_, en_ = reg
    if st_.size:
        mt = _rmax(t, st_, en_)
        me = _rmax(e, st_, en_)
        ok = mt > 0
        sr = me[ok] / mt[ok]
        so = np.abs(_rargmax(e, st_, en_, me) - _rargmax(t, st_, en_, mt))[ok]
    else:
        sr = so = np.array([])
    r["summit_ratio_median"] = float(np.median(sr)) if sr.size else np.nan
    r["summit_offset_bins_median"] = float(np.median(so)) if so.size else np.nan
    r["n_peak_regions"] = int(sr.size)
    bg = S["background"]
    vm = lambda x: x.var() / max(x.mean(), 1e-9)  # noqa: E731
    r["bg_varmean_ratio"] = float(vm(e[bg]) / max(vm(t[bg]), 1e-9))
    mp = S["mappable"]
    r["pval_pearson"] = float(np.corrcoef(pe[mp], pt[mp])[0, 1])
    a_ = pe[mp] >= F1_P; b_ = pt[mp] >= F1_P
    tp = (a_ & b_).sum()
    r["pval_f1"] = float(2 * tp / max(a_.sum() + b_.sum(), 1))
    r["pearson"] = float(np.corrcoef(e[mp], t[mp])[0, 1])
    r["pearson_log1p"] = float(np.corrcoef(np.log1p(e[mp]), np.log1p(t[mp]))[0, 1])
    idx = np.random.default_rng(0).choice(np.flatnonzero(mp), size=min(2_000_000, int(mp.sum())), replace=False)
    r["spearman"] = float(spearmanr(e[idx], t[idx]).correlation)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("npz"); ap.add_argument("--ref-dir", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--only", default="", help="comma list of track prefixes to score (default all)")
    a = ap.parse_args()
    meta = json.load(open(a.npz.replace(".npz", ".json")))
    z = np.load(a.npz)
    chroms = sorted({k.split("|")[1] for k in z.files}, key=lambda c: (len(c), c))
    tracks = sorted({k.split("|")[0] for k in z.files})
    L = int(meta["L_ca_fit"]); k = max([x for x in (24, 36, 50, 100) if x <= L] or [24])
    umap = os.path.join(a.ref_dir, f"k{k}.umap.bed.gz"); excl = os.path.join(a.ref_dir, "exclusion_ENCFF356LFX.bed.gz")
    scale3 = meta["N_ref"] / meta["N_ca"]
    cat = {t: [] for t in tracks}
    keep_all, low_all = [], []
    for c in chroms:
        nb = z[f"ref|{c}"].size
        G = nb * RES
        keep_all.append(bin_frac(bed_mask(excl, c, G), nb) == 0)
        low_all.append(bin_frac(bed_mask(umap, c, G), nb) < 0.5)
        for t in tracks:
            cat[t].append(z[f"{t}|{c}"].astype(np.float64))
    keep = np.concatenate(keep_all); low = np.concatenate(low_all)[keep]
    X = {t: np.concatenate(v)[keep] for t, v in cat.items()}
    for t in X:
        if t.startswith("t3"):
            X[t] = X[t] * scale3
    for t in [t for t in X if t.startswith("t3")]:
        X[t + "@mm"] = X[t] * (X["ref"][~low].sum() / max(X[t][~low].sum(), 1e-9))
    X["floor_h1x2"] = 2 * X["h1"]; X["floor_h2x2"] = 2 * X["h2"]
    # p-scores per chromosome would avoid windows across chromosome joins; the joins are 2 of ~10 M bins
    lam = {t: X[t].mean() for t in X}
    P = {t: pscore(X[t], lam[t]) for t in X if t not in ("h1", "h2")}
    peak = (P["ref"] >= PEAK_P) & ~low
    near = np.convolve(peak.astype(np.int32), np.ones(81, np.int32), mode="same") > 0
    S = dict(peak=peak, flank=near & ~peak & ~low, background=~near & ~low, lowmap=low, mappable=~low,
             all=np.ones(low.size, bool))
    reg = regions(peak)
    rows = []
    ref = X["ref"]
    only = [p for p in a.only.split(",") if p]
    for t in X:
        if t in ("ref", "h1", "h2", "floor_h2x2") or (only and not any(t.startswith(p) for p in only)):
            continue
        tref, pref = (X["floor_h2x2"], P["floor_h2x2"]) if t == "floor_h1x2" else (ref, P["ref"])
        r = dict(srx=meta["srx"], assay=meta["assay"], layout=meta["layout"], track=t, **compare(X[t], tref, S, P[t], pref, reg))
        rows.append(r)
    df = pd.DataFrame(rows)
    df["umap_k"] = k; df["n_bins"] = int(low.size); df["peak_bins"] = int(peak.sum()); df["lowmap_bins"] = int(low.sum())
    df.to_csv(a.out, sep="\t", index=False, float_format="%.4g")
    print(df[["track", "mass_ratio_all", "nmse_peak", "summit_ratio_median", "bg_varmean_ratio", "pval_pearson", "pval_f1", "pearson", "spearman"]].to_string())


if __name__ == "__main__":
    main()
