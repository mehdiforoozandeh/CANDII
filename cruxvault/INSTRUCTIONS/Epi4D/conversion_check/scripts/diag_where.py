"""Where the peak-bin error of a track sits (DIAGNOSIS.md). Rebuilds the strata of metrics.py from one npz and,
for the named tracks (depth-matched by mappable mass, as the '@mm' rows), writes the share of the squared
error and the mass ratio by (1) reference value decile in peak bins, (2) summit bin against other peak bins,
(3) the 1% of peak regions with the largest error, (4) chromosome. The floor (2 x half 1 against 2 x half 2)
is given the same breakdown.

usage: diag_where.py PAIR.npz --ref-dir DIR --tracks t3_bw_old,t3e_uni_old --out where.tsv
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics as M  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("npz"); ap.add_argument("--ref-dir", required=True); ap.add_argument("--tracks", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    meta = json.load(open(a.npz.replace(".npz", ".json")))
    z = np.load(a.npz)
    chroms = sorted({k.split("|")[1] for k in z.files}, key=lambda c: (len(c), c))
    L = int(meta["L_ca_fit"]); k = max([x for x in (24, 36, 50, 100) if x <= L] or [24])
    umap = os.path.join(a.ref_dir, f"k{k}.umap.bed.gz"); excl = os.path.join(a.ref_dir, "exclusion_ENCFF356LFX.bed.gz")
    names = ["ref", "h1", "h2"] + a.tracks.split(",")
    keep, low, chrid, X = [], [], [], {t: [] for t in names}
    for i, c in enumerate(chroms):
        nb = z[f"ref|{c}"].size; G = nb * M.RES
        keep.append(M.bin_frac(M.bed_mask(excl, c, G), nb) == 0)
        low.append(M.bin_frac(M.bed_mask(umap, c, G), nb) < 0.5)
        chrid.append(np.full(nb, i))
        for t in names:
            X[t].append(z[f"{t}|{c}"].astype(np.float64))
    keep = np.concatenate(keep); low = np.concatenate(low)[keep]; chrid = np.concatenate(chrid)[keep]
    X = {t: np.concatenate(v)[keep] for t, v in X.items()}
    ref = X["ref"]
    for t in a.tracks.split(","):
        X[t] = X[t] * (ref[~low].sum() / X[t][~low].sum())
    P = M.pscore(ref, ref.mean())
    peak = (P >= M.PEAK_P) & ~low
    st, en = M.regions(peak)
    pidx = np.flatnonzero(peak)
    rid = np.repeat(np.arange(st.size), en - st)          # region of each peak bin, in order
    mx = M._rmax(ref, st, en)
    off = M._rargmax(ref, st, en, mx)
    summit = np.zeros(ref.size, bool); summit[st + off] = True
    t_ = ref[peak]; den = ((t_ - t_.mean()) ** 2).sum()
    dec = np.minimum((pd.Series(t_).rank(pct=True, method="first").to_numpy() * 10).astype(int), 9)
    rows = []
    for name, e in [("floor", 2 * X["h1"]), *[(t, X[t]) for t in a.tracks.split(",")]]:
        tt = (2 * X["h2"])[peak] if name == "floor" else t_
        ee = e[peak]
        se = (ee - tt) ** 2
        tot = se.sum()
        r = dict(track=name, nmse_peak=tot / den)
        for q in range(10):
            m = dec == q
            r[f"dec{q}_err_share"] = se[m].sum() / tot
            r[f"dec{q}_mass_ratio"] = ee[m].sum() / tt[m].sum()
        sm = summit[pidx]
        r["summit_bins_err_share"] = se[sm].sum() / tot; r["summit_bins_mass_ratio"] = ee[sm].sum() / tt[sm].sum()
        r["other_peak_bins_mass_ratio"] = ee[~sm].sum() / tt[~sm].sum()
        reg_err = np.bincount(rid, se, minlength=st.size)
        top = np.sort(reg_err)[::-1][: max(1, st.size // 100)]
        r["top1pct_regions_err_share"] = top.sum() / tot
        for i, c in enumerate(chroms):
            m = chrid[pidx] == i
            r[f"{c}_nmse"] = se[m].sum() / max(((t_[m] - t_.mean()) ** 2).sum(), 1e-9)
        r["n_peak_regions"] = int(st.size); r["peak_bins"] = int(peak.sum())
        rows.append(r)
    D = pd.DataFrame(rows)
    D.insert(0, "srx", meta["srx"])
    D.to_csv(a.out, sep="\t", index=False, float_format="%.4g")
    print(D.T.to_string())


if __name__ == "__main__":
    main()
