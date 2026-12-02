#!/usr/bin/env python3
"""Arm B, step 1 (Fir): per-assay monotone map truth ~ miniCANDI -log10 p, fitted on validation only.

  python calib_valfit.py hist <code root> <out> <exp> [<exp> ...]
      For each validation experiment: the scored raw track of the final miniCANDI (seed 0, raw board,
      VAL_RUN/raw/<exp>/<exp>.npy) and the validation truth from the board's binned cache, both on the
      scorer's grid (eic_score.load_prediction + load_truth + align: 23 chromosomes, 25 bp, blacklist
      bins deleted). Accumulates, per prediction-value bin (EDGES), the bin count, the sum of the
      prediction and the sum of the truth -> <out>/hist/<exp>.npz. Also the all23 Pearson of the loaded
      pair, to check the load against the board's gwcorr.
  python calib_valfit.py pool <out> <assay> [<assay> ...]
      Pools the histograms of the validation experiments of each assay (every bin weighs the same),
      runs weighted pool-adjacent-violators (isotonic, non-decreasing) on the bin means, and writes
      <out>/valiso_maps.tsv: assay, x (bin mean prediction), y (fitted truth), weight (bins pooled).
      The map is applied as np.interp(x_blind, x, y): linear between knots, flat outside.
No blind data enters this script.
"""
import csv
import sys
from pathlib import Path

import numpy as np

VAL = Path("/scratch/mforooz/eicx/val")
VAL_RUN = VAL / "rcp_combo_w2x_unet_s0_raw"          # final miniCANDI seed 0, raw board (BOARDS.md)
CACHE = VAL / "score_cache"                          # validation truth, binned, blacklist deleted
EDGES = np.r_[0.0, np.geomspace(1e-7, 5000.0, 6000)]  # prediction bins; first bin is [0, 1e-7)


def hist(code, out, exps):
    sys.path.insert(0, f"{code}/tools/eic_entry")
    import score_entry as SE  # noqa: E402  (sets up tools/ and the candi stubs)
    E = SE.E
    bl = E.load_blacklist_bins(E.asset_dir())
    (out / "hist").mkdir(parents=True, exist_ok=True)
    for exp in exps:
        pred = E.load_prediction(VAL_RUN / "raw" / exp / f"{exp}.npy", E.CHROMS, bl)
        P, T = E.align(pred, E.load_truth(CACHE, exp), E.CHROMS)
        x = np.concatenate([P[c] for c in E.CHROMS]).astype(np.float64)
        y = np.concatenate([T[c] for c in E.CHROMS]).astype(np.float64)
        k = np.clip(np.searchsorted(EDGES, x, side="right") - 1, 0, len(EDGES) - 1)
        nb = len(EDGES)
        n = np.bincount(k, minlength=nb).astype(np.float64)
        sx = np.bincount(k, weights=x, minlength=nb)
        sy = np.bincount(k, weights=y, minlength=nb)
        r = float(np.corrcoef(x, y)[0, 1])
        np.savez(out / "hist" / f"{exp}.npz", n=n, sx=sx, sy=sy, pearson=r, nbins=len(x))
        print(f"{exp}\tpearson_all23\t{r:.6f}\tbins\t{len(x)}\tmax_pred\t{x.max():.4g}", flush=True)


def pav(y, w):
    """Weighted isotonic (non-decreasing) fit by pool-adjacent-violators."""
    vals, wts, cnt = [], [], []
    for yi, wi in zip(y, w):
        vals.append(yi); wts.append(wi); cnt.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            v = (vals[-2] * wts[-2] + vals[-1] * wts[-1]) / (wts[-2] + wts[-1])
            wt, c = wts[-2] + wts[-1], cnt[-2] + cnt[-1]
            vals[-2:] = [v]; wts[-2:] = [wt]; cnt[-2:] = [c]
    return np.repeat(vals, cnt)


def pool(out, assays):
    rows = []
    for a in assays:
        fs = sorted((out / "hist").glob(f"C*{a}.npz"))
        n = sum(np.load(f)["n"] for f in fs)
        sx = sum(np.load(f)["sx"] for f in fs)
        sy = sum(np.load(f)["sy"] for f in fs)
        ok = n > 0
        x, ym, w = sx[ok] / n[ok], sy[ok] / n[ok], n[ok]
        yf = pav(ym, w)
        print(f"{a}: {len(fs)} experiments ({' '.join(f.stem for f in fs)}), {len(x)} knots, "
              f"fitted y at prediction quantiles 50/90/99/99.9 %: "
              + " ".join(f"{np.interp(q, np.cumsum(w) / w.sum(), yf):.4g}" for q in (.5, .9, .99, .999)),
              flush=True)
        rows += [[a, repr(float(xi)), repr(float(yi)), int(wi)] for xi, yi, wi in zip(x, yf, w)]
    with open(out / "valiso_maps.tsv", "w", newline="") as fh:
        wr = csv.writer(fh, delimiter="\t", lineterminator="\n")
        wr.writerow(["assay", "x", "y", "weight"])
        wr.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1] == "hist":
        hist(sys.argv[2], Path(sys.argv[3]), sys.argv[4:])
    else:
        pool(Path(sys.argv[2]), sys.argv[3:])
