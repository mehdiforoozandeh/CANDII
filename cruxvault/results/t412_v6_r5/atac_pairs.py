"""Fit the mate-offset distribution of real ATAC-seq fragments from the pseudoreplicate halves
(t412 plan v6, round 5, C24r5; measured basis of the `access.pair.*` priors keys).

Real ATAC counts (`tools/onion_data/extended_counts.py`, EXT_RULE) count each tagAlign line, so
both Tn5 cuts of a paired-end fragment, each extended to [cut - 75, cut + 75): one cut covers
exactly 6 bins of 25 bp. The halves pr1 / pr2 are `encode_task_spr.py` splits; in paired-end mode
spr keeps both mates of a fragment in one half (`tools/onion_data/align_views.py`, spr_split).
So d = pr1 - pr2 is a sum of +-c_f over fragments f, independent of the signal, and

    G(k) = sum_i d_i d_{i+k} / sum_i y_i            (y = counts = pr1 + pr2)

is the per-fragment coverage autocovariance divided by its 12 covered bin-units:
12 G(k) = 2 A(k) + h(k), with A(k) = max(0, 6 - |k|) the single-cut term and
h(k) = sum_D pi(D) [A(k - D) + A(k + D)] the cross term of two cuts D bins apart. Lines split one
by one (the single-end `se` arm; single-end DNase) give h = 0 and G(0) = 1, which checks the
method.

pi(D) on D = 0..DMAX bins is fitted by non-negative least squares to h(k), k = 0..KMAX, pooled
over the paired-end base tracks (mean of h). Mass the fit leaves (offsets beyond the window) goes
to one far class (DMAX + 6). The fit is cut into N_CLASS classes of equal mass; each class has its
mass-weighted mean offset (rounded to bins) and its mass. chr21 only (D32).

  python atac_pairs.py --tables <tables dir> --exclude <pefold_exclude.txt> --out <json>
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.optimize import nnls

KMAX, DMAX, N_CLASS, CHROM = 48, 54, 8, "chr21"


def A(x):
    return np.maximum(0.0, 6.0 - np.abs(np.asarray(x, float)))


def lag_cov(mdir: Path) -> dict:
    """G(k), k = 0..KMAX, on CHROM from pr1/pr2 of one measurement dir."""
    with h5py.File(mdir / "pr1.h5", "r") as f1, h5py.File(mdir / "pr2.h5", "r") as f2:
        a = f1[CHROM][:].astype(np.float64)
        b = f2[CHROM][:].astype(np.float64)
    with h5py.File(mdir / "counts.h5", "r") as fc:
        y = fc[CHROM][:].astype(np.float64)
    n = min(a.shape[0], b.shape[0], y.shape[0])
    a, b, y = a[:n], b[:n], y[:n]
    d = a - b
    tot = float(y.sum())
    G = [float(np.dot(d[: n - k], d[k:]) / tot) for k in range(KMAX + 1)]
    return {"G": G, "sum_y": tot, "max_abs_counts_minus_halves": float(np.abs(y - a - b).max())}


def design() -> np.ndarray:
    k = np.arange(KMAX + 1)[:, None]
    D = np.arange(DMAX + 1)[None, :]
    return A(k - D) + A(k + D)


def fit(h: np.ndarray) -> dict:
    M = design()
    pi, res = nnls(M, h)
    near = float(pi.sum())
    far = max(0.0, 1.0 - near)
    pr = np.append(pi, far) / max(near + far, 1e-12)
    offs = np.append(np.arange(DMAX + 1, dtype=float), DMAX + 6.0)
    cum = np.cumsum(pr)
    left = np.concatenate([[0.0], cum[:-1]])
    merged: dict = {}
    for j in range(N_CLASS):
        lo, hi = j / N_CLASS, (j + 1) / N_CLASS
        m = np.clip(np.minimum(cum, hi) - np.maximum(left, lo), 0.0, None)
        if m.sum() > 0:
            o = int(round(float((m * offs).sum() / m.sum())))
            merged[o] = merged.get(o, 0.0) + float(m.sum())
    classes = [{"offset_bins": k, "weight": w} for k, w in sorted(merged.items())]
    pred = M @ pi
    return {"pi": [float(x) for x in pi], "near_mass": near, "far_mass": far,
            "nnls_residual": float(res), "h_fit": [float(x) for x in pred],
            "classes": classes,
            "share_same_window": float((pr[:-1] * A(np.arange(DMAX + 1)) / 6.0).sum())}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", required=True)
    ap.add_argument("--exclude", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    tables = Path(a.tables)
    xids = {l.strip().split()[0] for l in open(a.exclude) if l.strip() and not l.startswith("#")}
    rows = list(csv.DictReader(open(tables / "measurements.tsv"), delimiter="\t"))
    root = tables.parent.parent / "measurements"
    pick = []
    for r in rows:
        if r["layer"] != "uniform" or r["unit"] != "pooled":
            continue
        if any((r.get(k) or "").split(".", 1)[0] in xids
               for k in ("experiment", "measurement_id", "parent_measurement_id",
                         "reads_subset_of")):
            continue
        arm = r["arm_knob"] or "base"
        if r["assay_class"] == "accessibility_atac" and arm in ("base", "se"):
            pick.append((r, "atac_" + arm))
        elif (r["assay_class"] == "accessibility_dnase" and arm == "base"
              and r["run_type"] == "single-ended"):
            pick.append((r, "dnase_se_base"))
    dn = sorted([p for p in pick if p[1] == "dnase_se_base"],
                key=lambda p: p[0]["measurement_id"])[:4]
    pick = [p for p in pick if p[1] != "dnase_se_base"] + dn
    tracks = []
    for r, group in pick:
        mdir = root / r["measurement_id"]
        if not (mdir / "pr1.h5").exists():
            print("no halves:", r["measurement_id"], flush=True)
            continue
        g = lag_cov(mdir)
        h = 12.0 * np.asarray(g["G"]) - 2.0 * A(np.arange(KMAX + 1))
        tracks.append({"measurement_id": r["measurement_id"], "group": group,
                       "run_type": r["run_type"], "in_eic": r["in_eic"],
                       "G0_minus_1": g["G"][0] - 1.0, "G": g["G"],
                       "h": [float(x) for x in h], "sum_y": g["sum_y"],
                       "max_abs_counts_minus_halves": g["max_abs_counts_minus_halves"]})
        print(r["measurement_id"], group, "G0-1 %.4f" % (g["G"][0] - 1.0), flush=True)
    pe = [t for t in tracks if t["group"] == "atac_base"]
    hbar = np.mean([t["h"] for t in pe], axis=0)
    per = {t["measurement_id"]: fit(np.asarray(t["h"])) for t in pe}
    out = {"what": "ATAC mate-offset fit from pseudoreplicate lag covariance (atac_pairs.py)",
           "chrom": CHROM, "kmax": KMAX, "dmax": DMAX, "n_class": N_CLASS,
           "n_excluded_experiments": len(xids), "tables": str(tables), "tracks": tracks,
           "fit_pooled": fit(hbar),
           "fit_per_track": {k: {"classes": v["classes"], "near_mass": v["near_mass"],
                                 "share_same_window": v["share_same_window"]}
                             for k, v in per.items()}}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", a.out, "classes", out["fit_pooled"]["classes"],
          "near", out["fit_pooled"]["near_mass"])


if __name__ == "__main__":
    main()
