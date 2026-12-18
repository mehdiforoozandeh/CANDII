#!/usr/bin/env python
"""Strength-targets lead (t434): realism guard of the strength-redrawn targets. No model.

For fitted training libraries of the fold tables (base view, pilot chromosomes chr1, chr8, chr21)
the dataset's own transforms (`dataset.strength_weaker`, `strength_keep_prob`,
`strength_stronger`) are applied to the whole chromosome at a grid of shifts u, and the result is
compared with the real fitted libraries of the same assay:

  contrast_log2        log2(mean rate in the top 1% of 1 kb blocks of the leave-one-cell-out
                       training average of the assay / mean rate in its bottom half), as the
                       synthetic-libraries lead's libstats.py
  q99_over_mean1k, q999_over_mean1k   peak heights: quantiles of the 1 kb count over its mean
  top1_share1k         share of the reads in the top 1% of 1 kb blocks
  median_over_mean1k   the level of the background
  ks1k                 median Kolmogorov-Smirnov distance of the mean-1 1 kb count distribution to
                       up to 8 real libraries of the assay (count histogram)

    python guard.py --tables T --mask M.h5 --stats S.tsv --average-h5 A.h5 --out D [--per-assay 12]

Writes D/guard_real.tsv (one row per real library) and D/guard_draws.tsv (one row per library
and shift). The functions `read_blocks`-style pooling, `stats`, `contrast` and `ks` follow
cruxvault/results/t434/leads/synthetic-libraries/libstats.py (branch
exp/t434-lead-synthetic-libraries) so that the numbers are comparable with its table 4c.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np

CHROMS = ("chr1", "chr8", "chr21")
POOL = 40
CONTROL = "chipseq-control"
U_GRID = (-1.0, -0.75, -0.5, -0.25, 0.25, 0.5, 0.75, 1.0)


def top_share(flat, q):
    n = flat.shape[0]
    k = max(1, int(round(q * n)))
    part = np.partition(flat, n - k)
    return float(part[n - k:].sum() / max(flat.sum(), 1e-12)), float(part[n - k])


def stats(x1):
    m1 = x1.mean()
    s1, q99 = top_share(x1, 0.01)
    _, q999 = top_share(x1, 0.001)
    return {"reads_pilot": float(x1.sum()), "top1_share1k": s1,
            "q99_over_mean1k": q99 / max(m1, 1e-12), "q999_over_mean1k": q999 / max(m1, 1e-12),
            "median_over_mean1k": float(np.median(x1) / max(m1, 1e-12))}


def contrast(z, A):
    hi = A >= np.quantile(A, 0.99)
    lo = A <= np.median(A)
    pk, bg = float(z[hi].mean()), float(z[lo].mean())
    return math.log2(max(pk, 1e-9) / max(bg, 1e-9))


def ks(a, b, grid):
    return float(np.max(np.abs(np.searchsorted(np.sort(a), grid, side="right") / a.shape[0]
                               - np.searchsorted(np.sort(b), grid, side="right") / b.shape[0])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kit", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--mask", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--average-h5", required=True)
    ap.add_argument("--defective", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--per-assay", type=int, default=12)
    ap.add_argument("--min-libs", type=int, default=4)
    a = ap.parse_args()
    sys.path.insert(0, str(Path(a.kit) / "tools"))
    from minicandi import dataset as D
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    head, srow = D.read_strength_stats(a.stats)
    crm = float(head["control_rate_mean"])
    smooth = int(D.STRENGTH_DEFAULTS["smooth_bins"])
    bad = {r["measurement_id"] for r in csv.DictReader(open(a.defective), delimiter="\t")}
    rows = [r for r in csv.DictReader(open(Path(a.tables) / "measurements.tsv"), delimiter="\t")
            if r["in_eic"] == "train" and r["assay"] != CONTROL
            and r["measurement_id"].endswith(".pooled.uniform.base")
            and r["measurement_id"] not in bad]
    valid, vblock, ctl = {}, {}, {}
    with h5py.File(a.mask, "r") as f, h5py.File(a.average_h5, "r") as fa:
        g = fa[CONTROL]
        nc = int(g.attrs["n_cells"])
        for c in CHROMS:
            m = np.asarray(f[c][:]).astype(bool)
            n = m.shape[0] // POOL * POOL
            valid[c] = n
            vblock[c] = m[:n].reshape(-1, POOL).all(1)
            x = np.zeros(n, np.float64)
            e = min(n, g[c].shape[0])
            x[:e] = g[c][:e]
            ctl[c] = x / nc / crm                    # background shape, genome mean 1

    def read(row, which):
        p = Path(row["counts_path"][3:])
        if which != "counts":
            p = p.parent / f"{which}.h5"
        o = {}
        with h5py.File(p, "r") as f:
            for c in CHROMS:
                x = np.zeros(valid[c], np.int64)
                e = min(valid[c], f[c].shape[0])
                x[:e] = f[c][:e]
                o[c] = x
        return o

    def blocks(per_chrom):
        return np.concatenate([per_chrom[c].reshape(-1, POOL).sum(1)[vblock[c]]
                               for c in CHROMS]).astype(np.float64)

    t0 = time.time()
    Z, S = {}, {}
    for i, r in enumerate(rows):
        x1 = blocks(read(r, "counts"))
        S[r["measurement_id"]] = stats(x1)
        Z[r["measurement_id"]] = (x1 / max(x1.mean(), 1e-12)).astype(np.float32)
        if i % 25 == 0:
            print(f"[real] {i} of {len(rows)} {time.time() - t0:.0f} s", flush=True)
    by = defaultdict(list)
    for r in rows:
        by[r["assay"]].append(r)

    def average(assay, cell):
        ms = [r["measurement_id"] for r in by[assay] if r["cell"] != cell]
        return np.mean([Z[m] for m in ms], axis=0, dtype=np.float64) if ms else None

    rng = np.random.default_rng(434)
    real, draws = [], []
    for assay, libs in sorted(by.items()):
        if len(libs) < a.min_libs:
            continue
        for r in libs:
            m = r["measurement_id"]
            A = average(assay, r["cell"])
            others = [o["measurement_id"] for o in libs if o["cell"] != r["cell"]]
            oth = list(rng.choice(others, min(8, len(others)), replace=False))
            grid = np.quantile(np.concatenate([Z[o] for o in oth]), np.linspace(0.5, 0.9995, 60))
            z = Z[m].astype(np.float64)
            real.append({"measurement_id": m, "assay": assay, "group": D.strength_group(assay),
                         "cell": r["cell"], **S[m], "contrast_log2": contrast(z, A),
                         "ks1k": float(np.median([ks(z, Z[o], grid) for o in oth]))})
        pick = sorted(libs, key=lambda r: r["measurement_id"])
        pick = pick[:: max(1, len(pick) // a.per_assay)][: a.per_assay]
        for r in pick:
            m = r["measurement_id"]
            st = srow[m]
            A = average(assay, r["cell"])
            others = [o["measurement_id"] for o in libs if o["cell"] != r["cell"]]
            oth = list(rng.choice(others, min(8, len(others)), replace=False))
            grid = np.quantile(np.concatenate([Z[o] for o in oth]), np.linspace(0.5, 0.9995, 60))
            cnt, pr1, pr2 = read(r, "counts"), read(r, "pr1"), read(r, "pr2")
            c0 = contrast(Z[m].astype(np.float64), A)
            x2 = blocks(pr2)
            c2 = contrast(x2 / max(x2.mean(), 1e-12), A)
            for u in U_GRID:
                if u < 0:
                    share = min(D.STRENGTH_DEFAULTS["share_per_log2"] * -u, 0.95)
                    y = {c: D.strength_weaker(cnt[c], share, st["mean_counts"] * ctl[c], rng)
                         for c in CHROMS}
                    ref, kept_tab = c0, 1.0
                else:
                    e = D.STRENGTH_DEFAULTS["exponent_per_log2"] * u
                    y = {c: D.strength_stronger(pr2[c], D.strength_keep_prob(
                        pr1[c], st["q99_pr1"], st["mean_pr1"], e, smooth), rng) for c in CHROMS}
                    ref, kept_tab = c2, D.strength_kept_share(st, e)
                x1 = blocks(y)
                z = x1 / max(x1.mean(), 1e-12)
                cc = contrast(z, A)
                base_tot = float(blocks(cnt).sum() if u < 0 else x2.sum())
                draws.append({"measurement_id": m, "assay": assay,
                              "group": D.strength_group(assay), "cell": r["cell"], "u": u,
                              **stats(x1), "contrast_log2": cc, "contrast_real": c0,
                              "contrast_shift": cc - ref,
                              "total_over_source": float(x1.sum()) / max(base_tot, 1e-12),
                              "kept_share_table": kept_tab,
                              "ks1k": float(np.median([ks(z, Z[o], grid) for o in oth]))})
            print(f"[draws] {assay} {m} {time.time() - t0:.0f} s", flush=True)
    for name, rs in (("guard_real.tsv", real), ("guard_draws.tsv", draws)):
        cols = list(rs[0])
        with open(out / name, "w") as f:
            f.write("\t".join(cols) + "\n")
            for d in rs:
                f.write("\t".join(f"{d[k]:.6g}" if isinstance(d[k], float) else str(d[k])
                                  for k in cols) + "\n")
    print(f"[done] {len(real)} real, {len(draws)} draws, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
