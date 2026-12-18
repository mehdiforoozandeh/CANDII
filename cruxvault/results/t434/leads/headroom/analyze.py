"""Aggregate the per-target headroom tables (headroom.py) into the per-mark and per-group tables.

    python analyze.py <dir with headroom_*.tsv>      -> per_target.tsv, per_assay.tsv, per_group.tsv

Ceiling definitions, per target and scale (half = a pseudoreplicate half scaled to full depth):
  r_hh            Pearson (or Spearman) of half 1 against half 2
  reliability     Spearman-Brown projection to the full read count, 2 r_hh / (1 + r_hh)
  ceiling         sqrt(reliability): the expected correlation of a noise-free prediction with one
                  full-depth measurement of the same reads (classical test theory). Read-sampling
                  noise only; it does not include the difference between our reprocessing and the
                  organizers' processing.
  mse_floor       mean((half1 - half2)^2) / 4: the full-depth sampling-noise variance, i.e. the
                  squared error of a noise-free prediction (each scaled half carries twice the
                  full-depth noise variance, and the difference of two halves carries four times).
  ceiling_full    ceiling x Pearson (Spearman) of our full observed track against the truth. It adds
                  the difference between our reprocessing of the reads and the organizers'
                  processing, under the assumption that the two errors are independent. It is a
                  conservative (low) ceiling: our full track and the truth share the same reads.
  floor_full      mse_floor + squared error of our full observed track against the truth. NOT a
                  valid floor and never used for a gap share: our rendering of the observed reads
                  misses the truth's scale on sharp marks and DNase-seq, so the model beats it.
Gap share = (ceiling - ours) / (ceiling - average) for correlations, and
            (ours - floor) / (average - floor) for squared error. 0 = at the ceiling; 1 = no better
            than the plain average; > 1 = worse than the plain average.
"""
from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

SCALES = ["25bp", "200bp", "1kb", "5kb"]
BROAD5 = ["H3K9me3", "H3K27me3", "H3K36me3", "H4K20me1", "H3K4me1"]
SHARP = ["H3K4me3", "H3K27ac", "H3K4me2", "H3K9ac"]


def fl(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def mgroup(assay, group):
    if assay in ("H3K9me3", "H3K27me3"):
        return "repressive"
    if assay in ("H3K4me1", "H3K36me3", "H3K79me1", "H3K79me2", "H4K20me1"):
        return "broad active"
    if assay in SHARP:
        return "sharp active"
    if assay == "DNase-seq":
        return "accessibility"
    return "other acetylation and H2A.Z"


def per_target(rows):
    by = defaultdict(dict)
    for r in rows:
        by[(r["track"], r["scale"])][r["pair"]] = r
    out = []
    for (t, sc), P in sorted(by.items()):
        hh = P["half1_vs_half2"]
        a = next(iter(P.values()))
        rec = dict(track=t, assay=a["assay"], group=mgroup(a["assay"], a["group"]), scale=sc)
        for m in ("pearson", "spearman"):
            r = fl(hh[m])
            rel = 2 * r / (1 + r) if r > -1 else float("nan")
            rec[f"hh_{m}"] = r
            rec[f"ceil_{m}"] = math.sqrt(rel) if rel > 0 else 0.0
        rec["mse_floor"] = fl(hh["mse"]) / 4.0
        for k in ("model", "blend025", "average", "observed", "half1"):
            p = P[f"{k}_vs_truth"]
            for m in ("pearson", "spearman", "mse"):
                rec[f"{k}_{m}"] = fl(p[m])
        for m in ("pearson", "spearman"):
            rec[f"ceilfull_{m}"] = rec[f"ceil_{m}"] * max(rec[f"observed_{m}"], 0.0)
        rec["floorfull_mse"] = rec["mse_floor"] + rec["observed_mse"]
        rec["var_truth"] = fl(P["model_vs_truth"]["var_ref"])
        out.append(rec)
    return out


def gap_share(rec, who, m, kind=""):
    if m == "mse":
        if kind:   # floorfull is not a floor: our own reads, rendered by us, miss the truth's scale
            return float("nan")
        f = rec["mse_floor"]
        o, a = rec[f"{who}_mse"], rec["average_mse"]
        return (o - f) / (a - f) if a - f > 0 else float("nan")
    c, o, a = rec[f"ceil{kind}_{m}"], rec[f"{who}_{m}"], rec[f"average_{m}"]
    return (c - o) / (c - a) if c - a > 1e-9 else float("nan")


def summarize(recs, key):
    groups = defaultdict(list)
    for r in recs:
        groups[(r[key], r["scale"])].append(r)
    out = []
    for (g, sc), rs in groups.items():
        row = {key: g, "scale": sc, "n_targets": len(rs)}
        cols = [c for c in rs[0] if isinstance(rs[0][c], float)]
        for c in cols:
            row[c] = float(np.nanmean([r[c] for r in rs]))
        for who in ("model", "blend025"):
            for m in ("pearson", "spearman", "mse"):
                # share of the mean values (not the mean of per-target shares)
                row[f"gapshare_{who}_{m}"] = gap_share(row, who, m)
                row[f"gapsharefull_{who}_{m}"] = gap_share(row, who, m, "full")
        out.append(row)
    order = {s: i for i, s in enumerate(SCALES)}
    return sorted(out, key=lambda r: (str(r[key]), order[r["scale"]]))


def write(path, rows):
    cols = list(rows[0].keys())
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})


def main(d):
    d = Path(d)
    rows = []
    for f in sorted(d.glob("headroom_C*.tsv")):
        rows += list(csv.DictReader(open(f), delimiter="\t"))
    recs = per_target(rows)
    here = Path(__file__).resolve().parent
    for r in recs:
        for who in ("model", "blend025"):
            for m in ("pearson", "spearman", "mse"):
                r[f"gapshare_{who}_{m}"] = gap_share(r, who, m)
                r[f"gapsharefull_{who}_{m}"] = gap_share(r, who, m, "full")
    write(here / "per_target.tsv", recs)
    write(here / "per_assay.tsv", summarize(recs, "assay"))
    write(here / "per_group.tsv", summarize(recs, "group"))
    print(f"{len(set(r['track'] for r in recs))} targets")


if __name__ == "__main__":
    main(sys.argv[1])
