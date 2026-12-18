"""Aggregate the nearest-training-cell-type test (nearest.py) beside the headroom tables.

    python nearest_analyze.py <dir with nearest_M*.tsv>
        -> nearest_per_target.tsv, nearest_per_assay.tsv, nearest_check.tsv

Per validation experiment, scale and measure (Pearson, Spearman, squared error against the truth):
  nearest1        the same assay in the nearest training cell type (first of nearest_targets.tsv)
  nearest_mean    per-bin mean over the nearest training cell types (5, or all listed when fewer)
  best_single     the best single training cell type, chosen WITH HINDSIGHT on the truth, per scale
                  and measure: an upper bound of what a choice of one cell type can give, not a method
  median_single   the median over all single training cell types
  average         the plain average over all training cell types (per_target.tsv, headroom.py)
  model, blend025, ceiling (mse: floor)   from per_target.tsv
Gap share = (ceiling - score) / (ceiling - average); for squared error (score - floor) / (average -
floor). Per-assay rows take the share of the means over the assay's experiments, and the lowest
and highest per-experiment share. n_single_beat_average counts the single training cell types that
score better than the plain average, summed over the assay's experiments.
nearest_check.tsv: average_all recomputed by nearest.py against headroom.py's average (must agree).
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SCALES = ["25bp", "200bp", "1kb", "5kb"]
MEAS = ["pearson", "spearman", "mse"]
WHO = ["nearest1", "nearest_mean", "best_single", "median_single", "average", "model", "blend025"]
f = float


def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})


def share(c, s, a, m):
    d = (a - c) if m == "mse" else (c - a)
    return ((s - c) if m == "mse" else (c - s)) / d if d > 1e-9 else float("nan")


def main(d):
    raw = defaultdict(dict)
    for p in sorted(Path(d).glob("nearest_M*.tsv")):
        for r in csv.DictReader(open(p), delimiter="\t"):
            raw[(r["track"], r["scale"])][r["source"]] = r
    near = {r["track"]: r["nearest_cells"].split(",")
            for r in csv.DictReader(open(HERE / "nearest_targets.tsv"), delimiter="\t")}
    head = {(r["track"], r["scale"]): r for r in csv.DictReader(open(HERE / "per_target.tsv"), delimiter="\t")}
    recs, check = [], []
    for (t, sc), S in sorted(raw.items(), key=lambda kv: (kv[0][0], SCALES.index(kv[0][1]))):
        h = head[(t, sc)]
        cells = [s for s in S if s.startswith("C")]
        for m in MEAS:
            best = min if m == "mse" else max
            vals = {c: f(S[c][m]) for c in cells}
            bc = best(vals, key=vals.get)
            c = f(h["mse_floor"]) if m == "mse" else f(h[f"ceil_{m}"])
            rec = dict(track=t, assay=h["assay"], group=h["group"], scale=sc, measure=m,
                       n_training_cells=len(cells), n_nearest=len(near[t]), ceiling=c,
                       nearest1=vals[near[t][0]], nearest_mean=f(S["nearest_mean"][m]),
                       best_single=vals[bc], median_single=float(np.median(list(vals.values()))),
                       average=f(h[f"average_{m}"]), model=f(h[f"model_{m}"]), blend025=f(h[f"blend025_{m}"]),
                       nearest1_cell=near[t][0], best_single_cell=bc,
                       best_single_position_in_nearest=(near[t].index(bc) + 1 if bc in near[t] else 0))
            a = rec["average"]
            rec["n_single_beat_average"] = sum((v < a) if m == "mse" else (v > a) for v in vals.values())
            for w in WHO:
                rec[f"gapshare_{w}"] = share(c, rec[w], a, m)
            recs.append(rec)
            check.append(dict(track=t, scale=sc, measure=m, average_headroom=a,
                              average_all_nearest=f(S["average_all"][m]),
                              abs_diff=abs(a - f(S["average_all"][m]))))
    write(HERE / "nearest_per_target.tsv", recs)
    write(HERE / "nearest_check.tsv", check)
    by = defaultdict(list)
    for r in recs:
        by[(r["assay"], r["scale"], r["measure"])].append(r)
        if r["group"] == "sharp active":
            by[("sharp active marks", r["scale"], r["measure"])].append(r)
    out = []
    for (a, sc, m), rs in by.items():
        row = dict(assay=a, scale=sc, measure=m, n_experiments=len(rs),
                   n_training_cells=rs[0]["n_training_cells"] if a != "sharp active marks" else "",
                   ceiling=float(np.mean([r["ceiling"] for r in rs])))
        for w in WHO:
            row[w] = float(np.mean([r[w] for r in rs]))
        for w in WHO:
            per = [r[f"gapshare_{w}"] for r in rs]
            row[f"gapshare_{w}"] = share(row["ceiling"], row[w], row["average"], m)
            row[f"gapshare_{w}_min"], row[f"gapshare_{w}_max"] = float(np.nanmin(per)), float(np.nanmax(per))
        row["n_single_beat_average"] = sum(r["n_single_beat_average"] for r in rs)
        row["n_single_total"] = sum(r["n_training_cells"] for r in rs)
        row["n_experiments_best_single_beats_average"] = sum(
            (r["best_single"] < r["average"]) if m == "mse" else (r["best_single"] > r["average"]) for r in rs)
        row["n_experiments_best_single_beats_model"] = sum(
            (r["best_single"] < r["model"]) if m == "mse" else (r["best_single"] > r["model"]) for r in rs)
        row["n_experiments_best_single_in_nearest"] = sum(r["best_single_position_in_nearest"] > 0 for r in rs)
        out.append(row)
    order = ["H3K9me3", "H3K27me3", "H3K36me3", "H4K20me1", "H3K4me1", "H3K4me3", "H3K27ac", "H3K4me2",
             "H3K9ac", "sharp active marks"]
    out.sort(key=lambda r: (order.index(r["assay"]), SCALES.index(r["scale"]), MEAS.index(r["measure"])))
    write(HERE / "nearest_per_assay.tsv", out)
    print(len(recs) // 12, "experiments; max |average difference|", max(r["abs_diff"] for r in check))


if __name__ == "__main__":
    main(sys.argv[1])
