"""Headline table of the headroom lead, from per_target.tsv (analyze.py) and board_check.tsv.

    python summary.py      -> headline.tsv (one row per mark or mark group, scale and measure)

Columns: ceiling (floor for squared error) from the pseudoreplicate halves; half_vs_half, the raw
agreement of the two halves with no projection to full depth (a conservative lower bound of the
ceiling for correlations); ceiling_with_processing = ceiling x (our full track against the truth),
for correlations only; the model, the blend at model share 0.25 and the plain average against the
truth; gap = ceiling - model (model - floor for squared error); gap share = gap / (distance from
the plain average to the ceiling), from the means over the mark's experiments, with the lowest and
highest per-experiment value beside it; best_other_entry = mean over the mark's experiments of the
best of the 10 other entries on the genome-wide board (25 bp rows only).
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROWS = ["H3K9me3", "H3K27me3", "H3K36me3", "H4K20me1", "H3K4me1", "sharp active", "accessibility"]
SCALES = ["25bp", "200bp", "1kb", "5kb"]
f = float


def main():
    T = list(csv.DictReader(open(HERE / "per_target.tsv"), delimiter="\t"))
    B = {r["track"]: r for r in csv.DictReader(open(HERE / "board_check.tsv"), delimiter="\t")}
    out = []
    for name in ROWS:
        for sc in SCALES:
            rs = [r for r in T if r["scale"] == sc and name in (r["assay"], r["group"])]
            mean = lambda k: float(np.mean([f(r[k]) for r in rs]))
            for m in ("pearson", "spearman", "mse"):
                c = mean("mse_floor") if m == "mse" else mean(f"ceil_{m}")
                mo, bl, av = mean(f"model_{m}"), mean(f"blend025_{m}"), mean(f"average_{m}")
                sg = -1.0 if m == "mse" else 1.0
                per = [f(r[f"gapshare_model_{m}"]) for r in rs]
                perb = [f(r[f"gapshare_blend025_{m}"]) for r in rs]
                rec = dict(mark=name, scale=sc, measure=m, n_experiments=len(rs),
                           ceiling=c,
                           half_vs_half=float("nan") if m == "mse" else mean(f"hh_{m}"),
                           ceiling_with_processing=float("nan") if m == "mse" else mean(f"ceilfull_{m}"),
                           model=mo, blend025=bl, average=av,
                           gap_model=sg * (c - mo), gap_blend025=sg * (c - bl),
                           gapshare_model=(c - mo) / (c - av), gapshare_model_min=min(per), gapshare_model_max=max(per),
                           gapshare_blend025=(c - bl) / (c - av), gapshare_blend025_min=min(perb), gapshare_blend025_max=max(perb),
                           best_other_entry=float(np.mean([f(B[r["track"]][f"best_other_entry_{m}"]) for r in rs]))
                           if sc == "25bp" else float("nan"))
                out.append(rec)
    with open(HERE / "headline.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in out:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
    return out


if __name__ == "__main__":
    for r in main():
        if r["measure"] != "mse" and r["scale"] in ("25bp", "1kb", "5kb") or r["measure"] == "mse" and r["scale"] in ("25bp", "5kb"):
            print(" | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r.values()))
