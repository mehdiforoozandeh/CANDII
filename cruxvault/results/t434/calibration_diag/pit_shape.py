#!/usr/bin/env python
"""Shape of the scorer's own PIT curves (no per-bin data): direction of the miscalibration.

Reads the `suffstats.npz` a scoring wrote (`pit/<regime>/<target>/<stratum>` = the 21-point
non-randomized PIT curve F_bar(u), then the bin count) and a score file for each target's assay,
cell type and depth. For D(u) = F_bar(u) - u on the 19 interior grid points it writes

  pit_dev        mean |D(u)| over all 21 points (the board's PIT deviation)
  shift          -mean D(u): > 0 when the counts sit HIGH in the predicted distribution (the
                 predicted distribution is located too low), < 0 when they sit low
  narrowness     mean over u < 0.5 of D(u) minus mean over u > 0.5 of D(u), halved: > 0 when both
                 tails hold too many counts (predicted spread too narrow, U-shaped PIT histogram),
                 < 0 when the predicted spread is too wide (hump-shaped histogram)
  cover50/90     F_bar(0.75) - F_bar(0.25) and F_bar(0.95) - F_bar(0.05): the share of counts in
                 the central 50% / 90% of the randomized PIT (0.50 / 0.90 when calibrated)

    python pit_shape.py --scores S.json --suff name=suffstats.npz [...] --out DIR
"""
import argparse
import json
from pathlib import Path

import numpy as np

REGIME = "leave_one_assay_out"
U = np.linspace(0.0, 1.0, 21)


def shape(fb):
    d = fb - U
    lo, hi = (U > 0) & (U < 0.5), (U > 0.5) & (U < 1)
    return [float(np.mean(np.abs(d))), float(-d[1:-1].mean()),
            float(0.5 * (d[lo].mean() - d[hi].mean())), float(fb[15] - fb[5]),
            float(fb[19] - fb[1])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True)
    ap.add_argument("--suff", action="append", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sc = json.loads(Path(a.scores).read_text())
    info = sc["specific_variance_recovered_above_noise"]["counts_log1p"]["per_target"]
    cols = ["pit_dev", "shift", "narrowness", "cover50", "cover90"]
    rows_t, rows_g = [], []
    for item in a.suff:
        name, path = item.split("=", 1)
        z = np.load(path)
        acc = {}
        for k in z.files:
            p = k.split("/")
            if p[0] != "pit" or p[1] != REGIME:
                continue
            tgt, st = p[2], p[3]
            v = np.asarray(z[k], np.float64)
            fb, n = v[:21], float(v[21])
            i = info[tgt]
            if st == "__pooled__":
                rows_t.append([tgt, i["assay"], i["cell"], i["depth_reads"], name, n] + shape(fb))
            for g in ("ALL_BINS", "assay:" + i["assay"]):
                s = acc.setdefault((g, st), [np.zeros(21), 0.0])
                s[0] += fb * n
                s[1] += n
        for (g, st), (s, n) in sorted(acc.items()):
            rows_g.append([name, g, st, n] + shape(s / n))
        # the board's headline macro: the mean over the HEADLINE assays (the score file's
        # `per_assay` keys) of the per-assay pooled value; and the same over all assays
        head = {"assay:" + x for x in sc["pit_deviation_pooled"]["per_assay"]}
        for st in sorted({k[1] for k in acc}):
            per = {g: shape(s / n) for (g, t), (s, n) in acc.items() if t == st and g != "ALL_BINS"}
            rows_g.append([name, "MACRO_HEADLINE_ASSAYS", st, len(head & set(per))]
                          + list(np.mean([v for g, v in per.items() if g in head], 0)))
            rows_g.append([name, "MACRO_ALL_ASSAYS", st, len(per)]
                          + list(np.mean(list(per.values()), 0)))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    f = lambda x: x if isinstance(x, str) else f"{x:.6g}"  # noqa: E731
    with open(out / "pit_shape_per_target.tsv", "w") as fh:
        fh.write("\t".join(["target", "assay", "cell", "depth_reads", "store", "N"] + cols) + "\n")
        for r in sorted(rows_t, key=lambda r: (r[1], r[0], r[4])):
            fh.write("\t".join(f(x) for x in r) + "\n")
    with open(out / "pit_shape_by_group.tsv", "w") as fh:
        fh.write("\t".join(["store", "group", "region_stratum", "N_or_n_assays"] + cols) + "\n")
        for r in rows_g:
            fh.write("\t".join(f(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
