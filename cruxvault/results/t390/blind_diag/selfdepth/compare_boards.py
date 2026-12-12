#!/usr/bin/env python3
"""Per-assay medians of gwcorr / gwspear / mse and the mean combined rank, three boards side by side.

  python compare_boards.py <dir with {selfdepth,raw,frag20m}_board_{moesm2,moesm4}.tsv> -> stdout (TSV)
Assay = the experiment id's M## part (M01 ATAC-seq, M02 DNase-seq, M16 H3K4me3 ... as in BOARDS.md).
"""
import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

d = Path(sys.argv[1])
arms = ("raw", "frag20m", "selfdepth")
print("board\tassay\tn\tmeasure\t" + "\t".join(arms))
for board in ("moesm2", "moesm4"):
    v = {}
    for a in arms:
        rows = list(csv.DictReader(open(d / f"{a}_board_{board}.tsv"), delimiter="\t"))
        x = defaultdict(list)
        for r in rows:
            if r["measure"] in ("gwcorr", "gwspear", "mse", "combined_rank") and r["value"]:
                x[(r["experiment"][3:], r["measure"])].append(float(r["value"]))
                x[("all", r["measure"])].append(float(r["value"]))
        v[a] = x
    keys = sorted(set(k for a in arms for k in v[a]))
    for k in keys:
        if k[1] == "combined_rank":
            f = st.mean
            if k[0] != "all":
                continue
            meas = "mean_combined_rank"
        else:
            f, meas = st.median, "median_" + k[1]
        print(f"{board}\t{k[0]}\t{len(v['selfdepth'][k])}\t{meas}\t"
              + "\t".join(f"{f(v[a][k]):.4g}" if v[a][k] else "" for a in arms))
