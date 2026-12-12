#!/usr/bin/env python3
"""Per-assay medians of all23 mse / gwcorr / gwspear from <out>/scores/<board>_<exp>.tsv (complete per
experiment, unlike a board TSV collected before late scores were copied in).
  python scores_medians.py raw=<dir> frag20m=<dir> selfdepth=<dir>  -> stdout TSV"""
import csv, statistics as st, sys
from collections import defaultdict
from pathlib import Path
arms = [a.split("=", 1) for a in sys.argv[1:]]
print("board\tassay\tn\tmeasure\t" + "\t".join(a for a, _ in arms))
for board in ("moesm2", "moesm4"):
    v = {}
    for a, d in arms:
        x = defaultdict(list)
        for f in sorted(Path(d, "scores").glob(f"{board}_C*M*.tsv")):
            r = [r for r in csv.DictReader(open(f), delimiter="\t") if r["chrom_set"] == "all23"][0]
            for m in ("mse", "gwcorr", "gwspear"):
                x[(r["assay"], m)].append(float(r[m])); x[("all", m)].append(float(r[m]))
        v[a] = x
    for k in sorted(v[arms[0][0]]):
        print(f"{board}\t{k[0]}\t" + "/".join(str(len(v[a][k])) for a, _ in arms) + f"\tmedian_{k[1]}\t"
              + "\t".join(f"{st.median(v[a][k]):.4g}" for a, _ in arms))
