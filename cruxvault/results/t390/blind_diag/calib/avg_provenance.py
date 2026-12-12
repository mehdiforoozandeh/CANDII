#!/usr/bin/env python3
"""Is AVG/<exp>.bigwig the challenge's Average (team 100), built from training tracks? (Nibi)

  python avg_provenance.py <code root> <out tsv> <exp> [<exp> ...]
On chr21 (25 bp grid, eic_score.bin_bigwig), compares the Average track with the per-bin mean of
(a) the round-1 training bigWigs of the same assay and (b) training plus validation bigWigs:
max |diff| and Pearson. Reads Synapse copies at SYN; no truth is read.
"""
import csv
import sys
from pathlib import Path

import numpy as np

code, outp, exps = sys.argv[1], sys.argv[2], sys.argv[3:]
sys.path.insert(0, f"{code}/tools/eic_entry")
import score_entry as SE  # noqa: E402
E = SE.E
SYN = Path("/scratch/maxwl/epi_imputation/data/synapse")
AVG = Path("/project/def-maxwl/mforooz/EIC_REPRO/inputs/average_test")
C = ["chr21"]
rows = []
for exp in exps:
    a = E.bin_bigwig(str(AVG / f"{exp}.bigwig"), C)["chr21"].astype(np.float64)
    tr = sorted((SYN / "training_data").glob(f"C*{exp[3:]}.bigwig"))
    va = sorted((SYN / "validation_data").glob(f"C*{exp[3:]}.bigwig"))
    ys = {p.name: E.bin_bigwig(str(p), C)["chr21"].astype(np.float64) for p in tr + va}
    for name, members in (("training", tr), ("training_plus_validation", tr + va)):
        L = min(len(a), *(len(ys[p.name]) for p in members))
        mean = np.mean([ys[p.name][:L] for p in members], axis=0)
        d = np.abs(mean - a[:L])
        rows.append([exp, name, len(members), f"{d.max():.6g}", f"{np.median(d):.6g}",
                     f"{np.corrcoef(mean, a[:L])[0, 1]:.8f}"])
        print(rows[-1], flush=True)
with open(outp, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "members", "n_members", "max_abs_diff_chr21", "median_abs_diff_chr21",
                "pearson_chr21"])
    w.writerows(rows)
