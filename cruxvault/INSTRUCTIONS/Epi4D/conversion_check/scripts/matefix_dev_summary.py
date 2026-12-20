"""Mate fix, step 2: pool the design-development tables (matefix_dev.py) into one table and a per-candidate summary.

usage: matefix_dev_summary.py DEVDIR OUT_PAIRS.tsv OUT_SUMMARY.tsv
Per candidate and track: the median over pairs of nMSE over the floor, of the background variance/mean ratio, of the
odd and zero shares minus those of the reference (1,000-bin windows), of the strand accuracy (track 2), the largest
nMSE over the floor, and the number of pairs that meet both deciding rows of the frozen rule on these chromosomes.
"""
import glob
import sys

import pandas as pd

devdir, out_pairs, out_sum = sys.argv[1:4]
D = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{devdir}/*.dev.tsv"))], ignore_index=True)
ref = D[D.track == "ref"].set_index("srx")
D = D[D.track.isin(["t2", "t3"])].copy()
for k in ("odd_w1000", "zero_w1000", "odd_w100", "zero_w100"):
    D[f"{k}_minus_ref"] = D[k] - D.srx.map(ref[k])
D["ok"] = (D.x_floor <= 1) & D.bg_varmean_ratio.between(0.8, 1.4)
D.to_csv(out_pairs, sep="\t", index=False, float_format="%.4g")
S = D.groupby(["track", "cand"]).agg(n=("srx", "count"), x_floor_median=("x_floor", "median"), x_floor_max=("x_floor", "max"),
                                     bg_median=("bg_varmean_ratio", "median"), bg_min=("bg_varmean_ratio", "min"),
                                     odd_minus_ref=("odd_w1000_minus_ref", "median"),
                                     zero_minus_ref=("zero_w1000_minus_ref", "median"),
                                     strand_acc=("strand_acc", "median"), pairs_ok=("ok", "sum")).reset_index()
S.to_csv(out_sum, sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 220)
print(S.round(3).to_string())
