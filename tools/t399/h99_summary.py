#!/usr/bin/env python3
"""t399: medians over blind targets x chromosomes (chr21, chr9) of the h99 measures in
blind_vs_avg.tsv files.  python tools/t399/h99_summary.py <name=path>... > h99_summary.tsv"""
import csv
import statistics as st
import sys

MS = ["slope_logpred_on_logavg", "pred_over_obs", "top1obs_pred_over_obs", "top01obs_pred_over_obs",
      "pred_over_avg", "obs_over_avg", "r_pred_obs", "rlog_pred_obs", "rlog_avg_obs"]
print("\t".join(["model", "n_rows"] + MS))
for arg in sys.argv[1:]:
    name, path = arg.split("=", 1)
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    print("\t".join([name, str(len(rows))] + [f"{st.median(float(r[m]) for r in rows):.4f}" for m in MS]))
