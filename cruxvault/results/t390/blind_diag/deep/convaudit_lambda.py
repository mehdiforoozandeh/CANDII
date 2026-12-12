#!/usr/bin/env python3
"""Board lambda_bg (d * depth_reads / 2.7e9, from score_raw/covariates.tsv) vs the 2019 truth's ladder lambda_bg
(Max s23 output/blind_depth/depth_compare.tsv), and the board frag_len vs ENCODE's d_xcor.
Usage: convaudit_lambda.py <covariates.tsv> <depth_compare.tsv> <out.tsv>"""
import csv, sys
cov = {r["track"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
dc = {r["track"]: r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
with open(sys.argv[3], "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["track", "assay", "route", "depth_reads", "frag_len", "d_xcor", "lambda_bg_board", "lambda_bg_truth",
                "ratio_board_over_truth", "N_truth_reads", "ladder_share", "n_rungs"])
    for t, r in sorted(cov.items()):
        m = dc[t]; d = float(r["frag_len"]); N = float(r["depth_reads"]); lt = float(m["lambda_bg"])
        w.writerow([t, m["assay"], r["route"], f"{N:.0f}", f"{d:g}", m["d_xcor"], f"{d * N / 2.7e9:.4f}", f"{lt:.5f}",
                    f"{d * N / 2.7e9 / lt:.3f}", f"{lt * 2.7e9 / d:.0f}", m["ladder_share"], m["n_rungs"]])
