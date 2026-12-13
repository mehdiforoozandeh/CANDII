#!/usr/bin/env python3
"""Tables for CALIB.md from the board files copied into boards/<scoring>/ (Nibi board folders).

  python3 calib_report.py [boards dir]  -> stdout (markdown) and calib_summary.tsv, calib_assay.tsv
Position and median nMSE: board_stats.tsv (all_published scope). Mean combined rank: mean of the 51
combined_rank rows of board_<board>.tsv. Per-assay medians: the all23 value rows of board_<board>.tsv.
"""
import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

B = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "boards"
ORDER = ["raw", "avgq", "valiso", "frag20m", "avgq_frag20m"]
ASSAY = {"M01": "ATAC-seq", "M02": "DNase-seq", "M16": "H3K27ac", "M17": "H3K27me3",
         "M18": "H3K36me3", "M20": "H3K4me1", "M22": "H3K4me3", "M29": "H3K9me3"}


def rd(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


summ, assay_rows = [], []
for s in [x for x in ORDER if (B / x).is_dir()]:
    bs = rd(B / s / "board_stats.tsv")
    for board in ("moesm2", "moesm4"):
        pos = [r for r in bs if r["board"] == board and r["scope"] == "all_published"][0]
        nm = [r for r in bs if r["board"] == board and r["scope"] == "median_nmse"][0]
        rows = rd(B / s / f"board_{board}.tsv")
        cr = [float(r["value"]) for r in rows if r["measure"] == "combined_rank"]
        summ.append([s, board, pos["position"], pos["n_teams"], f"{st.mean(cr):.2f}", len(cr),
                     f"{float(nm['position']):.3f}", nm["note_or_unscored"],
                     sum(c <= 3 for c in cr), sum(c >= 10 for c in cr)])
        by = defaultdict(lambda: defaultdict(list))
        for r in rows:
            if r["measure"] in ("gwcorr", "gwspear", "mse"):
                by[r["experiment"][3:]][r["measure"]].append(float(r["value"]))
        for a in sorted(by):
            assay_rows.append([s, board, ASSAY[a], len(by[a]["gwcorr"])]
                              + [f"{st.median(by[a][m]):.4g}" for m in ("gwcorr", "gwspear", "mse")])

hdr = ["scoring", "board", "position", "n_teams", "mean_combined_rank", "n_exp", "median_nmse",
       "nmse_note", "combined_rank_le3", "combined_rank_ge10"]
ahdr = ["scoring", "board", "assay", "n_exp", "median_gwcorr", "median_gwspear", "median_mse"]
for name, h, rows in (("calib_summary.tsv", hdr, summ), ("calib_assay.tsv", ahdr, assay_rows)):
    with open(Path(__file__).parent / name, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(h)
        w.writerows(rows)
    print("| " + " | ".join(h) + " |\n" + "|---" * len(h) + "|")
    for r in rows:
        print("| " + " | ".join(str(x) for x in r) + " |")
    print()
