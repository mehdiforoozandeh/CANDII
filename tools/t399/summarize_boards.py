#!/usr/bin/env python3
"""t399: board-level summary of entry folders pulled into cruxvault/results/t399/<name>/.

    python tools/t399/summarize_boards.py <results dir> <name>... > summary.tsv

From each <name>/SUMMARY.md (score_entry collect tables; one section per board): mean and median of
the per-experiment combined rank (the "x (lo-hi) of N" cell), median gwcorr, gwspear and mse, over
all experiments and per assay (the Mxx of CxxMyy); position from <name>/board_stats.tsv
(all_published row) when present; median nMSE from nmse.tsv when present.
"""
import csv
import re
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

root, names = Path(sys.argv[1]), sys.argv[2:]
cols = ["entry", "board", "group", "n", "position", "mean_combined", "median_combined",
        "median_gwcorr", "median_gwspear", "median_mse", "median_nmse"]
print("\t".join(cols))
for name in names:
    d = root / name
    pos, nm = {}, defaultdict(dict)
    if (d / "board_stats.tsv").is_file():
        for r in csv.DictReader(open(d / "board_stats.tsv"), delimiter="\t"):
            if r["scope"] == "all_published":
                pos[r["board"]] = f'{r["position"]} of {r["n_teams"]}'
    if (d / "nmse.tsv").is_file():
        for r in csv.DictReader(open(d / "nmse.tsv"), delimiter="\t"):
            nm[r["board"]][r["experiment"]] = float(r["nmse"])
    board, header, rows = None, None, defaultdict(list)
    for ln in (d / "SUMMARY.md").read_text().splitlines():
        m = re.match(r"## (MOESM\d|EIC|.*validation)", ln)
        if ln.startswith("## "):
            board = ln.split()[1].lower()
        if ln.startswith("| experiment"):
            header = [c.strip() for c in ln.strip("|").split("|")]
        elif ln.startswith("| C") and header:
            cells = [c.strip() for c in ln.strip("|").split("|")]
            rows[board or "validation"].append(dict(zip(header, cells)))
    for b, rs in rows.items():
        groups = {"all": rs}
        for r in rs:
            groups.setdefault(r["experiment"][3:], []).append(r)
        for g, gr in groups.items():
            def num(c):
                return [float(r[c].split()[0]) for r in gr if r.get(c) and r[c].split()[0] != "nan"]
            comb = [float(r["combined"].split()[0]) for r in gr]
            nms = [nm[b][r["experiment"]] for r in gr if r["experiment"] in nm.get(b, {})]
            out = [name, b, g, len(gr), pos.get(b, "") if g == "all" else "",
                   f"{st.mean(comb):.3f}", f"{st.median(comb):.3f}",
                   f"{st.median(num('gwcorr')):.4f}", f"{st.median(num('gwspear')):.4f}",
                   f"{st.median(num('mse')):.4g}", f"{st.median(nms):.4g}" if nms else ""]
            print("\t".join(map(str, out)))
