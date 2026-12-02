#!/usr/bin/env python3
"""Second method for the depth question: the first-pass floor jsons (chr9 + chr21, Nibi
/scratch/mforooz/eicx_blind/diag/floor) at f = 1 vs the grid fraction nearest the truth's own depth
N_T / depth_reads (N_T = ladder lambda_bg * 2.7e9 / d). Usage: convaudit_floor_summary.py <floor_dir> <cov.tsv> <depth_compare.tsv>"""
import csv, glob, json, math, statistics as st, sys
fl, cv, dcp = sys.argv[1:4]
dc = {r["track"]: r for r in csv.DictReader(open(dcp), delimiter="\t")}
cov = {r["track"]: r for r in csv.DictReader(open(cv), delimiter="\t")}
rows = []
for p in sorted(glob.glob(f"{fl}/*.json")):
    r = json.load(open(p)); t = r["track"]
    ft = float(dc[t]["lambda_bg"]) * 2.7e9 / float(cov[t]["frag_len"]) / r["depth_reads"]
    by = [b for b in r["by"] if b["truth"] == "orig"]
    g = lambda s, f: [b for b in by if b["src"] == s and b["frac"] == f][0]
    fr = min({b["frac"] for b in by}, key=lambda f: abs(math.log(f / ft)))
    p1, pt, o1, ot = g("pred", 1.0), g("pred", fr), g("observed", 1.0), g("observed", fr)
    rows.append((t, r["route"], p1["nmse"], pt["nmse"], p1["r"], pt["r"], o1["nmse"], ot["nmse"], p1["spear"], pt["spear"]))
med = lambda i, v=rows: st.median(x[i] for x in v)
print(f"n {len(rows)}; pred nmse worse after the depth fix on {sum(x[3] > x[2] for x in rows)}")
print(f"pred nmse {med(2):.3f} -> {med(3):.3f}; pred r {med(4):.3f} -> {med(5):.3f} (delta median {st.median(x[5]-x[4] for x in rows):.3f}, "
      f"min {min(x[5]-x[4] for x in rows):.3f}, max {max(x[5]-x[4] for x in rows):.3f}); observed nmse {med(6):.3f} -> {med(7):.3f}; "
      f"pred spearman {med(8):.3f} -> {med(9):.3f}")
for rt in ("chip", "dnase"):
    v = [x for x in rows if x[1] == rt]
    print(f"{rt} {len(v)}: pred nmse {med(2, v):.3f} -> {med(3, v):.3f}, r {med(4, v):.3f} -> {med(5, v):.3f}, worse {sum(x[3] > x[2] for x in v)}")
