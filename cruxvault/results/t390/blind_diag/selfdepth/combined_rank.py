#!/usr/bin/env python3
"""Mean combined rank per arm, on all experiments and on those common to every arm's board TSV.
  python combined_rank.py <compare dir>"""
import csv, statistics as st, sys
d = sys.argv[1]
for b in ("moesm2", "moesm4"):
    cr = {a: {r["experiment"]: float(r["value"]) for r in csv.DictReader(open(f"{d}/{a}_board_{b}.tsv"), delimiter="\t")
              if r["measure"] == "combined_rank"} for a in ("raw", "frag20m", "selfdepth")}
    com = set.intersection(*(set(v) for v in cr.values()))
    for a, v in cr.items():
        print(f"{b}\t{a}\tall n={len(v)} mean={st.mean(v.values()):.2f}\tcommon n={len(com)} mean={st.mean(v[e] for e in com):.2f}")
    s, r = cr["selfdepth"], cr["raw"]
    print(f"{b}\tselfdepth vs raw per experiment: better {sum(s[e] < r[e] for e in s)}, equal {sum(s[e] == r[e] for e in s)}, worse {sum(s[e] > r[e] for e in s)}")
