"""Merge per-target candidate bins (hotspot_scan.py) into loci and count recurrence.

python hotspot_agg.py SCANDIR KIND OUT.tsv [GAP_BINS]
KIND = cand (count-space false-high bins) or err (top p-space squared-error bins).
Bins of all targets on one chromosome closer than GAP_BINS (default 40 = 1 kb) form one locus.
"""
import csv, glob, sys
from collections import defaultdict

scan, kind, out = sys.argv[1], sys.argv[2], sys.argv[3]
gap = int(sys.argv[4]) if len(sys.argv) > 4 else 40
pts = defaultdict(list)
for f in sorted(glob.glob(f"{scan}/*.{kind}.tsv")):
    for r in csv.DictReader(open(f), delimiter="\t"):
        pts[r["chrom"]].append((int(r["bin"]), r))
loci = []
for c, v in pts.items():
    v.sort(key=lambda x: x[0])
    cur = [v[0]]
    for b, r in v[1:]:
        if b - cur[-1][0] <= gap:
            cur.append((b, r))
        else:
            loci.append((c, cur)); cur = [(b, r)]
    loci.append((c, cur))
rows = []
for c, cur in loci:
    tr = sorted({r["track"] for _, r in cur})
    cells = sorted({t[:3] for t in tr})
    marks = sorted({t[3:] for t in tr})
    lo, hi = cur[0][0], cur[-1][0]
    rec = {"chrom": c, "bin_lo": lo, "bin_hi": hi, "start_bp": lo * 25, "end_bp": hi * 25 + 25,
           "n_bins_hit": len(cur), "n_tracks": len(tr), "n_cells": len(cells),
           "n_marks": len(marks), "tracks": ",".join(tr)}
    if kind == "cand":
        rec["mu_max"] = max(float(r["mu"]) for _, r in cur)
        rec["obs_at_mu_max"] = max(cur, key=lambda x: float(x[1]["mu"]))[1]["obs"]
        rec["v1_blacklisted"] = max(int(r["v1_blacklisted"]) for _, r in cur)
    else:
        rec["sse_sum"] = round(sum(float(r["sq_err"]) for _, r in cur), 1)
        rec["max_pred_p"] = max(float(r["pred_p"]) for _, r in cur)
        rec["truth_at_max"] = max(cur, key=lambda x: float(x[1]["pred_p"]))[1]["truth_p"]
    rows.append(rec)
rows.sort(key=lambda r: (-r["n_tracks"], -r["n_bins_hit"]))
with open(out, "w") as fh:
    w = csv.DictWriter(fh, list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)
print(len(rows), "loci;", sum(r["n_tracks"] >= 3 for r in rows), "in >= 3 tracks")
