"""Summarise cpr_val.tsv + cpr_blind.tsv: counts per read (chr21 sum / depth_reads, x1e3) by read length."""
import csv, numpy as np
from collections import defaultdict
R = []
for f, tag in (("cpr_val.tsv", "val"), ("cpr_blind.tsv", "blind")):
    for r in csv.DictReader(open(f), delimiter="\t"):
        r["set"] = tag; R.append(r)
g = defaultdict(list)
for r in R:
    d = float(r["depth_reads"]); p = float(r["pred_chr21"]) / d * 1e3; o = float(r["obs_chr21"]) / d * 1e3
    cls = "DNase/ATAC" if r["assay"] in ("DNase-seq", "ATAC-seq") else "histone"
    g[(r["set"], cls, r["run_type"], r["read_length"])].append((p, o, float(r["pred_chr21"]) / float(r["obs_chr21"]), r["track"]))
print("set cls run_type rl n | pred/read med | obs/read med | pred/obs med (range) | phys 1+rl/25")
for k in sorted(g):
    v = np.array([x[:3] for x in g[k]])
    print(k, len(v), "| %.3f | %.3f | %.2f (%.2f-%.2f) | %.2f" % (np.median(v[:, 0]), np.median(v[:, 1]), np.median(v[:, 2]), v[:, 2].min(), v[:, 2].max(), 1 + float(k[3] or 0) / 25))
# learned read-length factor: histone only, blind 100bp vs val 36bp SE
def med(sel, i):
    return np.median([x[i] for k in g for x in g[k] if sel(k)])
hb = lambda k: k[0] == "blind" and k[1] == "histone"
hv = lambda k: k[0] == "val" and k[1] == "histone" and k[3] == "36" and k[2] == "single-ended"
print("\nhistone pred per read: blind 100bp PE / val 36bp SE = %.2f ; observed per read ratio = %.2f ; physical (5.00/2.44) = %.2f"
      % (med(hb, 0) / med(hv, 0), med(hb, 1) / med(hv, 1), 5.0 / 2.44))
# log-linear fit across all histone targets: log(pred/depth) and log(obs/depth) on log(1+rl/25)
for name, i in (("pred", 0), ("obs", 1)):
    X, Y = [], []
    for k in g:
        if k[1] != "histone" or not k[3]: continue
        for x in g[k]:
            X.append(np.log(1 + float(k[3]) / 25)); Y.append(np.log(x[i]))
    b = np.polyfit(X, Y, 1)
    print(f"histone {name}: slope of log(per read) on log(1+rl/25) = {b[0]:.2f} (1 = follows overlap physics), n {len(X)}")
