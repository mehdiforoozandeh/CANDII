"""Step 1 in the form "which visible set was best", per mark group (H2A.Z apart from the rare
acetylation marks). Reads thin_by_target.tsv; writes best_set.tsv. For each group and level: the
mean correlation at 800 bp and the mean likelihood loss, the paired difference from "all visible"
with its SE over experiments, and how many experiments had this level as their best."""
import csv
from collections import defaultdict
from statistics import mean, stdev

LEVELS = ("none", "core", "25pct", "50pct", "75pct", "all")
R = list(csv.DictReader(open("thin_by_target.tsv"), delimiter="\t"))
t = defaultdict(dict)
for r in R:
    t[r["track"]][r["level"]] = r
def grp(v):
    a = v["all"]
    if a["assay"] == "H2AFZ":
        return "H2A.Z"
    return "rare acetylation marks" if a["group"].startswith("other") else a["group"]
G = defaultdict(list)
for v in t.values():
    G[grp(v)].append(v)
out = []
for g in ("broad active", "sharp active", "repressive", "H2A.Z", "rare acetylation marks"):
    vs = G[g]
    bestr = [max(LEVELS, key=lambda l: float(v[l]["pearson_800bp"])) for v in vs]
    bestn = [min(LEVELS, key=lambda l: float(v[l]["nll_per_bin"])) for v in vs]
    for l in LEVELS:
        dr = [float(v[l]["pearson_800bp_minus_all"]) for v in vs]
        dn = [float(v[l]["nll_per_bin_minus_all"]) for v in vs]
        se = lambda d: stdev(d) / len(d) ** 0.5 if len(d) > 1 else float("nan")
        out.append({"group": g, "n_experiments": len(vs), "level": l,
                    "pearson_800bp": f'{mean(float(v[l]["pearson_800bp"]) for v in vs):.4f}',
                    "pearson_800bp_minus_all": f"{mean(dr):+.4f}", "se": f"{se(dr):.4f}",
                    "n_best_by_pearson": bestr.count(l),
                    "nll_per_bin": f'{mean(float(v[l]["nll_per_bin"]) for v in vs):.4f}',
                    "nll_minus_all": f"{mean(dn):+.4f}", "nll_se": f"{se(dn):.4f}",
                    "n_best_by_nll": bestn.count(l)})
with open("best_set.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(out[0]), delimiter="\t")
    w.writeheader(); w.writerows(out)
for o in out:
    print(*o.values(), sep="\t")
