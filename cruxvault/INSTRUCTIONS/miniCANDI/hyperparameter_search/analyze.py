"""Per-trial table from score/<trial>.tsv: group-mean correlation (proxy score), raw log squared error
over variance per group, median best slope, and a height-matched squared error. The height-matched
value is log(1 - r^2): the squared error over variance after the best linear map a + b * prediction
(height and offset fitted per experiment), computed from the stored correlation. usage: analyze.py"""
import csv, math, statistics as S, sys
from pathlib import Path
H = Path(__file__).resolve().parent
REPO = H.parents[4]
grp = {r["experiment"]: r["group"] for r in csv.DictReader(open(REPO / "cruxvault/results/t434/room_diag/availability_noceil_w0.625.tsv"), delimiter="\t")}
G = ("sharp active", "broad active", "repressive", "accessibility")
rows = []
for f in sorted((H / "score").glob("r*.tsv")):
    if f.name.count(".") != 1 or "__" in f.name: continue
    sc = list(csv.DictReader(open(f), delimiter="\t"))
    if len(sc) != 43: continue
    o = {"trial": f.stem}
    gm = {g: [x for x in sc if grp.get(x["track"]) == g] for g in G}
    o["proxy"] = S.mean(S.mean(float(x["r"]) for x in gm[g]) for g in G)
    for g in G:
        o["r_" + g] = S.mean(float(x["r"]) for x in gm[g])
        o["lm_" + g] = S.mean(math.log(float(x["mse_over_var"])) for x in gm[g])
        o["lmatch_" + g] = S.mean(math.log(1 - float(x["r"]) ** 2) for x in gm[g])
    o["slope"] = S.median(float(x["best_slope"]) for x in sc)
    o["lm_all"] = S.mean(math.log(float(x["mse_over_var"])) for x in sc)
    o["lmatch_all"] = S.mean(math.log(1 - float(x["r"]) ** 2) for x in sc)
    rows.append(o)
head = ["trial", "proxy", "slope", "lm_all", "lmatch_all"] + [f"{p}_{g}" for g in G for p in ("r", "lm", "lmatch")]
with open(H / "analysis.tsv", "w") as fh:
    fh.write("\t".join(head) + "\n")
    for o in rows: fh.write("\t".join(o["trial"] if h == "trial" else f"{o[h]:.4f}" for h in head) + "\n")
print(open(H / "analysis.tsv").read())
