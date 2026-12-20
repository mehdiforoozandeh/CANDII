import csv, math, statistics as S
from pathlib import Path
H = Path("/Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t434-hpo/cruxvault/results/t434/leads/hpo")
REPO = Path("/Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t434-hpo")
grp = {r["experiment"]: r["group"] for r in csv.DictReader(open(REPO/"cruxvault/results/t434/room_diag/availability_noceil_w0.625.tsv"), delimiter="\t")}
G = ("sharp active", "broad active", "repressive", "accessibility")

def load(name):
    sc = list(csv.DictReader(open(H/"score"/name), delimiter="\t"))
    assert len(sc) == 43, (name, len(sc))
    gm = {g: [x for x in sc if grp.get(x["track"]) == g] for g in G}
    missing = [x["track"] for x in sc if grp.get(x["track"]) not in G]
    o_missing = missing
    o = {"n": {g: len(gm[g]) for g in G}, "ungrouped": len(missing)}
    o["proxy"] = S.mean(S.mean(float(x["r"]) for x in gm[g]) for g in G)
    for g in G:
        o["r_"+g] = S.mean(float(x["r"]) for x in gm[g])
        o["lm_"+g] = S.mean(math.log(float(x["mse_over_var"])) for x in gm[g])
        o["lmatch_"+g] = S.mean(math.log(1-float(x["r"])**2) for x in gm[g])
        o["slope_"+g] = S.median(float(x["best_slope"]) for x in gm[g])
    o["slope"] = S.median(float(x["best_slope"]) for x in sc)
    o["lm_all"] = S.mean(math.log(float(x["mse_over_var"])) for x in sc)
    o["lmatch_all"] = S.mean(math.log(1-float(x["r"])**2) for x in sc)
    return o

full = load("r2_1_full__s0.tsv")
bases = [load(f"base_full__s{i}.tsv") for i in (0,1,2)]
print("group sizes:", full["n"], "total", sum(full["n"].values()))
print()
bs = [b["proxy"] for b in bases]
m = S.mean(bs); sd = S.stdev(bs)
print("FULL proxy (group-mean correlation) = %.17g" % full["proxy"])
for i,b in enumerate(bs): print("  base s%d = %.17g" % (i,b))
print("  base mean = %.17g" % m)
print("  base sd (sample, n=3) = %.17g" % sd)
print("  gain = %.17g" % (full["proxy"]-m))
print("  gain / sd = %.17g" % ((full["proxy"]-m)/sd))
print("  2*sd = %.17g" % (2*sd))
print("  RULE 3 win:", full["proxy"] - m > 2*sd)
print()
print("RULE 4 group guard (correlation)")
for g in G:
    v=[b["r_"+g] for b in bases]; gm_=S.mean(v); gsd=S.stdev(v); d=full["r_"+g]-gm_
    print("  %-14s full=%.17g  seeds=%s  mean=%.17g sd=%.17g delta=%+.17g  delta/sd=%+.4f  fail=%s"
          % (g, full["r_"+g], ["%.17g"%x for x in v], gm_, gsd, d, d/gsd, d < -2*gsd))
print()
print("RULE 5 height-matched squared error, mean log(1-r^2) per group (lower is better)")
for g in G:
    v=[b["lmatch_"+g] for b in bases]; gm_=S.mean(v); gsd=S.stdev(v); d=full["lmatch_"+g]-gm_
    thr=max(0.05, 3*gsd)
    rawv=[b["lm_"+g] for b in bases]
    print("  %-14s full=%.17g  mean=%.17g sd=%.17g  delta=%+.17g  thr=max(0.05,3sd=%.17g)=%.17g  fail=%s"
          % (g, full["lmatch_"+g], gm_, gsd, d, 3*gsd, thr, d > thr))
    print("      raw log(mse/var): full=%.17g  base mean=%.17g (s=%s)  median best_slope: full=%.17g  bases=%s"
          % (full["lm_"+g], S.mean(rawv), ["%.17g"%x for x in rawv], full["slope_"+g], ["%.17g"%b["slope_"+g] for b in bases]))
print()
print("overall: full lmatch_all=%.17g base mean=%.17g ; full lm_all=%.17g base mean=%.17g ; median slope full=%.17g bases=%s"
      % (full["lmatch_all"], S.mean(b["lmatch_all"] for b in bases), full["lm_all"], S.mean(b["lm_all"] for b in bases),
         full["slope"], ["%.17g"%b["slope"] for b in bases]))
