"""The visible-set rule from TRAINING experiments, then applied unchanged to validation ones.

    python train_rule.py        (reads thin_train_s0/*.tsv, targets_train_rich.tsv,
                                 thin_by_target.tsv; writes train_curve.tsv, train_rule.tsv,
                                 rule_on_validation.tsv)

Rule (DECISIONS.md entry 17, fixed before any result): per mark group, among the sets "all",
"core" and "none", the set with the highest mean correlation at 800 bp over the training targets;
adopted in place of "all" only if its paired gain over "all" is larger than 2 SE; else "all".
"""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
LEVELS = ("none", "core", "25pct", "50pct", "75pct", "all")
USABLE = ("all", "core", "none")
GROUPS = ("broad active", "H2A.Z", "repressive", "sharp active", "rare acetylation marks")
M, N = "pearson_800bp", "nll_per_bin"
se = lambda d: stdev(d) / len(d) ** 0.5 if len(d) > 1 else float("nan")

grp = {r["track"]: r["group"] for r in csv.DictReader(open(HERE / "targets_train_rich.tsv"), delimiter="\t")}
T = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
for f in sorted((HERE / "thin_train_s0").glob("*_s0.tsv")):
    for r in csv.DictReader(open(f), delimiter="\t"):
        for m in (M, N):
            T[r["track"]][r["level"]][m].append(float(r[m]))
val = lambda t, l, m: mean(T[t][l][m])
curve, rule = [], {}
for g in GROUPS:
    ts = sorted(t for t in T if grp[t] == g)
    stats = {}
    for l in LEVELS:
        d = [val(t, l, M) - val(t, "all", M) for t in ts]
        dn = [val(t, l, N) - val(t, "all", N) for t in ts]
        stats[l] = (mean(val(t, l, M) for t in ts), mean(d), se(d), sum(x > 0 for x in d),
                    mean(val(t, l, N) for t in ts), mean(dn), se(dn))
        curve.append({"group": g, "n_training_targets": len(ts), "level": l,
                      "pearson_800bp": f"{stats[l][0]:.4f}", "minus_all": f"{stats[l][1]:+.4f}",
                      "se": f"{stats[l][2]:.4f}", "n_better_than_all": stats[l][3],
                      "nll_per_bin": f"{stats[l][4]:.4f}", "nll_minus_all": f"{stats[l][5]:+.4f}",
                      "nll_se": f"{stats[l][6]:.4f}"})
    best = max(USABLE, key=lambda l: stats[l][0])
    adopt = best != "all" and stats[best][1] > 2 * stats[best][2]
    rule[g] = best if adopt else "all"
    print(f"{g:24s} n={len(ts):2d} best usable set {best:5s} gain {stats[best][1]:+.4f} "
          f"se {stats[best][2]:.4f} -> rule: {rule[g]}")
for name, rows in (("train_curve.tsv", curve),
                   ("train_rule.tsv", [{"group": g, "visible_set": rule[g]} for g in GROUPS])):
    with open(HERE / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)

# apply the fixed rule to the 21 validation experiments of step 1
V = defaultdict(dict)
for r in csv.DictReader(open(HERE / "thin_by_target.tsv"), delimiter="\t"):
    V[r["track"]][r["level"]] = r
def vgroup(a):
    if a["assay"] == "H2AFZ":
        return "H2A.Z"
    return "rare acetylation marks" if a["group"].startswith("other") else a["group"]
out, alld, alln = [], [], []
for g in GROUPS:
    vs = [v for v in V.values() if vgroup(v["all"]) == g]
    if not vs:
        continue
    def row(name, level):
        d = [float(v[level][M]) - float(v["all"][M]) for v in vs]
        dn = [float(v[level][N]) - float(v["all"][N]) for v in vs]
        return {"group": g, "n_validation_experiments": len(vs), "choice": name, "visible_set": level,
                "pearson_800bp_all_visible": f'{mean(float(v["all"][M]) for v in vs):.4f}',
                "gain": f"{mean(d):+.4f}", "se": f"{se(d):.4f}", "n_gained": sum(x > 0 for x in d),
                "nll_change": f"{mean(dn):+.4f}", "nll_se": f"{se(dn):.4f}"}, d, dn
    r1, d, dn = row("rule from training experiments", rule[g])
    hind = max(USABLE, key=lambda l: mean(float(v[l][M]) for v in vs))
    r2, _, _ = row("hindsight (best on validation)", hind)
    out += [r1, r2]
    alld += d; alln += dn
out.append({"group": "all 21", "n_validation_experiments": len(alld),
            "choice": "rule from training experiments", "visible_set": "per group",
            "pearson_800bp_all_visible": "", "gain": f"{mean(alld):+.4f}", "se": f"{se(alld):.4f}",
            "n_gained": sum(x > 0 for x in alld), "nll_change": f"{mean(alln):+.4f}",
            "nll_se": f"{se(alln):.4f}"})
with open(HERE / "rule_on_validation.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(out[0]), delimiter="\t")
    w.writeheader(); w.writerows(out)
for o in out:
    print(*o.values(), sep="\t")
