"""Height rule on the 47 left-out training libraries of the fold model, capped depth (DECISIONS 16).
Run from the repo root. Reads terms/*.json. Writes height_rule.tsv, height_rule_factors.tsv, fits/cap_train_*.json."""
import json, glob, math, sys
import numpy as np, pandas as pd
T = "cruxvault/results/t434/"; O = T + "leads/xcell-diagnosis/"
sys.path.insert(0, ".")
from tools.t406 import recipe as T6
FROZEN = json.load(open(T + "recipe/recipe_v1.json"))["height"]["rho"]
TRAIN_UNCAPPED = {"sharp active": 0.565, "broad active": 0.385, "repressive": 0.289, "accessibility": 0.675}  # shrinkage lead, RESULT.md lines 59-62
L = []
for f in sorted(glob.glob(O + "terms/fold__*.json")):
    j = json.load(open(f))
    for arm in ("model_recorded", "model_cap"):
        n, sx, sy, sxx, syy, sxy = j["moments"][arm + "|all"]; mx, my = sx / n, sy / n
        vx, vy, c = sxx / n - mx * mx, syy / n - my * my, sxy / n - mx * my
        L.append(dict(track=j["track"], group=T6.mark_group(j["assay"], j["assay_class"]), arm=arm, r=c / math.sqrt(vx * vy), s=math.sqrt(vx / vy), off=(mx - my) ** 2 / vy))
L = pd.DataFrame(L)
def r1(d): return float(np.maximum(d.r, 0).mean())
def r2(d): return float(max(0.0, (d.r * d.s).sum() / (d.s ** 2).sum()))
RULES = {"recipe rule, mean of max(r,0)": r1, "least-squares slope": r2}
fac = []; rows = []
for arm in ("model_recorded", "model_cap"):
    A = L[L.arm == arm]
    for g, d in A.groupby("group"):
        fac.append(dict(depth=arm[6:], group=g, n=len(d), **{k: f(d) for k, f in RULES.items()}, frozen_validation_fitted=FROZEN[g], training_fitted_recorded_depth_shrinkage_lead=TRAIN_UNCAPPED[g],
                        se_recipe_rule=float(np.maximum(d.r, 0).std(ddof=1) / math.sqrt(len(d)))))
    for _, x in A.iterrows():
        d = A[(A.group == x.group) & (A.track != x.track)]
        for k, rho in [(k, f(d)) for k, f in RULES.items()] + [("frozen validation-fitted", FROZEN[x.group]), ("no shrinkage", 1.0)]:
            rows.append(dict(depth=arm[6:], track=x.track, group=x.group, rule=k, rho=rho, nmse=x.off + (rho * x.s - x.r) ** 2 + 1 - x.r ** 2))
F = pd.DataFrame(fac); F.round(4).to_csv(O + "height_rule_factors.tsv", sep="\t", index=False)
R = pd.DataFrame(rows); R.round(5).to_csv(O + "height_rule.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(F.round(3).to_string())
S = R.groupby(["depth", "rule"]).nmse.agg(mean_log=lambda v: np.log(v).mean(), mean="mean", median="median").round(4); print(S)
c = S.loc["cap"].loc[list(RULES)]
print("primary (mean log) picks:", c.mean_log.idxmin(), "| secondary (mean) picks:", c["mean"].idxmin())
b = R[(R.depth == "cap")].pivot(index="track", columns="rule", values="nmse"); d = np.log(b[list(RULES)[0]] / b[list(RULES)[1]])
print("paired log error, recipe rule minus slope: %.4f SE %.4f, slope better in %d of %d" % (d.mean(), d.std(ddof=1) / math.sqrt(len(d)), (d > 0).sum(), len(d)))
import os; os.makedirs(O + "fits", exist_ok=True)
cap = F[F.depth == "cap"].set_index("group")
for tag, k in (("recipe_rule", list(RULES)[0]), ("slope", list(RULES)[1])):
    json.dump({"rule": k, "fitted_on": "47 left-out training libraries of the fold model, capped depth, pilot chromosomes", "rho": {g: float(cap[k][g]) for g in cap.index}}, open(O + f"fits/cap_train_{tag}.json", "w"), indent=1)
