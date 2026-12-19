"""Mate fix, step 3: regression of the mate-aware recipe on the spent pairs under the frozen rule (MATEFIX.md section 4).

usage: matefix_regress.py OUT.tsv OLD_METRICS.tsv[,OLD...] NEW_METRICS.tsv[,NEW...]

Per pair: the frozen rule (ruling 18; as verdict.py: tracks t2_localp1_assay and t3_localp1_assay@mm against the
reference; nMSE in peak bins <= the floor nMSE; background variance/mean ratio in 0.8 to 1.4) before and after, the
nMSE over the floor and the background ratio of both tracks before and after, and whether every deciding metric is
equal before and after (expected for single-end pairs). Exit 1 when a pair that passed fails.
"""
import sys

import pandas as pd

out, olds, news = sys.argv[1], sys.argv[2].split(","), sys.argv[3].split(",")
O = pd.concat([pd.read_csv(f, sep="\t") for f in olds], ignore_index=True)
N = pd.concat([pd.read_csv(f, sep="\t") for f in news], ignore_index=True)
TR = ("t2_localp1_assay", "t3_localp1_assay@mm")
MET = ["nmse_peak", "bg_varmean_ratio", "mass_ratio_peak", "summit_ratio_median", "pval_pearson"]


def rule(g):
    g = g.drop_duplicates("track").set_index("track"); fl = g.loc["floor_h1x2", "nmse_peak"]
    r = {}
    for t, k in zip(TR, ("t2", "t3")):
        x = g.loc[t]
        r[f"{k}_x_floor"] = x.nmse_peak / fl; r[f"{k}_bg"] = x.bg_varmean_ratio
        r[f"{k}_ok"] = bool(x.nmse_peak <= fl and 0.8 <= x.bg_varmean_ratio <= 1.4)
    r["pair"] = "pass" if r["t2_ok"] and r["t3_ok"] else "fail"
    return r, g


rows = []
for srx, gn in N.groupby("srx", sort=False):
    go = O[O.srx == srx]
    if go.empty:
        continue
    ro, Go = rule(go); rn, Gn = rule(gn)
    same = all((Go.loc[t, MET].astype(float).round(10) == Gn.loc[t, MET].astype(float).round(10)).all() for t in TR) \
        and round(Go.loc["floor_h1x2", "nmse_peak"], 10) == round(Gn.loc["floor_h1x2", "nmse_peak"], 10)
    x = gn.iloc[0]
    rows.append(dict(srx=srx, assay=x.assay, layout=x.layout, floor_nmse=Gn.loc["floor_h1x2", "nmse_peak"],
                     t2_x_floor_old=ro["t2_x_floor"], t2_x_floor_new=rn["t2_x_floor"], t2_bg_old=ro["t2_bg"], t2_bg_new=rn["t2_bg"],
                     t3_x_floor_old=ro["t3_x_floor"], t3_x_floor_new=rn["t3_x_floor"], t3_bg_old=ro["t3_bg"], t3_bg_new=rn["t3_bg"],
                     pair_old=ro["pair"], pair_new=rn["pair"], deciding_metrics_equal=int(same)))
R = pd.DataFrame(rows)
R.to_csv(out, sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 220)
print(R.round(3).to_string())
lost = R[(R.pair_old == "pass") & (R.pair_new == "fail")]
print(f"passed before: {(R.pair_old == 'pass').sum()} of {len(R)}; pass now: {(R.pair_new == 'pass').sum()}; "
      f"passed before and fail now: {len(lost)}")
sys.exit(1 if len(lost) else 0)
