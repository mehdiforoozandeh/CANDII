"""Regression of the knee decoder span on the 20 spent pairs (FRESH2.md section 3).

usage: fresh2_regress.py OUT.tsv OLD_METRICS.tsv[,OLD_METRICS.tsv...] NEW_METRICS.tsv
Per pair: the decoder spans of track 2 and track 3 before (modal span of the BAM; best_L) and after (knee), the
decoded reads per reference read of both tracks, the frozen rule (as verdict.py: tracks t2_localp1_assay and
t3_localp1_assay@mm; nMSE in peak bins <= floor; background variance/mean ratio in 0.8 to 1.4) before and after,
and whether every metric of the deciding tracks is equal before and after. Exit 1 when a pair that passed fails.
"""
import sys

import pandas as pd

out, olds, new = sys.argv[1], sys.argv[2].split(","), sys.argv[3]
O = pd.concat([pd.read_csv(f, sep="\t") for f in olds], ignore_index=True)
N = pd.read_csv(new, sep="\t")
TR = ("t2_localp1_assay", "t3_localp1_assay@mm")
MET = ["nmse_peak", "bg_varmean_ratio", "mass_ratio_peak", "summit_ratio_median", "pval_pearson"]


def rule(g):
    g = g.set_index("track"); fl = g.loc["floor_h1x2", "nmse_peak"]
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
    ro, Go = rule(go); rn, Gn = rule(gn)
    same = all((Go.loc[t, MET] == Gn.loc[t, MET]).all() for t in TR) and Go.loc["floor_h1x2", "nmse_peak"] == Gn.loc["floor_h1x2", "nmse_peak"]
    x = gn.iloc[0]
    rows.append(dict(srx=srx, assay=x.assay, layout=x.layout, off_modal_span=x.ref_share_off_modal_span,
                     L_t2_old=int(go.L_ref.iloc[0]), L_t2_new=int(x.L_t2), L_t3_old=int(go.L_ca.iloc[0]), L_t3_new=int(x.L_ca),
                     t2_reads_per_ref_new=x.t2_reads_over_ref_reads,
                     t3_reads_per_ref_old=go.t3_reads_over_ref_reads.iloc[0], t3_reads_per_ref_new=x.t3_reads_over_ref_reads,
                     N_ca_over_N_ref=x.N_ca / x.N_ref,
                     floor_nmse=Gn.loc["floor_h1x2", "nmse_peak"],
                     t2_x_floor_old=ro["t2_x_floor"], t2_x_floor_new=rn["t2_x_floor"], t2_bg_old=ro["t2_bg"], t2_bg_new=rn["t2_bg"],
                     t3_x_floor_old=ro["t3_x_floor"], t3_x_floor_new=rn["t3_x_floor"], t3_bg_old=ro["t3_bg"], t3_bg_new=rn["t3_bg"],
                     pair_old=ro["pair"], pair_new=rn["pair"], deciding_metrics_equal=int(same)))
R = pd.DataFrame(rows)
R.to_csv(out, sep="\t", index=False, float_format="%.4g")
print(R[["srx", "assay", "layout", "L_t2_old", "L_t2_new", "L_t3_old", "L_t3_new", "t2_reads_per_ref_new",
         "t2_x_floor_old", "t2_x_floor_new", "t3_x_floor_old", "t3_x_floor_new", "pair_old", "pair_new",
         "deciding_metrics_equal"]].round(3).to_string())
lost = R[(R.pair_old == "pass") & (R.pair_new == "fail")]
print(f"passed before: {(R.pair_old == 'pass').sum()} of {len(R)}; pass now: {(R.pair_new == 'pass').sum()}; "
      f"passed before and fail now: {len(lost)}")
sys.exit(1 if len(lost) else 0)
