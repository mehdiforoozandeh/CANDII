"""Model share of the blend fitted on the left-out training libraries. Run from the repo root:

    python cruxvault/results/t434/leads/shrink-train/share_fit/analyze_share.py

Input: scores/share_<track>.tsv (tools/t434/shrink_train.py share): the frozen scorer's eight
measures of each library at 8 model shares x 3 shrinkage factors. Rules: ../DECISIONS.md entries
12 to 15, written before these files existed.
"""
import glob
import math

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from tools.t406 import recipe as T6

H = "cruxvault/results/t434/leads/shrink-train/share_fit/"
M8 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]
HIB = {"gwcorr", "gwspear"}
ERR = [m for m in M8 if m not in HIB]
NB = 10_000
rng = np.random.default_rng(0)

S = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(H + "scores/share_*.tsv"))])
shares = sorted(S.share.unique())
tracks = sorted(S.track.unique())
meta = S.drop_duplicates("track").set_index("track")[["assay", "assay_class", "cell"]]
meta["group"] = [T6.mark_group(a, c) for a, c in zip(meta.assay, meta.assay_class)]
print(f"{len(tracks)} libraries, shares {shares}")

# r of each library at each share; exact quadratic of each error measure in the factor
r = S[S.rho == 1.0].pivot(index="track", columns="share", values="gwcorr")
sp = S[S.rho == 1.0].pivot(index="track", columns="share", values="gwspear")
quad = {}
for (t, w), d in S.groupby(["track", "share"]):
    d = d.sort_values("rho")
    for m in ERR:
        quad[(t, w, m)] = np.polyfit(d.rho.to_numpy(), d[m].to_numpy(), 2)
chk = S.groupby(["track", "share"]).gwcorr.agg(lambda x: x.max() - x.min()).max()
print(f"check: largest change of the correlation across factors {chk:.1e} (must be ~0)")


def factor_refit(t, w):
    """The recipe's rule at share w over the left-out libraries of other cell types."""
    g = meta.group[t]
    v = [max(r.loc[u, w], 0.0) for u in tracks
         if meta.cell[u] != meta.cell[t] and g in T6.group_members(meta.assay[u], meta.assay_class[u])]
    return sum(v) / len(v), len(v)


FIX = {"sharp active": 0.5653478288011539, "broad active": 0.3845196587330909,
       "repressive": 0.2892625249571429, "accessibility": 0.6754374939833333}   # ../fits/train_honest.json


def values(mode):
    """{measure: DataFrame track x share} at the factor of `mode`."""
    out = {"gwcorr": r, "gwspear": sp}
    rho = pd.DataFrame(index=tracks, columns=shares, dtype=float)
    for t in tracks:
        for w in shares:
            rho.loc[t, w] = (factor_refit(t, w)[0] if mode == "refit" else
                             FIX[meta.group[t]] if mode == "fixed" else 1.0)
    for m in ERR:
        out[m] = pd.DataFrame({w: [np.polyval(quad[(t, w, m)], rho.loc[t, w]) for t in tracks]
                               for w in shares}, index=tracks)
    return out, rho


def combined(V):
    """track x share: the organizers' combined rank of the shares among themselves."""
    tot = np.zeros((len(tracks), len(shares)))
    for m in M8:
        x = V[m].loc[tracks, shares].to_numpy()
        tot += np.log(np.apply_along_axis(rankdata, 1, -x if m in HIB else x) / (len(shares) + 1))
    return pd.DataFrame(np.apply_along_axis(rankdata, 1, tot), index=tracks, columns=shares)


def summarize(C, ix, label, mode):
    C = C.loc[ix]
    mean = C.mean()
    best = mean.idxmin()
    x = C.to_numpy()
    idx = rng.integers(0, len(ix), (NB, len(ix)))
    bm = x[idx].mean(1)                                   # NB x shares
    bbest = np.array(shares)[bm.argmin(1)]
    rows = []
    for j, w in enumerate(shares):
        d = x[:, j] - x[:, shares.index(best)]
        se = float((bm[:, j] - bm[:, shares.index(best)]).std()) if len(ix) > 1 else float("nan")
        rows.append(dict(set=label, factor=mode, n=len(ix), share=w, mean_combined_rank=mean[w],
                         se_of_mean=float(x[:, j].std(ddof=1) / math.sqrt(len(ix))) if len(ix) > 1 else float("nan"),
                         best_share=best, difference_to_best=d.mean(), se_of_difference=se,
                         excluded_at_2se=bool(d.mean() > 2 * se) if w != best and se == se else False,
                         bootstrap_share_of_best=float((bbest == w).mean())))
    lo, hi = np.percentile(bbest, [2.5, 97.5])
    return rows, best, (lo, hi)


rows, per = [], {}
for mode in ("refit", "fixed", "none"):
    V, rho = values(mode)
    C = combined(V)
    per[mode] = C
    if mode == "refit":
        F = rho.copy(); F.insert(0, "group", meta.group); F.insert(0, "assay", meta.assay)
        F.groupby("group")[shares].mean().round(4).to_csv(H + "factors_by_share.tsv", sep="\t")
        print("refitted factor by share (group mean):"); print(F.groupby("group")[shares].mean().round(3).to_string())
        P = C.copy(); P.insert(0, "group", meta.group); P.insert(0, "cell", meta.cell); P.insert(0, "assay", meta.assay)
        P.to_csv(H + "combined_rank_per_library.tsv", sep="\t")
        # secondary: against share 0.25
        sec = []
        for w in shares:
            d = {"share": w}
            for m in M8:
                a, b = V[m][w], V[m][0.25]
                d[m] = float((a - b).mean()) if m in HIB else float(np.log(a / b).mean())
            sec.append(d)
        pd.DataFrame(sec).round(4).to_csv(H + "measures_against_share_0.25.tsv", sep="\t", index=False)
        print("mean log ratio of errors / mean difference of correlations against share 0.25:")
        print(pd.DataFrame(sec).round(3).to_string(index=False))
    sets = {"all": tracks, **{g: [t for t in tracks if meta.group[t] == g] for g in sorted(meta.group.unique())},
            "H3K4me3": [t for t in tracks if meta.assay[t] == "H3K4me3"],
            "H3K27ac": [t for t in tracks if meta.assay[t] == "H3K27ac"],
            "H3K4me3 and H3K27ac": [t for t in tracks if meta.assay[t] in ("H3K4me3", "H3K27ac")]}
    for label, ix in sets.items():
        rs, best, ci = summarize(C, ix, label, mode)
        rows += rs
        if mode == "refit":
            d = {x["share"]: x for x in rs}
            print(f"{label:22s} n {len(ix):2d} best {best}  bootstrap 95% [{ci[0]}, {ci[1]}]  "
                  + "  ".join(f"{w}: {d[w]['mean_combined_rank']:.2f} (+{d[w]['difference_to_best']:.2f}, se {d[w]['se_of_difference']:.2f}"
                              f"{', EXCLUDED' if d[w]['excluded_at_2se'] else ''})" for w in (0.25, 0.625, 1.0)))
T = pd.DataFrame(rows)
T.round(4).to_csv(H + "share_scores.tsv", sep="\t", index=False)
print("\nmean combined rank by share, all libraries:")
print(T[T.set == "all"].pivot(index="share", columns="factor", values="mean_combined_rank").round(3).to_string())
print(T[(T.set == "all")].pivot(index="share", columns="factor", values="bootstrap_share_of_best").round(3).to_string())
print("correlation by share (mean over libraries):"); print(r.mean().round(4).to_string())
