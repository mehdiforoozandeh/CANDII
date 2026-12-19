"""Per-experiment board analysis from long.tsv (made by long_table.py on Fir).
Reproduces the organizers' combined rank per (experiment, bootstrap) for a field of the ten
published entries plus ONE miniCANDI variant, then compares with Avocado."""
import sys, numpy as np, pandas as pd
from scipy.stats import rankdata
H = "cruxvault/results/t434/room_diag/"
L = pd.read_csv(H + "long.tsv.gz", sep="\t")
L = L[L.entry != "entry"]
T = pd.read_csv("cruxvault/results/t434/valboard/targets.tsv", sep="\t").set_index("track")
M8 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]
HIB = {"gwcorr", "gwspear"}
GROUP = {"H3K4me3": "sharp active", "H3K27ac": "sharp active", "H3K4me2": "sharp active", "H3K9ac": "sharp active",
         "H3K4me1": "broad active", "H3K36me3": "broad active", "H3K79me2": "broad active", "H3K79me1": "broad active",
         "H4K20me1": "broad active", "H3K27me3": "repressive", "H3K9me3": "repressive", "DNase-seq": "accessibility"}
pub = sorted(e for e in L.entry.unique() if not e.startswith("miniCANDI"))
B = [f"b{i}" for i in range(10)]
arr = {(r.experiment, r.entry, r.measure): r[B].to_numpy(float) for _, r in L.iterrows()}
exps = sorted(L.experiment.unique())
def assay(e):
    return T.assay[e] if e in T.index else "DNase-seq"
def group(e):
    a = assay(e); return GROUP.get(a, "other acetylation / H2A.Z")
def field(ours):
    """rows: experiment, entry, combined rank (mean over bootstraps), squashed, per-measure ranks."""
    out = []
    for e in exps:
        ent = pub + ([ours] if (e, ours, "mse") in arr else [])
        n = len(ent)
        tot = np.zeros((n, 10)); mr = {}
        for m in M8:
            v = np.stack([arr[(e, t, m)] for t in ent])
            rk = np.stack([rankdata(-v[:, b] if m in HIB else v[:, b]) for b in range(10)], 1)
            tot += np.log(rk / (n + 1)); mr[m] = rk.mean(1)
        cr = np.stack([rankdata(tot[:, b]) for b in range(10)], 1)
        sq = np.minimum(0.5, cr / (n + 1))
        for i, t in enumerate(ent):
            out.append(dict(experiment=e, entry=t, combined=cr[i].mean(), squashed=sq[i].mean(),
                            squashed_sd=sq[i].std(), **{"rank_" + m: mr[m][i] for m in M8}))
    return pd.DataFrame(out)
if __name__ == "__main__":
    rows = []
    for ours in sorted(e for e in L.entry.unique() if e.startswith("miniCANDI")):
        F = field(ours)
        n_exp = F[F.entry == ours].experiment.nunique()
        s = F.groupby("entry").squashed.mean().sort_values()
        rows.append((ours, n_exp, s[ours], s.drop(ours).idxmin(), s.drop(ours).min(), list(s.index).index(ours) + 1))
        F["assay"] = F.experiment.map(assay); F["group"] = F.experiment.map(group); F["cell"] = F.experiment.str[:3]
        F.to_csv(H + f"field_{ours.split(':')[1]}.tsv", sep="\t", index=False, float_format="%.4g")
    print(pd.DataFrame(rows, columns=["variant", "n_exp", "score_mean", "best_rival", "rival_score", "position_by_score"]).to_string())
