"""Rendering lead: pilot board of four renderings, projected on the genome-wide board.
Run from the repo root:  python cruxvault/results/t434/leads/rendering/analyze.py

Inputs (this folder): pilot_scores.tsv (the frozen scorer's measures per target, model share,
rendering and chromosome set; pulled from Fir), pilot_diag.tsv (top 1% by own prediction);
../../room_diag/long.tsv.gz (genome-wide per-bootstrap measures of the published entries and of
our model at each share). Outputs: board.tsv, paired.tsv, by_group.tsv, per_experiment.tsv,
per_chrom.tsv, diag_summary.tsv.

Projection (as the cross-cell-attention lead): for rendering X at share w, each genome-wide
bootstrap value of our model at share w is multiplied by pilot(X) / pilot(integer) (errors) or
shifted by pilot(X) - pilot(integer) (correlations); the result is ranked in the published field
with the organizers' combined rank. The integer rendering at share w is the true genome-wide row.
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

H = "cruxvault/results/t434/leads/rendering/"
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA  # noqa: E402

M8, HIB = BA.M8, BA.HIB
KINDS = ["integer", "continuous", "expected", "median"]
GW = {1.0: "miniCANDI:w1.0_model_only", 0.25: "miniCANDI:w0.25"}
NOISE = 0.005
rng = np.random.default_rng(0)

S = pd.read_csv(H + "pilot_scores.tsv", sep="\t")
S = S[S.track != "track"]
for m in M8 + ["nmse"]:
    S[m] = S[m].astype(float)
S["weight"] = S.weight.astype(float)
P = S[S.chrom_set == "pooled"].set_index(["weight", "rendering", "track"]).sort_index()
weights = sorted(S.weight.unique(), reverse=True)
tracks = sorted(P.loc[(1.0, "integer")].index)
print(f"pilot: {len(tracks)} experiments, shares {weights}")


def boot(d):
    bs = [rng.choice(d, len(d)).mean() for _ in range(4000)]
    return np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def field_score(key):
    F = BA.field(key)
    return F[F.entry == key].set_index("experiment")


def project(w, kind):
    key = f"proj:w{w:g}:{kind}"
    for e in BA.exps:
        for m in M8:
            base = BA.arr[(e, GW[w], m)]
            if e not in tracks or kind == "integer":
                BA.arr[(e, key, m)] = base
                continue
            x, y = P.loc[(w, kind, e), m], P.loc[(w, "integer", e), m]
            BA.arr[(e, key, m)] = base + (x - y) if m in HIB else base * (x / y)
    return field_score(key)


rows, paired, proj = [], [], {}
for w in weights:
    for k in KINDS:
        if (w, k) not in P.index.droplevel(2):
            continue
        F = project(w, k)
        proj[(w, k)] = F
        r = dict(share=w, rendering=k, board=F.squashed.mean(),
                 combined_rank=F.combined.mean(), n=len(F))
        for m in M8:
            r["rank_" + m] = F["rank_" + m].mean()
        for m in ["nmse"] + M8:
            r["pilot_mean_" + m] = P.loc[(w, k)].loc[tracks, m].mean()
        rows.append(r)
        if k == "integer":
            continue
        pr = dict(share=w, rendering=k)
        wins = np.zeros(len(tracks))
        for m in ["nmse"] + M8:
            x, y = P.loc[(w, k)].loc[tracks, m].to_numpy(), P.loc[(w, "integer")].loc[tracks, m].to_numpy()
            d = (x - y) if m in HIB else np.log(x / y)
            lo, hi = boot(d)
            pr[m] = d.mean(); pr[m + "_lo"] = lo; pr[m + "_hi"] = hi
            if m in M8:
                wins += (d > 0) if m in HIB else (d < 0)
        d = (F.squashed - proj[(w, "integer")].squashed).loc[tracks].to_numpy()
        lo, hi = boot(d)
        n = len(F)
        pr.update(board_delta=d.sum() / n, board_delta_lo=lo * len(tracks) / n,
                  board_delta_hi=hi * len(tracks) / n,
                  experiments_better=int((wins > 4).sum()), experiments_worse=int((wins < 4).sum()))
        paired.append(pr)
BT = pd.DataFrame(rows)
print("\n== board (integer = true genome-wide; others projected from the pilot) ==")
print(BT[["share", "rendering", "board", "combined_rank"] + ["rank_" + m for m in M8]].round(3).to_string(index=False))
BT.round(5).to_csv(H + "board.tsv", sep="\t", index=False)
PD = pd.DataFrame(paired)
print("\n== paired against the integer rendering (log ratio for errors, difference for correlations) ==")
print(PD[["share", "rendering", "board_delta", "board_delta_lo", "board_delta_hi", "experiments_better",
          "experiments_worse"] + ["nmse"] + M8].round(4).to_string(index=False))
PD.round(5).to_csv(H + "paired.tsv", sep="\t", index=False)

# per-experiment combined rank among the four renderings themselves, and the projected board score
E = pd.DataFrame({f"w{w:g}_{k}": proj[(w, k)].squashed for (w, k) in proj}).loc[tracks]
for w in weights:
    ks = [k for k in KINDS if (w, k) in proj]
    for e in tracks:
        tot = np.zeros(len(ks))
        for m in M8:
            v = np.array([P.loc[(w, k, e), m] for k in ks])
            tot += np.log(rankdata(-v if m in HIB else v) / (len(ks) + 1))
        for k, r in zip(ks, rankdata(tot)):
            E.loc[e, f"w{w:g}_{k}_rank_among_renderings"] = r
E.insert(0, "assay", [BA.assay(e) for e in E.index])
E.insert(1, "group", [BA.group(e) for e in E.index])
E.round(4).to_csv(H + "per_experiment.tsv", sep="\t")
cols = [c for c in E.columns if c.startswith("w") and not c.endswith("renderings")]
G = []
for g, ix in [("all", E.index)] + [(g, E.index[E.group == g]) for g in sorted(E.group.unique())]:
    G.append(dict(group=g, n=len(ix), **{c: E.loc[ix, c].mean() for c in cols},
                  **{c: E.loc[ix, c].mean() for c in E.columns if c.endswith("renderings")}))
G = pd.DataFrame(G)
print("\n== by mark group: projected board score, and mean rank among the renderings ==")
print(G.round(3).to_string(index=False))
G.round(4).to_csv(H + "by_group.tsv", sep="\t", index=False)

# second route: the paired change per chromosome (does each pilot chromosome agree in sign?)
C = S[S.chrom_set != "pooled"].set_index(["weight", "rendering", "chrom_set", "track"]).sort_index()
pc = []
for w in weights:
    for k in KINDS[1:]:
        for ch in ["chr1", "chr8", "chr21"]:
            try:
                x, y = C.loc[(w, k, ch)].loc[tracks], C.loc[(w, "integer", ch)].loc[tracks]
            except KeyError:
                continue
            pc.append(dict(share=w, rendering=k, chrom=ch,
                           **{m: ((x[m] - y[m]) if m in HIB else np.log(x[m] / y[m])).mean() for m in M8}))
PC = pd.DataFrame(pc)
print("\n== per chromosome, paired change against integer ==")
print(PC.round(4).to_string(index=False))
PC.round(5).to_csv(H + "per_chrom.tsv", sep="\t", index=False)

# side question: the top 1% of bins by own prediction
try:
    D = pd.read_csv(H + "pilot_diag.tsv", sep="\t")
    D = D[D.track != "track"]
    for c in ["n", "share_bins", "share_sse", "mse", "mean_pred", "mean_truth", "mean_err", "median_lam",
              "median_mu", "median_count_ratio", "slope_median", "mean_raw_pred"]:
        D[c] = pd.to_numeric(D[c], errors="coerce")
    A = D[D.band == "all"].groupby("rendering")[["mse", "mean_pred", "mean_truth", "mean_err",
                                                 "median_lam", "median_mu"]].median()
    B = D[(D.rendering == "integer") & (D.band != "all")].groupby("band")[
        ["share_bins", "share_sse", "mse", "mean_err", "median_lam", "median_mu", "median_count_ratio",
         "slope_median"]].median()
    B["n_experiments"] = D[(D.rendering == "integer") & (D.band != "all")].groupby("band").size()
    print("\n== top 1% by own prediction, median over experiments, by rendering ==")
    print(A.round(3).to_string())
    print("\n== integer rendering, same bins by background rate lam: median over experiments ==")
    print(B.round(3).to_string())
    pd.concat([A.assign(table="by_rendering"), B.assign(table="by_lambda_band")]).round(5).to_csv(
        H + "diag_summary.tsv", sep="\t")
except FileNotFoundError:
    print("no pilot_diag.tsv")
