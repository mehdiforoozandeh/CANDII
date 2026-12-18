"""Bigger model (about 4 M parameters, one seed) against the unchanged model on the pilot board.
Run from the repo root:

    python cruxvault/results/t434/leads/bigger-model/analyze.py

Inputs (small, in this folder or in ../../room_diag): pilot_scores.tsv (the frozen scorer's nine
measures of every arm on chr1, chr8, chr21, pooled; gathered on Fir from
/scratch/mforooz/t434/leads/bigger-model/pilot/scores), ../../room_diag/long.tsv.gz (genome-wide
per-bootstrap measures of the ten published entries and of the model alone, the 3-seed mean),
../../room_diag/availability_noceil_w0.625.tsv.

Arms. base_ens: the 3-seed mean of the unchanged model (the anchor). base_s0, base_s1, base_s2:
the unchanged model, one seed each. big_s0: the 4 M model, seed 0. Each rendered with no blend
and no ceiling, with the recipe's fitted shrinkage; `_norho` arms have no shrinkage.

Statistics.
(1) Pilot measures: median over the 43 experiments, and the paired mean log ratio (error
    measures) or mean difference (correlations) against base_s0 with a 95% bootstrap interval
    over experiments.
(2) Projected board: the genome-wide board score an arm would get if its ratio to base_ens on the
    pilot chromosomes held genome-wide (the projection of the cross-cell attention experiment,
    whose error was at most 0.005 on arms with known boards): each genome-wide bootstrap value of
    the model alone is multiplied by pilot(arm) / pilot(base_ens) (errors) or shifted by
    pilot(arm) - pilot(base_ens) (correlations), then ranked among the ten published entries.
    Reported: board mean (lower is better) and mean combined rank, by mark group and availability.
(3) Seed yardstick: the spread of base_s0, base_s1, base_s2 on every statistic above.
"""
import sys

import numpy as np
import pandas as pd

H = "cruxvault/results/t434/leads/bigger-model/"
RD = "cruxvault/results/t434/room_diag/"
sys.path.insert(0, RD)
import board_analysis as BA  # noqa: E402

M9 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs", "mse1imp"]
M8, HIB = BA.M8, BA.HIB
NAMES = {"mse": "squared error, all bins", "gwcorr": "linear correlation", "gwspear": "rank correlation",
         "mseprom": "squared error, promoters", "msegene": "squared error, gene bodies",
         "mseenh": "squared error, enhancers", "msevar": "squared error weighted by truth variance",
         "mse1obs": "squared error, top 1% by truth", "mse1imp": "squared error, top 1% by prediction"}
GW_MODEL = "miniCANDI:w1.0_model_only"
rng = np.random.default_rng(0)

S = pd.read_csv(H + "pilot_scores.tsv", sep="\t")
S = S[(S.track != "track") & (S.chrom_set == "pooled")]
for m in M9:
    S[m] = S[m].astype(float)
P = S.set_index(["arm", "track"])
arms = [a for a in ["base_ens", "base_s0", "base_s1", "base_s2", "big_s0", "base_s0_norho", "big_s0_norho"]
        if a in P.index.get_level_values(0)]
tracks = sorted(P.loc["base_ens"].index)
for a in arms:
    assert sorted(P.loc[a].index) == tracks, (a, len(P.loc[a]))
print(f"pilot: {len(tracks)} experiments; arms {arms}")
av = pd.read_csv(RD + "availability_noceil_w0.625.tsv", sep="\t", index_col=0)


def boot(d, n=4000):
    bs = [rng.choice(d, len(d)).mean() for _ in range(n)]
    return np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def paired(a, b):
    """{measure: (mean, lo, hi)}: mean log(a/b) for errors, mean (a - b) for correlations."""
    out = {}
    for m in M9:
        x, y = P.loc[a].loc[tracks, m].to_numpy(), P.loc[b].loc[tracks, m].to_numpy()
        d = (x - y) if m in HIB else np.log(x / y)
        out[m] = (d.mean(), *boot(d))
    return out


# ---- (1) pilot measures
rows = []
for a in arms:
    r = {"arm": a}
    for m in M9:
        r[m] = P.loc[a][m].median()
    rows.append(r)
MED = pd.DataFrame(rows).set_index("arm")
MED.round(5).to_csv(H + "pilot_medians.tsv", sep="\t")
print("\n== pilot medians over experiments ==")
print(MED.round(4).to_string())

rows = []
for a, b in [("big_s0", "base_s0"), ("base_s1", "base_s0"), ("base_s2", "base_s0"), ("base_s2", "base_s1"),
             ("big_s0_norho", "base_s0_norho")]:
    if a not in arms or b not in arms:
        continue
    pr = paired(a, b)
    rows.append({"arm": a, "against": b, **{m: pr[m][0] for m in M9},
                 **{m + "_lo": pr[m][1] for m in M9}, **{m + "_hi": pr[m][2] for m in M9}})
PA = pd.DataFrame(rows)
PA.round(5).to_csv(H + "pilot_paired.tsv", sep="\t", index=False)
print("\n== paired: mean log ratio (errors) or difference (correlations) ==")
print(PA[["arm", "against"] + M9].round(4).to_string(index=False))


# ---- (2) projected board
def field_scores(key):
    F = BA.field(key)
    return F[F.entry == key].set_index("experiment")


def project(arm):
    key = f"proj:{arm}"
    for e in BA.exps:
        for m in M8:
            base = BA.arr[(e, GW_MODEL, m)]
            if e not in tracks:                                    # the 2 Average fills: unchanged
                BA.arr[(e, key, m)] = base
                continue
            x, y = P.loc[(arm, e), m], P.loc[("base_ens", e), m]
            BA.arr[(e, key, m)] = base + (x - y) if m in HIB else base * (x / y)
    return field_scores(key)


true_model = field_scores(GW_MODEL)
proj = {a: project(a) for a in arms if not a.endswith("_norho")}
print(f"\nprojection check: base_ens projected {proj['base_ens'].squashed.mean():.5f}, "
      f"genome-wide true {true_model.squashed.mean():.5f}")
E = pd.DataFrame({a: proj[a].squashed for a in proj}).loc[tracks]
C = pd.DataFrame({a: proj[a].combined for a in proj}).loc[tracks]
groups = {"all 43 model experiments": E.index}
for g in ["sharp active", "other acetylation / H2A.Z", "broad active", "repressive", "accessibility"]:
    groups[g] = E.index[[BA.group(e) == g for e in E.index]]
nca = av.n_train_cells_with_assay.reindex(E.index)
nac = av.n_train_assays_in_cell.reindex(E.index)
groups["cell type with > 12 training assays"] = E.index[nac > 12]
groups["cell type with <= 12 training assays"] = E.index[nac <= 12]
groups["assay in <= 3 training cell types"] = E.index[nca <= 3]
groups["assay in > 3 training cell types"] = E.index[nca > 3]
rows = []
for k, ix in groups.items():
    r = {"set": k, "n": len(ix)}
    for a in proj:
        r["board_" + a] = E.loc[ix, a].mean()
    for a in proj:
        r["rank_" + a] = C.loc[ix, a].mean()
    seeds = [E.loc[ix, f"base_s{i}"].mean() for i in range(3)]
    r["board_seed_range"] = max(seeds) - min(seeds)
    r["board_big_minus_s0"] = r["board_big_s0"] - r["board_base_s0"] if "big_s0" in proj else np.nan
    d = (E.loc[ix, "big_s0"] - E.loc[ix, "base_s0"]).to_numpy() if "big_s0" in proj else np.array([np.nan])
    lo, hi = boot(d) if len(d) > 1 else (np.nan, np.nan)
    r["big_minus_s0_lo"], r["big_minus_s0_hi"] = lo, hi
    rows.append(r)
G = pd.DataFrame(rows)
G.round(4).to_csv(H + "by_group.tsv", sep="\t", index=False)
print("\n== projected board (mean per set; board value lower is better; combined rank of 11) ==")
print(G.round(4).to_string(index=False))
# the whole board is 45 experiments: the 2 Average fills count once for every arm
board45 = {a: proj[a].squashed.mean() for a in proj}
print("\nboard mean on all 45 (projected):", {a: round(v, 4) for a, v in board45.items()})
pd.Series(board45, name="board_mean_45").round(5).to_csv(H + "board45.tsv", sep="\t")
E.insert(0, "group", [BA.group(e) for e in E.index])
E.insert(1, "assay", [BA.assay(e) for e in E.index])
E.insert(2, "n_train_cells_with_assay", nca)
E.insert(3, "n_train_assays_in_cell", nac)
E.round(4).to_csv(H + "per_experiment.tsv", sep="\t")

# ---- (4) second route, no projection: rank the four single-seed arms against each other on the
# pilot measures (1 = best of 4), per experiment and measure; mean rank per set. A model that is
# better than the unchanged model beyond its seed spread would rank near 1.
if "big_s0" in arms:
    from scipy.stats import rankdata
    four = ["base_s0", "base_s1", "base_s2", "big_s0"]
    rk = {a: [] for a in four}
    for e in tracks:
        tot = np.zeros(4)
        for m in M8:
            v = np.array([P.loc[(a, e), m] for a in four])
            tot += rankdata(-v if m in HIB else v)
        for a, t in zip(four, tot / len(M8)):
            rk[a].append(t)
    RK = pd.DataFrame(rk, index=tracks)
    rows = []
    for k, ix in groups.items():
        r = {"set": k, "n": len(ix), **{a: RK.loc[ix, a].mean() for a in four}}
        r["big_better_than_s0_experiments"] = int((RK.loc[ix, "big_s0"] < RK.loc[ix, "base_s0"]).sum())
        rows.append(r)
    R4 = pd.DataFrame(rows)
    R4.round(3).to_csv(H + "rank_among_four.tsv", sep="\t", index=False)
    print("\n== mean rank among the four single-seed arms on the pilot measures (1 = best, 2.5 = chance) ==")
    print(R4.round(3).to_string(index=False))
    # paired measures by set: 4 M seed 0 against 1 M seed 0, and the widest seed-to-seed value
    rows = []
    for k, ix in groups.items():
        ix = list(ix)
        for m in M8:
            def d(a, b):
                x, y = P.loc[a].loc[ix, m].to_numpy(), P.loc[b].loc[ix, m].to_numpy()
                return ((x - y) if m in HIB else np.log(x / y)).mean()
            seedmax = max(abs(d("base_s1", "base_s0")), abs(d("base_s2", "base_s0")), abs(d("base_s2", "base_s1")))
            rows.append({"set": k, "n": len(ix), "measure": m, "big_vs_s0": d("big_s0", "base_s0"),
                         "largest_seed_vs_seed": seedmax,
                         "inside_seed_spread": abs(d("big_s0", "base_s0")) <= seedmax})
    PG = pd.DataFrame(rows)
    PG.round(4).to_csv(H + "pilot_paired_by_group.tsv", sep="\t", index=False)
    print("\n== paired by set: mean log ratio (errors) or difference (correlations), 4 M seed 0 against 1 M seed 0 ==")
    print(PG.pivot(index="set", columns="measure", values="big_vs_s0").loc[list(groups), M8].round(3).to_string())
    print("\n== largest seed-against-seed value of the same statistic ==")
    print(PG.pivot(index="set", columns="measure", values="largest_seed_vs_seed").loc[list(groups), M8].round(3).to_string())
    print("\noutside the seed spread:", PG[~PG.inside_seed_spread][["set", "measure", "big_vs_s0", "largest_seed_vs_seed"]].round(3).to_string(index=False))
