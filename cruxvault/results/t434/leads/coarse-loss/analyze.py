"""Coarse-scale loss lead: the comparison tables. Run from the repo root:

    python cruxvault/results/t434/leads/coarse-loss/analyze.py <scores.tsv> <tag>

    analyze.py pilot_scores.tsv pilot      chr1 + chr8 + chr21: the unchanged model, seeds 0, 1, 2
    analyze.py chr21_scores.tsv chr21      chr21 alone: the same three seeds and the coarse arm

Input: the per-target score files of `tools.t434.coarse_loss score`, concatenated, and
../../room_diag (the genome-wide per-bootstrap measures of the ten published entries and of the
model alone). Arms are renamed on reading: `base_s<k>` is seed k of the unchanged model and
`coarse_s0` is seed 0 of the same configuration with the coarse-scale loss term.

Statistic. For a set of experiments and a measure, G(arm) = the mean over the experiments of
log(value) for an error measure and of the value for a correlation. The baseline is the mean of
G over the three seeds of the unchanged model. `effect` = G(coarse_s0) - baseline, in percent
for an error (negative is better) and as a difference for a correlation (positive is better).
`seed_sd` = the standard deviation of G over the three seeds (n - 1). `z` = effect /
(seed_sd * sqrt(1 + 1/3)): the effect in units of the noise of "one seed minus the mean of
three seeds". |z| below 2 is a tie. `s0`, `s1`, `s2` = G of each seed minus the baseline.

Outputs, all `<tag>_*.tsv` in this folder:
  measures     nine board measures at 25 bp, by mark group
  pooled       five measures at 25 bp, 1 kb and 5 kb (prediction and truth block-averaged), by group
  by_assay     the Pearson correlation at 25 bp, 1 kb and 5 kb by assay: each arm's mean
  board        the genome-wide board score (the organizers' combined rank, squashed; lower is
               better) by mark group: the three-seed model alone (true) and each arm projected
  second_route the frozen scorer's mse, gwcorr, gwspear against own numpy values at block size 1

Projection (the method of ../../xcell_attn/analyze.py): each genome-wide bootstrap value of the
three-seed model alone is multiplied by arm / baseline (errors, the baseline being the geometric
mean of the three seeds on the scored chromosomes) or shifted by arm - baseline (correlations),
then ranked among the ten published entries.
"""
import sys

import numpy as np
import pandas as pd

H = "cruxvault/results/t434/leads/coarse-loss/"
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA  # noqa: E402

SRC, TAG = sys.argv[1], sys.argv[2]
M9 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs", "mse1imp"]
M8, HIB = BA.M8, BA.HIB
P5 = ["mse", "gwcorr", "gwspear", "mse1obs", "mse1imp"]
SCALES = ["25bp", "1kb", "5kb"]
ANCHOR = "miniCANDI:w1.0_model_only"
GROUPS = ["sharp active", "broad active", "repressive", "accessibility", "other acetylation / H2A.Z"]
SEEDS = ["base_s0", "base_s1", "base_s2"]
ARM = "coarse_s0"

S = pd.read_csv(H + SRC, sep="\t")
S = S[S.track != "track"]
S["arm"] = S.arm.str.replace("_chr21", "", regex=False).str.replace("fixed_s0", "coarse_s0", regex=False)
num = [c for c in S.columns if c not in ("track", "arm", "chrom_set")]
S[num] = S[num].astype(float)
P = S[S.chrom_set == "pooled"].set_index(["arm", "track"]).sort_index()
arms = sorted(P.index.get_level_values(0).unique())
tracks = sorted(P.loc[SEEDS[0]].index)
for a in arms:
    assert sorted(P.loc[a].index) == tracks, (a, len(P.loc[a]))
has_arm = ARM in arms
print(f"{TAG}: {len(tracks)} experiments; arms {arms}")
grp = pd.Series({e: BA.group(e) for e in tracks})
asy = pd.Series({e: BA.assay(e) for e in tracks})
sets = {"all": tracks, **{g: list(grp.index[grp == g]) for g in GROUPS if (grp == g).any()}}


def vals(a, col, hib, ix):
    v = P.loc[a].loc[ix, col].to_numpy()
    return v if hib else 100.0 * np.log(v)


def stat_row(col, hib, ix):
    g = np.array([vals(a, col, hib, ix).mean() for a in SEEDS])
    base, sd = g.mean(), g.std(ddof=1)
    r = dict(seed_sd=sd, s0=g[0] - base, s1=g[1] - base, s2=g[2] - base)
    if has_arm:
        d = vals(ARM, col, hib, ix) - np.mean([vals(a, col, hib, ix) for a in SEEDS], 0)
        better = int((d > 0).sum() if hib else (d < 0).sum())
        r = dict(effect=d.mean(), z=d.mean() / (sd * np.sqrt(4 / 3)) if sd > 0 else np.nan,
                 experiments_better=better, experiments_worse=len(ix) - better, **r)
    return r


# ---- 1. nine measures by group
rows = []
for g, ix in sets.items():
    for m in M9:
        if P[m].isna().all():
            rows.append(dict(group=g, n=len(ix), measure=m, unit="not returned by the scorer here"))
            continue
        rows.append(dict(group=g, n=len(ix), measure=m, unit="difference" if m in HIB else "percent",
                         **stat_row(m, m in HIB, ix)))
MT = pd.DataFrame(rows)
MT.to_csv(H + f"{TAG}_measures.tsv", sep="\t", index=False, float_format="%.4g")
print("\n== nine board measures at 25 bp ==")
print(MT.round(3).to_string(index=False))

# ---- 2. pooled scales by group
rows = []
for sc in SCALES:
    for g, ix in sets.items():
        for m in P5:
            col = f"{m}_{sc}"
            rows.append(dict(scale=sc, group=g, n=len(ix), measure=m,
                             unit="difference" if m in HIB else "percent",
                             mean_seeds=np.mean([P.loc[a].loc[ix, col].mean() for a in SEEDS]),
                             **({"mean_coarse": P.loc[ARM].loc[ix, col].mean()} if has_arm else {}),
                             **stat_row(col, m in HIB, ix)))
PL = pd.DataFrame(rows)
PL.to_csv(H + f"{TAG}_pooled.tsv", sep="\t", index=False, float_format="%.4g")
print("\n== correlations by scale and group ==")
print(PL[PL.measure.isin(["gwcorr", "gwspear"])].drop(columns=["s0", "s1", "s2"]).round(4).to_string(index=False))

# ---- 3. Pearson correlation by assay and scale
rows = []
for a_ in sorted(asy.unique()):
    ix = list(asy.index[asy == a_])
    for sc in SCALES:
        col = f"gwcorr_{sc}"
        rows.append(dict(assay=a_, group=grp[ix[0]], n=len(ix), scale=sc,
                         **{a: P.loc[a].loc[ix, col].mean() for a in arms}, **stat_row(col, True, ix)))
BYA = pd.DataFrame(rows)
BYA.to_csv(H + f"{TAG}_by_assay.tsv", sep="\t", index=False, float_format="%.4g")
print("\n== Pearson correlation by assay and scale (broad active and repressive) ==")
print(BYA[BYA.group.isin(["broad active", "repressive"])].drop(columns=["s0", "s1", "s2"]).round(3).to_string(index=False))

# ---- 4. second route
rows = []
for a in arms:
    for m in ("mse", "gwcorr", "gwspear"):
        x, y = P.loc[a].loc[tracks, m].to_numpy(), P.loc[a].loc[tracks, f"{m}_25bp"].to_numpy()
        rows.append(dict(arm=a, measure=m, max_abs_diff=np.abs(x - y).max()))
pd.DataFrame(rows).to_csv(H + f"{TAG}_second_route.tsv", sep="\t", index=False, float_format="%.3g")
print("\nsecond route, largest absolute difference:", max(r["max_abs_diff"] for r in rows))


# ---- 5. projected genome-wide board score
def field_score(key):
    F = BA.field(key)
    return F[F.entry == key].set_index("experiment").squashed


def project(arm):
    key = f"proj:{arm}"
    for e in BA.exps:
        for m in M8:
            base = BA.arr[(e, ANCHOR, m)]
            if e not in tracks:
                BA.arr[(e, key, m)] = base
                continue
            x = P.loc[(arm, e), m]
            ys = np.array([P.loc[(a, e), m] for a in SEEDS])
            BA.arr[(e, key, m)] = base + (x - ys.mean()) if m in HIB else base * (x / np.exp(np.log(ys).mean()))
    return field_score(key)


E = pd.DataFrame({"model_alone_true": field_score(ANCHOR)})
for a in arms:
    E[a] = project(a)
E.insert(0, "group", [BA.group(e) for e in E.index])
E.insert(0, "assay", [BA.assay(e) for e in E.index])
E.round(4).to_csv(H + f"{TAG}_per_experiment.tsv", sep="\t")
rows = []
bsets = {"all 45 (2 fills unchanged)": list(E.index), **{g: s for g, s in sets.items() if g != "all"}}
for k, ix in bsets.items():
    sv = np.array([E.loc[ix, a].mean() for a in SEEDS])
    r = dict(set=k, n=len(ix), model_alone_true=E.loc[ix, "model_alone_true"].mean(),
             seeds_projected_mean=sv.mean(), seed_sd=sv.std(ddof=1), s0=sv[0], s1=sv[1], s2=sv[2])
    if has_arm:
        c = E.loc[ix, ARM].mean()
        r.update(coarse_projected=c, effect=c - sv.mean(),
                 z=(c - sv.mean()) / (sv.std(ddof=1) * np.sqrt(4 / 3)) if sv.std() > 0 else np.nan)
    rows.append(r)
BT = pd.DataFrame(rows)
BT.to_csv(H + f"{TAG}_board.tsv", sep="\t", index=False, float_format="%.4g")
print("\n== genome-wide board score, projected ==")
print(BT.round(4).to_string(index=False))
