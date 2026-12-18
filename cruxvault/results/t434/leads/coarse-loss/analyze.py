"""Coarse-scale loss lead: the pilot comparison. Run from the repo root:

    python cruxvault/results/t434/leads/coarse-loss/analyze.py

Input: pilot_scores.tsv in this folder (the per-target score files of
`tools.t434.coarse_loss score`, concatenated; chr1, chr8, chr21), and ../../room_diag (the
genome-wide per-bootstrap measures of the ten published entries and of the model alone).
Arms: `base_s0` (the unchanged model, seed 0), `coarse_s0` (the same configuration with the
coarse-scale loss term, seed 0), and, when present, `base_s1` and `base_s2` (the unchanged
model, other seeds: the seed-to-seed noise of every statistic).

Output tables, all in this folder:
  measures.tsv       nine measures: median per arm, paired effect against base_s0 with a
                     bootstrap interval over experiments, wins, and the same effect for the
                     other seeds of the unchanged model (the noise)
  by_group.tsv       the paired effect of every measure by mark group
  pooled.tsv         five measures at 25 bp, 1 kb and 5 kb (prediction and truth averaged over
                     blocks), paired effect by mark group
  board.tsv          the genome-wide board score by mark group: the model alone (true), and each
                     arm projected from its pilot ratio to base_s0
  per_experiment.tsv projected board score of each experiment and arm
  second_route.tsv   the frozen scorer's mse, gwcorr and gwspear against this lead's own numpy
                     values at block size 1

Paired effect: for an error measure, the mean over experiments of log(arm / base_s0), shown in
percent (negative is better); for a correlation, the mean difference (positive is better).
Projection (the method of ../../xcell_attn/analyze.py): each genome-wide bootstrap value of the
model alone is multiplied by pilot(arm) / pilot(base_s0) (errors) or shifted by the pilot
difference (correlations), then ranked among the ten published entries. The genome-wide model
alone is the mean of three seeds; the pilot ratio comes from single seeds.
"""
import sys

import numpy as np
import pandas as pd

H = "cruxvault/results/t434/leads/coarse-loss/"
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA  # noqa: E402

M9 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs", "mse1imp"]
M8, HIB = BA.M8, BA.HIB
P5 = ["mse", "gwcorr", "gwspear", "mse1obs", "mse1imp"]
SCALES = ["25bp", "1kb", "5kb"]
ANCHOR = "miniCANDI:w1.0_model_only"
REF = "base_s0"
GROUPS = ["sharp active", "broad active", "repressive", "accessibility", "other acetylation / H2A.Z"]
rng = np.random.default_rng(0)

S = pd.read_csv(H + "pilot_scores.tsv", sep="\t")
S = S[S.track != "track"]
num = [c for c in S.columns if c not in ("track", "arm", "chrom_set")]
S[num] = S[num].astype(float)
P = S[S.chrom_set == "pooled"].set_index(["arm", "track"]).sort_index()
arms = sorted(P.index.get_level_values(0).unique())
tracks = sorted(P.loc[REF].index)
others = [a for a in arms if a != REF and sorted(P.loc[a].index) == tracks]
skipped = [a for a in arms if a != REF and a not in others]
print(f"pilot: {len(tracks)} experiments; arms {[REF] + others}; incomplete arms skipped: {skipped}")
grp = pd.Series({e: BA.group(e) for e in tracks})
sets = {"all": tracks, **{g: list(grp.index[grp == g]) for g in GROUPS if (grp == g).any()}}


def effect(a, col, hib, ix):
    x, y = P.loc[a].loc[ix, col].to_numpy(), P.loc[REF].loc[ix, col].to_numpy()
    return (x - y) if hib else 100.0 * np.log(x / y)


def boot(d):
    if len(d) < 3:
        return np.nan, np.nan
    bs = rng.choice(d, (4000, len(d))).mean(1)
    return np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def row_effect(a, col, hib, ix):
    d = effect(a, col, hib, ix)
    lo, hi = boot(d)
    better = int((d > 0).sum() if hib else (d < 0).sum())
    return dict(effect=d.mean(), lo=lo, hi=hi, better=better, worse=len(d) - better)


# ---- 1. nine measures, all experiments
rows = []
for m in M9:
    r = dict(measure=m, unit="difference" if m in HIB else "percent",
             **{f"median_{a}": P.loc[a].loc[tracks, m].median() for a in [REF] + others})
    for a in others:
        r.update({f"{a}_{k}": v for k, v in row_effect(a, m, m in HIB, tracks).items()})
    rows.append(r)
MT = pd.DataFrame(rows)
MT.to_csv(H + "measures.tsv", sep="\t", index=False, float_format="%.5g")
print("\n== nine measures, 43 experiments (effect against base_s0) ==")
print(MT.round(4).to_string(index=False))

# ---- 2. by mark group
rows = []
for g, ix in sets.items():
    for m in M9:
        for a in others:
            rows.append(dict(group=g, n=len(ix), measure=m, arm=a, **row_effect(a, m, m in HIB, ix)))
BG = pd.DataFrame(rows)
BG.to_csv(H + "by_group.tsv", sep="\t", index=False, float_format="%.5g")
print("\n== paired effect by mark group (rows: measure; columns: group; arm coarse_s0) ==")
if "coarse_s0" in others:
    print(BG[BG.arm == "coarse_s0"].pivot(index="measure", columns="group", values="effect")
          .loc[M9, list(sets)].round(3).to_string())

# ---- 3. pooled scales
if f"mse_{SCALES[0]}" in P.columns:
    rows = []
    for sc in SCALES:
        for g, ix in sets.items():
            for m in P5:
                for a in others:
                    rows.append(dict(scale=sc, group=g, n=len(ix), measure=m, arm=a,
                                     median_base=P.loc[REF].loc[ix, f"{m}_{sc}"].median(),
                                     median_arm=P.loc[a].loc[ix, f"{m}_{sc}"].median(),
                                     **row_effect(a, f"{m}_{sc}", m in HIB, ix)))
    PL = pd.DataFrame(rows)
    PL.to_csv(H + "pooled.tsv", sep="\t", index=False, float_format="%.5g")
    if "coarse_s0" in others:
        print("\n== pooled scales: paired effect of coarse_s0 (rows: scale, measure; columns: group) ==")
        print(PL[PL.arm == "coarse_s0"].pivot(index=["scale", "measure"], columns="group", values="effect")
              .loc[[(s, m) for s in SCALES for m in P5], list(sets)].round(3).to_string())
    # second route
    rows = []
    for a in [REF] + others:
        for m in ("mse", "gwcorr", "gwspear"):
            x, y = P.loc[a].loc[tracks, m].to_numpy(), P.loc[a].loc[tracks, f"{m}_25bp"].to_numpy()
            rows.append(dict(arm=a, measure=m, max_abs_diff=np.abs(x - y).max(),
                             max_rel_diff=(np.abs(x - y) / np.abs(x).clip(1e-12)).max()))
    SR = pd.DataFrame(rows)
    SR.to_csv(H + "second_route.tsv", sep="\t", index=False, float_format="%.3g")
    print("\n== second route: frozen scorer against own numpy at block size 1 ==")
    print(SR.to_string(index=False))


# ---- 4. projected genome-wide board score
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
            x, y = P.loc[(arm, e), m], P.loc[(REF, e), m]
            BA.arr[(e, key, m)] = base + (x - y) if m in HIB else base * (x / y)
    return field_score(key)


true = field_score(ANCHOR)
E = pd.DataFrame({"model_alone_true": true})
for a in others:
    E[a + "_projected"] = project(a)
E.insert(0, "group", [BA.group(e) for e in E.index])
E.insert(0, "assay", [BA.assay(e) for e in E.index])
E.round(4).to_csv(H + "per_experiment.tsv", sep="\t")
rows = []
bsets = {"all 45 (2 fills unchanged)": list(E.index), "43 model experiments": tracks, **{g: s for g, s in sets.items() if g != "all"}}
for k, ix in bsets.items():
    r = dict(set=k, n=len(ix), model_alone_true=E.loc[ix, "model_alone_true"].mean())
    for a in others:
        d = (E.loc[ix, a + "_projected"] - E.loc[ix, "model_alone_true"]).to_numpy()
        lo, hi = boot(d)
        r.update({a + "_projected": E.loc[ix, a + "_projected"].mean(), a + "_delta": d.mean(),
                  a + "_delta_lo": lo, a + "_delta_hi": hi})
    rows.append(r)
BT = pd.DataFrame(rows)
BT.to_csv(H + "board.tsv", sep="\t", index=False, float_format="%.5g")
print("\n== genome-wide board score (combined rank, lower is better): true and projected ==")
print(BT.round(4).to_string(index=False))
