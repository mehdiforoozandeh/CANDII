"""Attention inside the model against the unchanged model, on the pilot chromosomes.

Run from the repo root (pandas and scipy needed):

    python cruxvault/results/t434/leads/attn-inmodel/analyze.py

Input: pilot_scores.tsv in this folder (the frozen scorer's measures of every arm on chr1, chr8 and
chr21, pooled; written by slurm/t434/attn_inmodel_job.sh score and collected by collect.sh), and
../../room_diag (the genome-wide per-bootstrap measures of the published entries, the helper
board_analysis.py, the availability table).

Arms: `attn` = the model with the attention pathway, seed 0; `base_s0`, `base_s1`, `base_s2` = the
unchanged model, one seed each; `<arm>_ridge_0.25` = that arm blended with the neighbour-cell ridge
regression at model share 0.25; `ridge` = the ridge regression alone.

Statistics.
(1) paired.tsv: for each pair (arm, reference), the mean over experiments of log(arm / reference) of
    each error measure and of arm - reference of each correlation, with a bootstrap interval over
    experiments. The pairs base_s1 and base_s2 against base_s0 give the seed-to-seed spread of the
    same statistic.
(2) board.tsv: the organizers' combined rank of the arms among themselves on the pilot chromosomes
    (`pilot_field_rank`, lower is better), and `board_projected`: the genome-wide board score the
    arm would get if its ratio to its reference were the same genome-wide as on the pilot
    chromosomes. The reference's genome-wide per-bootstrap values (the 3-seed model, or the blend
    at share 0.25) are multiplied by pilot(arm) / pilot(reference) and ranked in the published field.
    The same projection applied to base_s1 and base_s2 gives the seed spread of the projected score.
(3) by_group.tsv and per_experiment.tsv: the projected board score by mark group and by the number
    of training cell types that carry the assay.
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

H = "cruxvault/results/t434/leads/attn-inmodel/"
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA  # noqa: E402

M8, HIB = BA.M8, BA.HIB
rng = np.random.default_rng(0)
GW_MODEL, GW_BLEND = "miniCANDI:w1.0_model_only", "miniCANDI:w0.25"

S = pd.read_csv(H + "pilot_scores.tsv", sep="\t")
S = S[S.track != "track"]
for m in M8 + ["var_truth"]:
    S[m] = S[m].astype(float)
P = S[S.chrom_set == "pooled"].set_index(["arm", "track"])
arms = sorted(P.index.get_level_values(0).unique())
tracks = sorted(P.loc["base_s0"].index)
for a in arms:
    assert sorted(P.loc[a].index) == tracks, (a, len(P.loc[a]))
print(f"pilot: {len(tracks)} experiments, arms {arms}")
av = pd.read_csv("cruxvault/results/t434/room_diag/availability_noceil_w0.625.tsv", sep="\t", index_col=0)
names = dict(pd.read_csv("cruxvault/results/t434/room_diag/cell_names.csv", header=None).values)
SEEDS = [a for a in ("base_s1", "base_s2") if a in arms]


def label(e):
    return f"{BA.assay(e)} in {names.get(e[:3], e[:3])}"


def field_score(key):
    F = BA.field(key)
    return F[F.entry == key].set_index("experiment").squashed


def project(arm, ref, gw):
    key = f"proj:{arm}<-{ref}"
    for e in BA.exps:
        for m in M8:
            base = BA.arr[(e, gw, m)]
            if e not in tracks:                      # the experiments the model does not predict
                BA.arr[(e, key, m)] = base
                continue
            x, y = P.loc[(arm, e), m], P.loc[(ref, e), m]
            BA.arr[(e, key, m)] = base + (x - y) if m in HIB else base * (x / y)
    return field_score(key)


def boot(d):
    bs = [rng.choice(d, len(d)).mean() for _ in range(4000)]
    return np.percentile(bs, 2.5), np.percentile(bs, 97.5)


# ---- board: true genome-wide scores of the references, projected scores of the arms
true_model, true_blend = field_score(GW_MODEL), field_score(GW_BLEND)
proj = {"base_s0": project("base_s0", "base_s0", GW_MODEL)}
ref_of = {"base_s0": ("base_s0", GW_MODEL)}
for a in ["attn"] + SEEDS:
    proj[a] = project(a, "base_s0", GW_MODEL); ref_of[a] = ("base_s0", GW_MODEL)
if "base_s0_ridge_0.25" in arms:
    proj["base_s0_ridge_0.25"] = project("base_s0_ridge_0.25", "base_s0_ridge_0.25", GW_BLEND)
    for a in ["attn_ridge_0.25"] + [s + "_ridge_0.25" for s in SEEDS]:
        if a in arms:
            proj[a] = project(a, "base_s0_ridge_0.25", GW_BLEND)
    for a in ("ridge",):
        if a in arms:
            proj[a] = project(a, "base_s0_ridge_0.25", GW_BLEND)
assert abs(proj["base_s0"].mean() - true_model.mean()) < 1e-12
fld = {}
for e in tracks:
    tot = np.zeros(len(arms))
    for m in M8:
        v = np.array([P.loc[(a, e), m] for a in arms])
        tot += np.log(rankdata(-v if m in HIB else v) / (len(arms) + 1))
    for a, r in zip(arms, rankdata(tot)):
        fld.setdefault(a, {})[e] = r
rows = []
for a in arms:
    r = dict(arm=a, board_projected=proj[a].mean() if a in proj else np.nan, n_board=len(true_model),
             pilot_field_rank=np.mean(list(fld[a].values())))
    for m in M8:
        r["pilot_median_" + m] = P.loc[a][m].median()
    rows.append(r)
BT = pd.DataFrame(rows)
print("\n== board (projected genome-wide score; lower is better) ==")
print(f"true genome-wide: 3-seed model alone {true_model.mean():.4f}, blend at share 0.25 {true_blend.mean():.4f}")
print(BT.round(4).to_string(index=False))
BT.round(5).to_csv(H + "board.tsv", sep="\t", index=False)

# ---- paired statistics
pairs = [("attn", "base_s0")] + [(s, "base_s0") for s in SEEDS]
if "attn_ridge_0.25" in arms:
    pairs += [("attn_ridge_0.25", "base_s0_ridge_0.25"), ("attn", "base_s0_ridge_0.25"),
              ("attn", "ridge"), ("base_s0_ridge_0.25", "base_s0")]
    pairs += [(s + "_ridge_0.25", "base_s0_ridge_0.25") for s in SEEDS if s + "_ridge_0.25" in arms]
rows = []
for a, r in pairs:
    row = dict(arm=a, reference=r)
    wins = np.zeros(len(tracks))
    for m in M8:
        x, y = P.loc[a].loc[tracks, m].to_numpy(), P.loc[r].loc[tracks, m].to_numpy()
        d = (x - y) if m in HIB else np.log(x / y)
        lo, hi = boot(d)
        row[m] = d.mean(); row[m + "_lo"] = lo; row[m + "_hi"] = hi
        wins += (d > 0) if m in HIB else (d < 0)
    row["experiments_arm_better"] = int((wins > 4).sum())
    row["experiments_reference_better"] = int((wins < 4).sum())
    if a in proj and r in proj:
        d = (proj[a][tracks] - proj[r][tracks]).to_numpy()
        lo, hi = boot(d)
        k = len(tracks) / len(proj[a])
        row["board_delta_projected"] = d.mean() * k; row["bd_lo"] = lo * k; row["bd_hi"] = hi * k
    rows.append(row)
PD_ = pd.DataFrame(rows)
print("\n== paired on the pilot chromosomes: arm against reference (errors: mean log ratio, negative = arm "
      "better; correlations: mean difference, positive = arm better) ==")
print(PD_[["arm", "reference", "board_delta_projected", "bd_lo", "bd_hi", "experiments_arm_better",
           "experiments_reference_better"] + M8].round(4).to_string(index=False))
PD_.round(5).to_csv(H + "paired.tsv", sep="\t", index=False)

# ---- groups and availability
cols = [a for a in ["base_s0"] + SEEDS + ["attn", "base_s0_ridge_0.25", "attn_ridge_0.25", "ridge"] if a in proj]
E = pd.DataFrame({a: proj[a] for a in cols}).loc[tracks]
E.insert(0, "label", [label(e) for e in E.index])
E.insert(1, "group", [BA.group(e) for e in E.index])
E.insert(2, "n_train_cells_with_assay", av.n_train_cells_with_assay.reindex(E.index))
E.insert(3, "n_train_assays_in_cell", av.n_train_assays_in_cell.reindex(E.index))
for m in ("mse", "gwcorr"):
    x, y = P.loc["attn"].loc[tracks, m], P.loc["base_s0"].loc[tracks, m]
    E[f"pilot_{m}_attn_vs_base_s0"] = (x - y) if m in HIB else np.log(x / y)
E.round(4).to_csv(H + "per_experiment.tsv", sep="\t")
sets = {"all 43 model experiments": E.index, **{g: E.index[E.group == g] for g in sorted(E.group.unique())},
        "assay in <= 3 training cell types": E.index[E.n_train_cells_with_assay <= 3],
        "assay in > 3 training cell types": E.index[E.n_train_cells_with_assay > 3],
        "cell type with > 12 training assays": E.index[E.n_train_assays_in_cell > 12],
        "cell type with <= 12 training assays": E.index[E.n_train_assays_in_cell <= 12]}
rows = []
for k, ix in sets.items():
    r = dict(set=k, n=len(ix), **{a: E.loc[ix, a].mean() for a in cols})
    r["attn_minus_base_s0"] = r["attn"] - r["base_s0"]
    if SEEDS:
        r["seed_spread_max_abs"] = max(abs(r[s] - r["base_s0"]) for s in SEEDS)
    r["pilot_log_mse_ratio_attn_vs_base_s0"] = E.loc[ix, "pilot_mse_attn_vs_base_s0"].mean()
    r["pilot_gwcorr_diff_attn_vs_base_s0"] = E.loc[ix, "pilot_gwcorr_attn_vs_base_s0"].mean()
    rows.append(r)
G = pd.DataFrame(rows)
print("\n== by mark group and availability (projected board score) ==")
print(G.round(4).to_string(index=False))
G.round(5).to_csv(H + "by_group.tsv", sep="\t", index=False)
