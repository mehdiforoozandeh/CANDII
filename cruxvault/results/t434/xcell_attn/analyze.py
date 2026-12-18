"""Cross-cell attention against the ridge blend: the pilot board and its projection on the
genome-wide validation board. Run from the repo root:

    python cruxvault/results/t434/xcell_attn/analyze.py [variant]

Inputs (all small, in this folder or in ../room_diag): pilot_scores.tsv (the frozen scorer's
measures of every arm on chr1, chr8, chr21), ../room_diag/long.tsv.gz (the genome-wide
per-bootstrap measures of the ten published entries and of the ridge shares), gw_w0.tsv (the
same for the ridge alone, all 45 experiments), ../room_diag/availability_noceil_w0.625.tsv.

Pilot statistics. (1) Paired, attention against the ridge at the same model share: mean log
ratio of each error measure and mean difference of each correlation, with a bootstrap over
experiments. (2) `field`: the organizers' combined rank of the arms among themselves.
(3) `projected`: the genome-wide board score the arm would get if its ratio to the ridge arm of
the same share were the same genome-wide as on the pilot chromosomes: each genome-wide
bootstrap value of the ridge arm is multiplied by pilot(arm) / pilot(ridge arm) (errors) or
shifted by pilot(arm) - pilot(ridge arm) (correlations), then ranked in the published field.
The same projection between ridge shares, whose true board scores are known, measures how well
the pilot chromosomes stand in for the genome.
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

H = "cruxvault/results/t434/xcell_attn/"
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA  # noqa: E402

M8, HIB, B = BA.M8, BA.HIB, BA.B
rng = np.random.default_rng(0)
VARIANT = sys.argv[1] if len(sys.argv) > 1 else "onto"
GW = {"model": "miniCANDI:w1.0_model_only", "ridge_0.625": "miniCANDI:noceil_w0.625",
      "ridge_0.25": "miniCANDI:w0.25", "ridge_0": "miniCANDI:w0.0"}
NOISE = 0.005        # chromosome-resampling SD of the genome-wide board mean (../room_diag/ROOM.md)

S = pd.read_csv(H + "pilot_scores.tsv", sep="\t")
S = S[S.track != "track"]
for m in M8 + ["var_truth"]:
    S[m] = S[m].astype(float)
P = S[S.chrom_set == "pooled"].set_index(["arm", "track"])
av = pd.read_csv("cruxvault/results/t434/room_diag/availability_noceil_w0.625.tsv", sep="\t", index_col=0)
names = dict(pd.read_csv("cruxvault/results/t434/room_diag/cell_names.csv", header=None).values)
tracks = sorted(P.loc["model"].index)
arms = sorted(P.index.get_level_values(0).unique())
print(f"pilot: {len(tracks)} experiments, arms {arms}")
for a in arms:
    assert sorted(P.loc[a].index) == tracks, a


def label(e):
    return f"{BA.assay(e)} in {names.get(e[:3], e[:3])}"


# the ridge alone, all 45 experiments, into the genome-wide table
try:
    g0 = pd.read_csv(H + "gw_w0.tsv", sep="\t")
    g0 = g0[g0.chrom_set.str.startswith("boot")]
    for (e, ), d in g0.groupby(["experiment"]):
        d = d.set_index("chrom_set")
        for m in M8:
            BA.arr[(e, GW["ridge_0"], m)] = np.array([float(d.loc[f"boot{i}", m]) for i in range(10)])
except FileNotFoundError:
    print("gw_w0.tsv absent: the ridge alone has the 37 experiments of long.tsv only")


def field_score(key):
    """{experiment: squashed combined rank of entry `key` in the published field}."""
    F = BA.field(key)
    return F[F.entry == key].set_index("experiment").squashed


def project(arm, anchor):
    """Genome-wide per-bootstrap values of `arm`, projected from the pilot ratio to `anchor`."""
    key = f"proj:{arm}<-{anchor}"
    for e in BA.exps:
        for m in M8:
            base = BA.arr[(e, GW[anchor], m)]
            if e not in tracks:                              # the 2 Average fills: unchanged
                BA.arr[(e, key, m)] = base
                continue
            x, y = P.loc[(arm, e), m], P.loc[(anchor, e), m]
            BA.arr[(e, key, m)] = base + (x - y) if m in HIB else base * (x / y)
    return field_score(key)


def boot(d):
    bs = [rng.choice(d, len(d)).mean() for _ in range(4000)]
    return np.percentile(bs, 2.5), np.percentile(bs, 97.5)


# ---- 0. how well the pilot chromosomes stand in for the genome (ridge shares, known boards)
print("\n== agreement of the pilot projection with the genome-wide board (ridge shares) ==")
rows = []
true = {a: field_score(GW[a]) for a in GW}
for arm, anchor in (("ridge_0.25", "ridge_0.625"), ("model", "ridge_0.625"), ("ridge_0", "ridge_0.25"),
                    ("ridge_0.625", "ridge_0.25"), ("model", "ridge_0.25")):
    pr = project(arm, anchor)
    c = [e for e in tracks if e in true[arm].index]
    d_true = (true[arm][c] - true[anchor][c]).to_numpy()
    d_proj = (pr[c] - true[anchor][c]).to_numpy()
    rows.append(dict(arm=arm, anchor=anchor, n=len(c), board_true=true[arm].mean(), board_projected=pr.mean(),
                     error=pr.mean() - true[arm].mean(),
                     delta_true=d_true.mean() * len(c) / len(pr), delta_projected=d_proj.mean() * len(c) / len(pr),
                     spearman_per_experiment=spearmanr(d_true, d_proj)[0],
                     sign_agree=float(np.mean(np.sign(np.round(d_true, 6)) == np.sign(np.round(d_proj, 6))))))
AG = pd.DataFrame(rows)
print(AG.round(4).to_string(index=False))
AG.round(5).to_csv(H + "pilot_agreement.tsv", sep="\t", index=False)
PROJ_ERR = float(np.abs(AG.error).max())

# ---- 1. the board table: every arm
print("\n== board (genome-wide score: true for the model and the ridge; projected for attention) ==")
variants = sorted({a.split("_")[1] for a in arms if a.startswith("attn_")})
proj = {}
rows = []
fld = {}
for e in tracks:                                             # combined rank among the arms themselves
    field = ["model", "ridge_0.625", "ridge_0.25", "ridge_0"] + [f"attn_{VARIANT}_{w}" for w in ("0.625", "0.25", "0")]
    tot = np.zeros(len(field))
    for m in M8:
        v = np.array([P.loc[(a, e), m] for a in field])
        tot += np.log(rankdata(-v if m in HIB else v) / (len(field) + 1))
    for a, r in zip(field, rankdata(tot)):
        fld.setdefault(a, {})[e] = r
for a in arms:
    if a in GW:
        sc, kind = true[a], "true"
    else:
        w = a.split("_")[2]
        sc, kind = project(a, f"ridge_{w}"), "projected"
    proj[a] = sc
    r = dict(arm=a, board=sc.mean(), kind=kind, n=len(sc),
             pilot_field_rank=np.mean(list(fld[a].values())) if a in fld else np.nan)
    for m in M8:
        r["pilot_" + m] = P.loc[a][m].median()
    rows.append(r)
BT = pd.DataFrame(rows)
print(BT.round(4).to_string(index=False))
BT.round(5).to_csv(H + "board.tsv", sep="\t", index=False)

# ---- 2. paired: attention against the ridge at the same share, on the pilot measures
print("\n== paired on the pilot chromosomes: attention minus ridge at the same model share ==")
rows = []
for v in variants:
    for w in ("0.625", "0.25", "0"):
        a, r = f"attn_{v}_{w}", f"ridge_{w}"
        row = dict(variant=v, share=w)
        wins = np.zeros(len(tracks))
        for m in M8:
            x, y = P.loc[a].loc[tracks, m].to_numpy(), P.loc[r].loc[tracks, m].to_numpy()
            d = (x - y) if m in HIB else np.log(x / y)
            lo, hi = boot(d)
            row[m] = d.mean(); row[m + "_lo"] = lo; row[m + "_hi"] = hi
            wins += (d > 0) if m in HIB else (d < 0)
        row["experiments_attention_better"] = int((wins > 4).sum())
        row["experiments_ridge_better"] = int((wins < 4).sum())
        d = (proj[a][tracks] - proj[r][tracks]).to_numpy()
        lo, hi = boot(d)
        row["board_delta_projected"] = d.sum() / len(proj[a]); row["bd_lo"] = lo * len(tracks) / len(proj[a])
        row["bd_hi"] = hi * len(tracks) / len(proj[a])
        rows.append(row)
PD_ = pd.DataFrame(rows)
print(PD_[["variant", "share", "board_delta_projected", "bd_lo", "bd_hi", "experiments_attention_better",
           "experiments_ridge_better"] + M8].round(4).to_string(index=False))
PD_.round(5).to_csv(H + "paired.tsv", sep="\t", index=False)

# ---- 3. groups and availability, selected variant
print(f"\n== by mark group and availability (board score; attention = {VARIANT}, projected) ==")
cols = ["model", "ridge_0.625", "ridge_0.25", "ridge_0"] + [f"attn_{VARIANT}_{w}" for w in ("0.625", "0.25", "0")]
E = pd.DataFrame({a: proj[a] for a in cols}).loc[tracks]
E.insert(0, "experiment", [label(e) for e in E.index])
E.insert(1, "group", [BA.group(e) for e in E.index])
E.insert(2, "n_train_cells_with_assay", av.n_train_cells_with_assay.reindex(E.index))
E.insert(3, "n_train_assays_in_cell", av.n_train_assays_in_cell.reindex(E.index))
E.round(4).to_csv(H + "per_experiment.tsv", sep="\t")
rows = []
sets = {"all 43 model experiments": E.index, **{g: E.index[E.group == g] for g in sorted(E.group.unique())},
        "assay in <= 3 training cell types": E.index[E.n_train_cells_with_assay <= 3],
        "assay in > 3 training cell types": E.index[E.n_train_cells_with_assay > 3],
        "cell type with > 12 training assays": E.index[E.n_train_assays_in_cell > 12],
        "cell type with <= 12 training assays": E.index[E.n_train_assays_in_cell <= 12]}
for k, ix in sets.items():
    rows.append(dict(set=k, n=len(ix), **{a: E.loc[ix, a].mean() for a in cols}))
G = pd.DataFrame(rows)
print(G.round(3).to_string(index=False))
G.round(4).to_csv(H + "by_group.tsv", sep="\t", index=False)

# ---- 4. helped and harmed against the model alone
print("\n== helped / harmed against the model alone (board score change beyond 0.02) ==")
TH = 0.02
hh = {}
for a in cols[1:]:
    d = E[a] - E["model"]
    hh[a] = (set(d.index[d < -TH]), set(d.index[d > TH]))
    print(f"{a:22s} helps {len(hh[a][0]):2d}  harms {len(hh[a][1]):2d}  mean change {d.mean():+.4f}")
for w in ("0.625", "0.25", "0"):
    r, a = f"ridge_{w}", f"attn_{VARIANT}_{w}"
    print(f"\nshare {w}: ridge harms {len(hh[r][1])}; of these, attention still harms {len(hh[r][1] & hh[a][1])}; "
          f"attention-only harms {len(hh[a][1] - hh[r][1])}")
    for e in sorted(hh[r][1] | hh[a][1] | hh[r][0] | hh[a][0]):
        print(f"   {label(e):62s} model {E.model[e]:.3f}  ridge {E[r][e]:.3f}  attention {E[a][e]:.3f}")
