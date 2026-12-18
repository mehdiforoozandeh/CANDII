"""Shape-only blend on the validation board (pilot chromosomes, projected to the genome-wide board).
Run from the repo root: python cruxvault/results/t434/leads/xcell-design/board_analyze.py
Inputs: board_scores.tsv (the frozen scorer's measures of the five arms on chr1, chr8, chr21;
gathered from Fir /scratch/mforooz/t434/leads/xcell-design/board/scores), ../../room_diag/long.tsv.gz
and board_analysis.py (genome-wide per-bootstrap measures of the ten published entries and of our
entries). Projection as in the bigger-model and attention leads: each genome-wide bootstrap value of
the model alone is multiplied by pilot(arm) / pilot(model) (errors) or shifted by the difference
(correlations), then ranked among the ten published entries.
Outputs: board_by_group.tsv, board_per_experiment.tsv, board_paired.tsv, board_kms11.tsv."""
import sys
import numpy as np
import pandas as pd

H = "cruxvault/results/t434/leads/xcell-design/"
RD = "cruxvault/results/t434/room_diag/"
sys.path.insert(0, RD)
import board_analysis as BA  # noqa: E402

M8, HIB = BA.M8, BA.HIB
GW_MODEL = "miniCANDI:w1.0_model_only"
ARMS = ["model", "blend_0.625", "qm_0.625", "blend_0.25", "qm_0.25"]
rng = np.random.default_rng(0)
A = pd.read_csv(H + "board_scores.tsv", sep="\t")
A = A[A.track != "track"]
for m in M8:
    A[m] = A[m].astype(float)
S = A[A.chrom_set == "pooled"]
P = S.set_index(["arm", "track"])
tracks = sorted(P.loc["model"].index)
for a in ARMS:
    assert sorted(P.loc[a].index) == tracks, (a, len(P.loc[a]))
print(f"{len(tracks)} experiments; arms {ARMS}")


def boot(d, n=4000):
    bs = [rng.choice(d, len(d)).mean() for _ in range(n)]
    return np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def field_scores(key):
    F = BA.field(key)
    return F[F.entry == key].set_index("experiment")


def project(arm):
    key = f"proj:{arm}"
    for e in BA.exps:
        for m in M8:
            base = BA.arr[(e, GW_MODEL, m)]
            if e not in tracks:
                BA.arr[(e, key, m)] = base
                continue
            x, y = P.loc[(arm, e), m], P.loc[("model", e), m]
            BA.arr[(e, key, m)] = base + (x - y) if m in HIB else base * (x / y)
    return field_scores(key)


proj = {a: project(a) for a in ARMS}
true = {k: field_scores(k).squashed.mean() for k in (GW_MODEL, "miniCANDI:noceil_w0.625", "miniCANDI:w0.25")}
print("projection check (45 experiments): projected", {a: round(proj[a].squashed.mean(), 4) for a in ARMS})
print("true genome-wide boards:", {k: round(v, 4) for k, v in true.items()})
E = pd.DataFrame({a: proj[a].squashed for a in ARMS}).loc[tracks]
C = pd.DataFrame({a: proj[a].combined for a in ARMS}).loc[tracks]
av = pd.read_csv(RD + "availability_noceil_w0.625.tsv", sep="\t", index_col=0)
nac = av.n_train_assays_in_cell.reindex(E.index)
groups = {"all 43 model experiments": E.index}
for g in ["sharp active", "other acetylation / H2A.Z", "broad active", "repressive", "accessibility"]:
    groups[g] = E.index[[BA.group(e) == g for e in E.index]]
groups["cell type with > 12 training assays"] = E.index[nac > 12]
groups["cell type with <= 12 training assays"] = E.index[nac <= 12]
groups["43 without the two KMS-11 experiments"] = E.index[[e not in ("C25M26", "C25M21") for e in E.index]]
rows = []
for k, ix in groups.items():
    r = {"set": k, "n": len(ix)}
    for a in ARMS:
        r["board_" + a] = E.loc[ix, a].mean()
    for a in ARMS:
        r["rank_" + a] = C.loc[ix, a].mean()
    for a, b in (("qm_0.625", "blend_0.625"), ("qm_0.25", "blend_0.25"), ("qm_0.625", "model"), ("qm_0.25", "model"),
                 ("blend_0.625", "model"), ("blend_0.25", "model")):
        d = (E.loc[ix, a] - E.loc[ix, b]).to_numpy()
        lo, hi = boot(d) if len(d) > 1 else (np.nan, np.nan)
        r[f"{a}_minus_{b}"] = d.mean(); r[f"{a}_minus_{b}_lo"] = lo; r[f"{a}_minus_{b}_hi"] = hi
    rows.append(r)
G = pd.DataFrame(rows)
G.round(4).to_csv(H + "board_by_group.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("\n== projected board mean per set (lower is better) ==")
print(G[["set", "n"] + ["board_" + a for a in ARMS]].round(4).to_string(index=False))
print("\n== mean combined rank of 11 ==")
print(G[["set", "n"] + ["rank_" + a for a in ARMS]].round(2).to_string(index=False))
print("\n== differences with 95% bootstrap intervals over experiments (all 43) ==")
g0 = G.iloc[0]
for c in G.columns:
    if "_minus_" in c and not c.endswith(("_lo", "_hi")):
        print(f"  {c}: {g0[c]:+.4f} [{g0[c + '_lo']:+.4f}, {g0[c + '_hi']:+.4f}]")
print("board mean on all 45 (projected):", {a: round(proj[a].squashed.mean(), 4) for a in ARMS})
E2 = E.copy()
E2.insert(0, "group", [BA.group(e) for e in E.index]); E2.insert(1, "assay", [BA.assay(e) for e in E.index])
for a in ARMS:
    E2["rank_" + a] = C[a]
E2.round(4).to_csv(H + "board_per_experiment.tsv", sep="\t")
# paired pilot measures (no projection): mean log ratio (errors) or difference (correlations)
rows = []
for a, b in (("blend_0.625", "model"), ("qm_0.625", "model"), ("blend_0.25", "model"), ("qm_0.25", "model"),
             ("qm_0.625", "blend_0.625"), ("qm_0.25", "blend_0.25")):
    r = {"arm": a, "against": b}
    for m in M8:
        x, y = P.loc[a].loc[tracks, m].to_numpy(), P.loc[b].loc[tracks, m].to_numpy()
        d = (x - y) if m in HIB else np.log(x / y)
        r[m] = d.mean(); r[m + "_se"] = d.std(ddof=1) / np.sqrt(len(d))
    rows.append(r)
PA = pd.DataFrame(rows)
PA.round(4).to_csv(H + "board_paired.tsv", sep="\t", index=False)
print("\n== paired pilot measures: mean log ratio (errors; negative is better) or difference (correlations) ==")
print(PA[["arm", "against"] + M8].round(4).to_string(index=False))
print(PA[["arm", "against"] + [m + "_se" for m in M8]].round(4).to_string(index=False))
# the two KMS-11 experiments, per chromosome (the defective H3K4me3 input has reads on chr1 only)
K = A[A.track.isin(["C25M26", "C25M21"])][["track", "arm", "chrom_set", "gwcorr", "gwspear", "mse", "mse1obs"]]
K.to_csv(H + "board_kms11.tsv", sep="\t", index=False)
print("\n== KMS-11 experiments (C25M26 = paired-end H3K9ac; C25M21 = H3K4me2, defective truth) ==")
print(K.round(4).to_string(index=False))
print(E2.loc[["C25M26", "C25M21"]].round(4).to_string())
