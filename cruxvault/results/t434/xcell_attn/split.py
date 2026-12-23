"""The ridge's gain by predictor group, on the pilot board, projected on the genome-wide board.
Run from the repo root: python cruxvault/results/t434/xcell_attn/split.py
Projection and inputs as in analyze.py (same folder): each genome-wide bootstrap value of the
shipped ridge arm at the same model share is scaled by pilot(arm) / pilot(shipped ridge arm)."""
import sys

import numpy as np
import pandas as pd

H = "cruxvault/results/t434/xcell_attn/"
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA  # noqa: E402

M8, HIB = BA.M8, BA.HIB
rng = np.random.default_rng(0)
GW = {"model": "miniCANDI:w1.0_model_only", "ridge_0.625": "miniCANDI:noceil_w0.625",
      "ridge_0.25": "miniCANDI:w0.25", "ridge_0": "miniCANDI:w0.0"}
SETS = {"same_cell": "same-cell assays only", "same_cell_average": "+ cross-cell mean",
        "full": "+ nearest cell types (full ridge, pilot fit)", "nearest": "nearest cell types only"}
W = ("0.625", "0.25", "0")
S = pd.concat([pd.read_csv(H + f, sep="\t") for f in ("pilot_scores.tsv", "split_scores.tsv")])
S = S[S.track != "track"]
for m in M8:
    S[m] = S[m].astype(float)
P = S[S.chrom_set == "pooled"].set_index(["arm", "track"])
tracks = sorted(P.loc["model"].index)
av = pd.read_csv("cruxvault/results/t434/room_diag/availability_noceil_w0.625.tsv", sep="\t", index_col=0)
g0 = pd.read_csv(H + "gw_w0.tsv", sep="\t")
g0 = g0[g0.chrom_set.str.startswith("boot")]
for e, d in g0.groupby("experiment"):
    d = d.set_index("chrom_set")
    for m in M8:
        BA.arr[(e, GW["ridge_0"], m)] = np.array([float(d.loc[f"boot{i}", m]) for i in range(10)])


def field_score(key):
    F = BA.field(key)
    return F[F.entry == key].set_index("experiment").squashed


def project(arm, anchor):
    key = f"proj:{arm}"
    for e in BA.exps:
        for m in M8:
            base = BA.arr[(e, GW[anchor], m)]
            if e in tracks:
                x, y = P.loc[(arm, e), m], P.loc[(anchor, e), m]
                base = base + (x - y) if m in HIB else base * (x / y)
            BA.arr[(e, key, m)] = base
    return field_score(key)


def ci(d, scale=1.0):
    bs = [rng.choice(d, len(d)).mean() for _ in range(4000)]
    return f"{d.mean() * scale:+.3f} [{np.percentile(bs, 2.5) * scale:+.3f}, {np.percentile(bs, 97.5) * scale:+.3f}]"


sc = {a: field_score(GW[a]) for a in GW}
for s in SETS:
    for w in W:
        a = f"split_{s}_{w}"
        assert sorted(P.loc[a].index) == tracks, a
        sc[a] = project(a, f"ridge_{w}")
n45 = len(sc["model"])
print(f"{len(tracks)} experiments; board mean over {n45}; model alone {sc['model'].mean():.4f}")
rows = []
for s, name in list(SETS.items()) + [("shipped", "shipped ridge (genome-wide fit, true board)")]:
    r = {"predictors": name}
    for w in W:
        a = f"ridge_{w}" if s == "shipped" else f"split_{s}_{w}"
        r[f"share_{w}"] = sc[a].mean()
        r[f"gain_vs_model_{w}"] = ci((sc[a][tracks] - sc["model"][tracks]).to_numpy(), len(tracks) / n45)
    rows.append(r)
T = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(T.round(4).to_string(index=False))
T.round(4).to_csv(H + "split_board.tsv", sep="\t", index=False)

print("\n== steps (board mean change, 95% bootstrap over experiments, scaled to the 45-experiment mean) ==")
rows = []
for w in W:
    f = lambda s: sc[f"split_{s}_{w}"][tracks].to_numpy()
    for label, d in (("model -> same-cell", f("same_cell") - sc["model"][tracks].to_numpy()),
                     ("same-cell -> + cross-cell mean", f("same_cell_average") - f("same_cell")),
                     ("+ cross-cell mean -> + nearest (full)", f("full") - f("same_cell_average")),
                     ("nearest only minus full", f("nearest") - f("full")),
                     ("nearest only minus same-cell only", f("nearest") - f("same_cell")),
                     ("full (pilot fit) minus shipped ridge", f("full") - sc[f"ridge_{w}"][tracks].to_numpy())):
        rows.append(dict(share=w, step=label, change=ci(d, len(tracks) / n45),
                         better=int((d < -1e-9).sum()), worse=int((d > 1e-9).sum())))
ST = pd.DataFrame(rows)
print(ST.to_string(index=False))
ST.to_csv(H + "split_steps.tsv", sep="\t", index=False)

print("\n== by mark group and availability (board mean of the set) ==")
E = pd.DataFrame({a: sc[a] for a in sc}).loc[tracks]
E.insert(0, "group", [BA.group(e) for e in E.index])
E.insert(1, "n_cells", av.n_train_cells_with_assay.reindex(E.index))
E.insert(2, "n_assays", av.n_train_assays_in_cell.reindex(E.index))
E.round(4).to_csv(H + "split_per_experiment.tsv", sep="\t")
sets = {"all 43": E.index, **{g: E.index[E.group == g] for g in sorted(E.group.unique())},
        "assay in <= 3 training cell types": E.index[E.n_cells <= 3],
        "cell type with > 12 training assays": E.index[E.n_assays > 12],
        "cell type with <= 12 training assays": E.index[E.n_assays <= 12]}
rows = []
for w in W:
    for k, ix in sets.items():
        r = dict(share=w, set=k, n=len(ix), model=E.loc[ix, "model"].mean())
        for s in SETS:
            r[s] = E.loc[ix, f"split_{s}_{w}"].mean()
        r["shipped"] = E.loc[ix, f"ridge_{w}"].mean()
        d = (E.loc[ix, f"split_same_cell_{w}"] - E.loc[ix, f"split_nearest_{w}"]).to_numpy()
        r["same_cell_minus_nearest"] = ci(d) if len(ix) > 2 else f"{d.mean():+.3f}"
        rows.append(r)
G = pd.DataFrame(rows)
print(G.round(3).to_string(index=False))
G.round(4).to_csv(H + "split_by_group.tsv", sep="\t", index=False)
