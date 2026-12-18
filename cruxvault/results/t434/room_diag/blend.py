"""The blend clue: squashed board score by model share, per mark group and per availability bin; paired on common experiments.
Noise: SD over the ten chromosome bootstraps of the board mean, and a 2,000-draw bootstrap over experiments."""
import numpy as np, pandas as pd, sys
sys.path.insert(0, "cruxvault/results/t434/room_diag")
import board_analysis as BA
H = BA.H; rng = np.random.default_rng(0)
V = ["w1.0_model_only", "w0.8", "noceil_w0.625", "w0.45", "w0.25", "w0.1", "w0.0"]
F = {}
for v in V:
    f = BA.field("miniCANDI:" + v); f["group"] = f.experiment.map(BA.group)
    F[v] = f
av = pd.read_csv(H + "availability_noceil_w0.625.tsv", sep="\t", index_col=0)
def mine(v): return F[v][F[v].entry.str.startswith("mini")].set_index("experiment")
done = {v: set(mine(v).index) for v in V}
print("experiments scored:", {v: len(done[v]) for v in V})
common = set.intersection(*done.values()); print("common to all:", len(common))
rows = []
for v in V:
    m = mine(v).loc[sorted(common)]; a = F[v][F[v].entry == "Avocado_p0"].set_index("experiment").loc[sorted(common)]
    r = dict(variant=v, n=len(m), score=m.squashed.mean(), avocado=a.squashed.mean(), combined=m.combined.mean(),
             **{"rank_" + k: m["rank_" + k].mean() for k in ("gwcorr", "gwspear", "mse", "mse1obs", "mse1imp")})
    for g, s in m.groupby("group").squashed.mean().items(): r[g] = s
    rows.append(r)
R = pd.DataFrame(rows); print(R.round(4).to_string(index=False)); R.round(4).to_csv(H + "blend_by_group.tsv", sep="\t", index=False)
print(mine("w1.0_model_only").loc[sorted(common)].groupby("group").size().to_dict())
# paired difference model-only minus best, bootstrap over experiments
base = mine("w1.0_model_only").squashed
for v in V[1:]:
    c = sorted(done[v] & done["w1.0_model_only"]); d = (mine(v).squashed[c] - base[c]).to_numpy()
    bs = [rng.choice(d, len(d)).mean() for _ in range(2000)]
    print(f"{v:15s} minus model-only: {d.mean():+.4f}  95% over experiments [{np.percentile(bs,2.5):+.4f}, {np.percentile(bs,97.5):+.4f}] n={len(c)}  improved {int((d<0).sum())} worse {int((d>0).sum())}")
# by availability
for v in ("w1.0_model_only", "noceil_w0.625", "w0.25", "w0.0"):
    m = mine(v); c = [e for e in m.index if e in av.index]
    x = pd.DataFrame(dict(sq=m.squashed[c], ab=pd.cut(av.n_train_assays_in_cell[c], [-1, 4, 8, 12, 100], labels=["<=4", "5-8", "9-12", ">12"]),
                          cb=pd.cut(av.n_train_cells_with_assay[c], [-1, 3, 10, 25, 100], labels=["1-3", "4-10", "11-25", ">25"])))
    print(v, "by assays in cell:", x.groupby("ab", observed=True).sq.agg(["size", "mean"]).round(3).T.to_dict(), "\n   by cells with assay:", x.groupby("cb", observed=True).sq.agg(["size", "mean"]).round(3).T.to_dict())
# per-experiment table across weights
P = pd.DataFrame({v: mine(v).combined for v in V}); P["avocado"] = F["w1.0_model_only"][F["w1.0_model_only"].entry == "Avocado_p0"].set_index("experiment").combined
P.insert(0, "assay", [BA.assay(e) for e in P.index]); P.round(2).to_csv(H + "combined_rank_by_weight.tsv", sep="\t"); print(P.round(1).to_string())
