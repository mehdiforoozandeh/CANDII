"""Cross-cell diagnosis, part 1: per-experiment gap of the model alone to Avocado, from board files.
Run from the repo root: python cruxvault/results/t434/leads/xcell-diagnosis/analyze.py
Inputs (all in the repo): room_diag/long.tsv.gz (raw measures, every entry, 10 bootstraps),
capsweep/boards_w/w_*.tsv (miniCANDI by model share, with squared error over variance),
room_diag/per_experiment_w1.0_model_only.tsv (combined ranks), room_diag/train_pairs.tsv,
valboard/targets.tsv, inputs/ridge_fit_rows.tsv (similarity of the fit cells, training tracks only).
Writes per_experiment.tsv, covariates.tsv, group.tsv, tests.tsv."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr, wilcoxon
T = "cruxvault/results/t434/"
O = T + "leads/xcell-diagnosis/"
rng = np.random.default_rng(0)
L = pd.read_csv(T + "room_diag/long.tsv.gz", sep="\t")
wide = L.pivot_table(index="experiment", columns=["entry", "measure"], values="mean")
tg = pd.read_csv(T + "valboard/targets.tsv", sep="\t").set_index("track")
pe = pd.read_csv(T + "room_diag/per_experiment_w1.0_model_only.tsv", sep="\t", index_col=0)
def board(w):
    b = pd.read_csv(T + f"capsweep/boards_w/w_{w}.tsv", sep="\t")
    b = b[b.measure != "leaderboard_position"]
    return b.pivot_table(index="experiment", columns="measure", values="value")
B = {w: board(w) for w in ("1.0", "0.625", "0.25", "0.0")}
d = pd.DataFrame(index=[e for e in pe.index if e in tg.index])           # 43 with a model prediction
d["assay"], d["cell"], d["group"] = pe.assay[d.index], pe.cell[d.index], pe.group[d.index]
var = B["1.0"].mse / B["1.0"].nmse                                           # variance of the official track
d["var_truth"] = var[d.index]
ents = {"model": None, "blend25": None, "ridge": None, "avocado": "Avocado_p0", "average": "Average"}
for k, w in (("model", "1.0"), ("blend25", "0.25"), ("ridge", "0.0")):
    for m in ("gwcorr", "gwspear", "mse", "mse1obs", "combined_rank"):
        d[f"{k}_{m}"] = B[w][m][d.index]
for k in ("avocado", "average"):
    for m in ("gwcorr", "gwspear", "mse", "mse1obs"):
        d[f"{k}_{m}"] = wide[(ents[k], m)][d.index]
d["avocado_combined_rank"] = pe.avo[d.index]
d["model_board"], d["avocado_board"] = pe.mini_sq[d.index], pe.avo_sq[d.index]
for k in ents:
    r = d[f"{k}_gwcorr"]
    d[f"{k}_nmse"] = d[f"{k}_mse"] / d.var_truth                             # squared error over variance
    d[f"{k}_shape"] = 1 - r ** 2                                             # least error any height can reach at this correlation
    d[f"{k}_height"] = d[f"{k}_nmse"] - d[f"{k}_shape"]                      # excess: wrong slope and offset
    d[f"{k}_peak"] = 0.01 * d[f"{k}_mse1obs"] / d.var_truth                  # share from the top 1 % of bins by truth
    d[f"{k}_bg"] = d[f"{k}_nmse"] - d[f"{k}_peak"]                           # share from the other 99 %
# gaps: positive = the other entry is better than the model alone
for k in ("avocado", "blend25", "ridge", "average"):
    d[f"gap_{k}_gwcorr"] = d[f"{k}_gwcorr"] - d.model_gwcorr
    d[f"gap_{k}_gwspear"] = d[f"{k}_gwspear"] - d.model_gwspear
    d[f"gap_{k}_lognmse"] = np.log(d.model_nmse / d[f"{k}_nmse"])
    for p in ("nmse", "shape", "height", "peak", "bg"):
        d[f"gap_{k}_{p}"] = d[f"model_{p}"] - d[f"{k}_{p}"]
d["gap_avocado_rank"] = d.model_combined_rank - d.avocado_combined_rank
d["gap_avocado_board"] = d.model_board - d.avocado_board
d["gap_blend25_rank"] = d.model_combined_rank - d.blend25_combined_rank
d["gap_ridge_rank"] = d.model_combined_rank - d.ridge_combined_rank
# covariates, training data only
P = pd.read_csv(T + "room_diag/train_pairs.tsv", sep="\t", names=["cell", "assay", "rows"])
P = P[P.assay != "chipseq-control"]
d["n_train_cells_with_assay"] = d.assay.map(P.groupby("assay").cell.nunique()).fillna(0).astype(int)
d["n_train_assays_in_cell"] = d.cell.map(P.groupby("cell").assay.nunique()).fillna(0).astype(int)
F = pd.read_csv(O + "inputs/ridge_fit_rows.tsv", sep="\t")
F = F[F.role == "fit"]
d["sim_nearest_mean"] = F.groupby("track").similarity.mean()[d.index]
d["sim_nearest_max"] = F.groupby("track").similarity.max()[d.index]
d["depth_M"] = tg.depth_reads[d.index] / 1e6
d["read_length"] = tg.read_length[d.index]
d["run_type"] = tg.run_type[d.index]
d["extsize"] = tg.extsize[d.index]
d.round(5).to_csv(O + "per_experiment.tsv", sep="\t")

def mse_(x):
    x = np.asarray(x, float); return x.mean(), x.std(ddof=1) / np.sqrt(len(x))
def boot_rho(x, y, n=4000):
    x, y = np.asarray(x, float), np.asarray(y, float); i = rng.integers(0, len(x), (n, len(x)))
    v = [spearmanr(x[j], y[j])[0] for j in i]
    return np.nanpercentile(v, [2.5, 97.5])
rows = []
def test(name, x):
    m, se = mse_(x); x = np.asarray(x, float)
    p = wilcoxon(x)[1] if np.any(x != 0) else 1.0
    rows.append(dict(test=name, n=len(x), mean=m, se=se, median=np.median(x), n_pos=int((x > 0).sum()), n_neg=int((x < 0).sum()), wilcoxon_p=p))
print(f"n = {len(d)} experiments with a model prediction")
for k in ("avocado", "blend25", "ridge", "average"):
    for p in ("gwcorr", "gwspear", "lognmse", "nmse", "shape", "height", "peak", "bg"):
        test(f"{k} better than model alone: {p}", d[f"gap_{k}_{p}"])
test("avocado better than model alone: combined rank", d.gap_avocado_rank)
test("avocado better than model alone: board value", d.gap_avocado_board)
# Avocado against the blend and the ridge directly
for k in ("blend25", "ridge", "average"):
    for p in ("gwcorr", "gwspear", "lognmse", "shape", "height"):
        test(f"avocado better than {k}: {p}", d[f"gap_avocado_{p}"] - d[f"gap_{k}_{p}"])
pd.DataFrame(rows).round(4).to_csv(O + "tests.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).round(4).to_string())

covs = ["n_train_cells_with_assay", "n_train_assays_in_cell", "sim_nearest_mean", "sim_nearest_max", "depth_M", "read_length", "extsize"]
gaps = ["gap_avocado_rank", "gap_avocado_board", "gap_avocado_gwcorr", "gap_avocado_gwspear", "gap_avocado_lognmse", "gap_avocado_shape", "gap_avocado_height",
        "gap_blend25_rank", "gap_blend25_gwcorr", "gap_blend25_lognmse", "gap_ridge_gwcorr", "gap_average_gwcorr", "gap_average_lognmse"]
cr = []
for c in covs + ["gap_blend25_rank", "gap_ridge_rank", "gap_blend25_gwcorr", "gap_ridge_gwcorr", "gap_blend25_lognmse", "gap_ridge_lognmse", "gap_ridge_shape", "gap_ridge_height",
                 "gap_average_gwcorr", "gap_average_lognmse", "gap_average_gwspear", "gap_ridge_gwspear"]:
    for g in gaps:
        if c == g: continue
        r, p = spearmanr(d[c], d[g]); lo, hi = boot_rho(d[c], d[g], 1000)
        cr.append(dict(x=c, y=g, spearman=r, lo95=lo, hi95=hi, p=p, pearson=pearsonr(d[c], d[g])[0]))
cr = pd.DataFrame(cr); cr.round(3).to_csv(O + "covariates.tsv", sep="\t", index=False)
print(cr.round(2).to_string())
print(d[covs].corr(method="spearman").round(2).to_string())
# partial: gap on covariates jointly (rank regression, standardized)
from numpy.linalg import lstsq
def rankz(s): r = s.rank(); return (r - r.mean()) / r.std()
for g in ("gap_avocado_rank", "gap_avocado_gwcorr", "gap_avocado_lognmse"):
    X = np.column_stack([rankz(d[c]) for c in ("n_train_cells_with_assay", "n_train_assays_in_cell", "sim_nearest_mean", "depth_M")] + [np.ones(len(d))])
    y = rankz(d[g]).values; b = lstsq(X, y, rcond=None)[0]
    bs = np.array([lstsq(X[j], y[j], rcond=None)[0] for j in rng.integers(0, len(d), (2000, len(d)))])
    print("joint rank regression", g, "coef (cells with assay, assays in cell, similarity, depth):", np.round(b[:4], 2), "SE", np.round(bs.std(0)[:4], 2))
# groups
gr = []
d["cells_bin"] = pd.cut(d.n_train_cells_with_assay, [-1, 3, 10, 25, 100], labels=["assay in 1-3 training cells", "4-10", "11-25", ">25"])
d["assays_bin"] = pd.cut(d.n_train_assays_in_cell, [-1, 4, 8, 12, 100], labels=["cell has <=4 training assays", "5-8", "9-12", ">12"])
d["sim_bin"] = pd.qcut(d.sim_nearest_mean, 3, labels=["similarity low third", "middle third", "high third"])
d["run"] = d.run_type
for by in ("group", "cells_bin", "assays_bin", "sim_bin", "run"):
    for key, s in d.groupby(by, observed=True):
        r = dict(by=by, level=key, n=len(s))
        for g in ("gap_avocado_rank", "gap_avocado_board", "gap_avocado_gwcorr", "gap_avocado_gwspear", "gap_avocado_lognmse", "gap_avocado_shape", "gap_avocado_height", "gap_avocado_peak", "gap_avocado_bg",
                  "gap_blend25_rank", "gap_blend25_gwcorr", "gap_blend25_lognmse", "gap_ridge_gwcorr", "gap_average_gwcorr"):
            m, se = mse_(s[g]) if len(s) > 1 else (s[g].iloc[0], np.nan)
            r[g], r[g + "_se"] = m, se
        gr.append(r)
gr = pd.DataFrame(gr); gr.round(4).to_csv(O + "group.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(gr[["by", "level", "n", "gap_avocado_rank", "gap_avocado_rank_se", "gap_avocado_gwcorr", "gap_avocado_gwcorr_se", "gap_avocado_lognmse", "gap_avocado_lognmse_se", "gap_avocado_shape", "gap_avocado_height", "gap_blend25_rank", "gap_blend25_gwcorr", "gap_average_gwcorr"]].round(3).to_string())
print(d[["assay", "cell", "run_type", "depth_M", "n_train_cells_with_assay", "n_train_assays_in_cell", "sim_nearest_mean", "model_gwcorr", "avocado_gwcorr", "ridge_gwcorr", "blend25_gwcorr", "average_gwcorr", "model_nmse", "avocado_nmse", "blend25_nmse", "model_combined_rank", "avocado_combined_rank", "blend25_combined_rank"]].round(3).to_string())
