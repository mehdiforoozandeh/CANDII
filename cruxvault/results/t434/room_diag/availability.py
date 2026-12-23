"""Relate per-experiment standing to availability covariates. train_pairs.tsv = (cell, assay, rows) with in_eic=train
from the eic_v1_3 measurement table on Fir; cell and assay there are names, so map through targets.tsv."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
H = "cruxvault/results/t434/room_diag/"
P = pd.read_csv(H + "train_pairs.tsv", sep="\t", names=["cell", "assay", "rows"])
P = P[P.assay != "chipseq-control"]
T = pd.read_csv("cruxvault/results/t434/valboard/targets.tsv", sep="\t").set_index("track")
print("training pairs:", len(P), "cells", P.cell.nunique(), "assays", P.assay.nunique(), "| sample:", P.head(3).values.tolist(), "| target cell ids:", T.cell.head(3).tolist())
ncell = P.groupby("assay").cell.nunique(); nassay = P.groupby("cell").assay.nunique()
for v in ("noceil_w0.625", "w1.0_model_only"):
    d = pd.read_csv(H + f"per_experiment_{v}.tsv", sep="\t", index_col=0)
    d = d[d.index.isin(T.index)]
    d["n_train_cells_with_assay"] = T.assay[d.index].map(ncell).fillna(0).values
    d["n_train_assays_in_cell"] = T.cell[d.index].map(nassay).fillna(0).values
    d["depth_M"] = T.depth_reads[d.index].values / 1e6; d["read_length"] = T.read_length[d.index].values
    d["gap_vs_avocado"] = d.mini - d.avo
    print("\n==", v)
    for c in ("n_train_cells_with_assay", "n_train_assays_in_cell", "depth_M", "read_length"):
        for y in ("mini", "avo", "gap_vs_avocado", "mini_mse1imp", "mini_gwcorr"):
            r, p = spearmanr(d[c], d[y]); print(f"spearman {c:26s} vs {y:16s} rho={r:+.2f} p={p:.3f}")
    d["cells_bin"] = pd.cut(d.n_train_cells_with_assay, [-1, 3, 10, 25, 100], labels=["1-3", "4-10", "11-25", ">25"])
    d["assays_bin"] = pd.cut(d.n_train_assays_in_cell, [-1, 4, 8, 12, 100], labels=["<=4", "5-8", "9-12", ">12"])
    for b in ("cells_bin", "assays_bin"):
        print(d.groupby(b, observed=True).agg(n=("mini", "size"), mini=("mini", "mean"), avocado=("avo", "mean"), mini_sq=("mini_sq", "mean"), avo_sq=("avo_sq", "mean"),
                                 mini_gwcorr_rank=("mini_gwcorr", "mean"), mini_1imp=("mini_mse1imp", "mean")).round(2).to_string())
    if v == "noceil_w0.625":
        print(d[["assay", "group", "n_train_cells_with_assay", "n_train_assays_in_cell", "depth_M", "mini", "avo"]].sort_values("mini").round(1).to_string())
        d.round(3).to_csv(H + "availability_noceil_w0.625.tsv", sep="\t")
