"""Figures of the source-detection test (SOURCE_DETECTION.md), from the result tables only.

usage: srcdet_plot.py RESULTS_DIR
Writes RESULTS_DIR/srcdet_auc.png (AUC per comparison, with the controls) and RESULTS_DIR/srcdet_topfeature.png
(the per-pair shift of the top features, main comparison against the controls).
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

R = sys.argv[1]
L = pd.read_csv(f"{R}/srcdet_auc_lopo.tsv", sep="\t")
Wt = pd.read_csv(f"{R}/srcdet_within.tsv", sep="\t")
LABEL = {"ctrl_a_halves": "(a) half 2 vs half 1", "ctrl_b_countspace": "(b) track 2 vs track 1\ncount space only",
         "ctrl_c_pipeline": "(c) track 3 vs track 2\nChIP-Atlas pipeline only", "main": "main: track 3 vs track 1\n(depth-matched)",
         "main_unmatched": "track 3 vs track 1\n(full depth)",
         "ctrl_d_between_experiments": "(d) two experiments,\nsame assay"}
ORDER = ["ctrl_a_halves", "ctrl_b_countspace", "ctrl_c_pipeline", "main", "main_unmatched"]
fig, axes = plt.subplots(1, 3, figsize=(15, 5.6), sharey=True)
for ax, (title, df, comps) in zip(axes, [
        ("Leave-one-pair-out, 2.5 kb windows", L[(L.W == 100) & (L.stratum == "all") & (L.method == "lr") & (L.group == "main")], ORDER),
        ("Leave-one-pair-out, 25 kb windows", L[(L.W == 1000) & (L.stratum == "all") & (L.method == "lr") & (L.group == "main")], ORDER),
        ("Within one pair (chromosome split), 2.5 kb", Wt[Wt.W == 100], ORDER + ["ctrl_d_between_experiments"])]):
    for j, fset in enumerate(["raw", "norm"] + (["spec"] if "Leave" in title else [])):
        for i, c in enumerate(comps):
            v = df[(df.comparison == c) & (df.fset == fset)].auc.dropna().values
            x = i + (j - 1) * 0.25
            ax.scatter(np.full(v.size, x) + np.random.default_rng(0).uniform(-0.06, 0.06, v.size), v, s=9, alpha=0.6,
                       color=["#1f77b4", "#ff7f0e", "#2ca02c"][j], label=fset if i == 0 else None)
            if v.size:
                ax.plot([x - 0.1, x + 0.1], [np.median(v)] * 2, color="k", lw=2)
    ax.axhline(0.5, color="grey", ls=":")
    ax.set_xticks(range(len(comps))); ax.set_xticklabels([LABEL[c] for c in comps], fontsize=7, rotation=35, ha="right")
    ax.set_title(title, fontsize=10); ax.set_ylim(0.3, 1.02)
axes[0].set_ylabel("AUC (one dot per held-out pair; bar = median)")
axes[0].legend(title="feature set", fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig(f"{R}/srcdet_auc.png", dpi=110)

E = pd.read_csv(f"{R}/srcdet_effect_pairs.tsv", sep="\t")
P = pd.read_csv(f"{R}/srcdet_pairs.tsv", sep="\t")[["srx", "layout"]]
E = E.merge(P)
top = ["odd", "zero", "acf2", "acf7", "nearmask"]
comps = ["ctrl_a_halves", "ctrl_c_pipeline", "ctrl_b_countspace", "main"]
fig, axes = plt.subplots(1, len(top), figsize=(3.6 * len(top), 3.9), sharey=False)
for ax, f in zip(axes, top):
    for i, c in enumerate(comps):
        for k, lay in enumerate(["SE", "PE"]):
            v = E[(E.W == 1000) & (E.comparison == c) & (E.stratum == "all") & (E.feature == f) & (E.group == "main")
                  & (E.layout == lay)].cohen_d.values
            x = i + (k - 0.5) * 0.3
            ax.scatter(np.full(v.size, x), v, s=10, alpha=0.7, color=["#1f77b4", "#d62728"][k], label=lay if i == 0 else None)
            if v.size:
                ax.plot([x - 0.1, x + 0.1], [np.median(v)] * 2, color="k", lw=1.5)
    ax.axhline(0, color="grey", ls=":")
    ax.set_xticks(range(len(comps))); ax.set_xticklabels([LABEL[c].split("\n")[0] for c in comps], rotation=30, fontsize=7.5, ha="right")
    ax.set_title(f"feature: {f}", fontsize=10)
axes[0].set_ylabel("Cohen's d per pair, 25 kb windows\n(label-1 track minus label-0 track)")
axes[0].legend(fontsize=8, title="layout")
fig.tight_layout(); fig.savefig(f"{R}/srcdet_topfeature.png", dpi=110)
