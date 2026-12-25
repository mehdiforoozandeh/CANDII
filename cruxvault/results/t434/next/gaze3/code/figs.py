"""gaze3: draw the figures from numbers.json.   python figs.py <numbers.json> <figs dir>"""
import json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N = json.load(open(sys.argv[1])); OUT = sys.argv[2]
D, C = N["discovery"], N["confirmation"]
COL = {"discovery (chr8 + chr21)": "#2a6fbb", "confirmation (chr10 + chr19)": "#d9822b"}
SETS = [("discovery (chr8 + chr21)", D), ("confirmation (chr10 + chr19)", C)]


def done(fig, name):
    fig.tight_layout(); fig.savefig(f"{OUT}/{name}.png", dpi=130); plt.close(fig)


# 1. GC correlation by lab
fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
labs = ["Ren", "Bernstein", "Stamatoyannopoulos", "Costello"]
for ax, (kind, title) in zip(axes, [("minus_affine", "histone and accessibility tracks,\ncross-cell average removed"),
                                    ("minus_affine_ownctl", "same, the experiment's own\ncontrol also removed"),
                                    ("control_minus_mean", "control tracks,\ncross-cell average removed")]):
    for j, (lab, S) in enumerate(SETS):
        g = S["seq_r2_10kb"]["gc_corr"]
        xs, ys, es = [], [], []
        for i, L in enumerate(labs):
            v = g.get(f"{kind}|{L}")
            if v and v["se"] is not None:
                xs.append(i + (j - 0.5) * 0.25); ys.append(v["mean"]); es.append(1.96 * v["se"])
        ax.errorbar(xs, ys, yerr=es, fmt="o", color=COL[lab], label=lab, capsize=3)
    ax.axhline(0, color="k", lw=0.8); ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, rotation=20); ax.set_title(title, fontsize=10)
axes[0].set_ylabel("mean correlation with GC content,\n10 kb blocks (95% interval over experiments)"); axes[0].legend(fontsize=8)
done(fig, "gc_correlation_by_lab")

# 2. what sequence explains at each step
fig, ax = plt.subplots(figsize=(7.5, 3.8))
kinds = [("track", "the track"), ("minus_mean", "track minus\ncross-cell average"), ("minus_affine", "minus fitted\ncross-cell average"),
         ("minus_affine_ownctl", "also minus\nown control"), ("minus_ladder", "minus linear baseline\n(same-cell tracks)")]
for j, (lab, S) in enumerate(SETS):
    r = S["seq_r2_10kb"]["r2_median"]["seq"]
    ax.bar([i + (j - 0.5) * 0.36 for i in range(len(kinds))], [r[k]["median"] for k, _ in kinds], width=0.34, color=COL[lab], label=lab)
ax.set_xticks(range(len(kinds))); ax.set_xticklabels([t for _, t in kinds], fontsize=8)
ax.set_ylabel("median R2 of a sequence ridge model\n(10 kb blocks, held-out chromosomes)"); ax.legend(fontsize=8)
done(fig, "sequence_r2_by_target")

# 3. transfer between experiments
fig, ax = plt.subplots(figsize=(7.5, 3.8))
kinds = [("minus_affine", "cross-cell average removed"), ("minus_affine_ownctl", "own control also removed"), ("minus_ladder", "linear baseline removed")]
for j, (lab, S) in enumerate(SETS):
    for m, (src, mk) in enumerate([("same_lab", "o"), ("other_lab", "s")]):
        t = S["seq_r2_10kb"]["transfer"]
        ax.errorbar([i + (j - 0.5) * 0.2 + (m - 0.5) * 0.04 for i in range(3)], [t[k][f"all|{src}"]["mean"] for k, _ in kinds],
                    yerr=[1.96 * t[k][f"all|{src}"]["se"] for k, _ in kinds], fmt=mk, color=COL[lab], capsize=3,
                    label=f"{'same lab' if src == 'same_lab' else 'other labs'}, {lab}", mfc=COL[lab] if m == 0 else "white")
ax.axhline(0, color="k", lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels([t for _, t in kinds], fontsize=9)
ax.set_ylabel("correlation of a sequence predictor learned on\nother cell types with the held-out experiment"); ax.legend(fontsize=7)
done(fig, "sequence_bias_transfer_by_lab")

# 4. level-matched excess error by region
fig, ax = plt.subplots(figsize=(7.5, 3.8))
regs = [("island", "CpG island"), ("promoter_no_island", "promoter,\nno island"), ("shore", "island shore")]
k = 0
for j, (lab, S) in enumerate(SETS):
    for m, pred in enumerate(["model", "ladder"]):
        L = S["level_matched"]
        ys = [L[f"region4|{pred}|{r}"]["matched_ratio_geo_mean"] for r, _ in regs]
        lo = [y - L[f"region4|{pred}|{r}"]["ci95"][0] for y, (r, _) in zip(ys, regs)]; hi = [L[f"region4|{pred}|{r}"]["ci95"][1] - y for y, (r, _) in zip(ys, regs)]
        ax.errorbar([i + (k - 1.5) * 0.15 for i in range(3)], ys, yerr=[lo, hi], fmt="o" if pred == "model" else "s", color=COL[lab], capsize=3,
                    mfc=COL[lab] if pred == "model" else "white", label=f"{'pilot model' if pred == 'model' else 'linear baseline'}, {lab}")
        k += 1
ax.axhline(1, color="k", lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels([t for _, t in regs])
ax.set_ylabel("excess squared error relative to bins away\nfrom promoters, at equal predicted level"); ax.legend(fontsize=7)
done(fig, "excess_error_by_region_level_matched")
print("figures written")
