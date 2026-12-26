"""gaze4: draw the figures from numbers.json and numbers_tracks*.json.   python figs.py <record dir>"""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = sys.argv[1]; N = json.load(open(f"{R}/numbers.json")); OUT = f"{R}/figs"
SETS = [("discovery (chr8 + chr21)", "", "#2a6fbb"), ("confirmation (chr12 + chr17)", "_conf", "#d9822b")]


def done(fig, name):
    fig.tight_layout(); fig.savefig(f"{OUT}/{name}.png", dpi=120); plt.close(fig)


def eb(ax, x, d, color, label=None, fmt="o"):
    ax.errorbar([x], [d["median"]], yerr=[[d["median"] - d["ci95"][0]], [d["ci95"][1] - d["median"]]], fmt=fmt, color=color, capsize=3, label=label)


# 1. reverse lens
fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
for ax, g, title in zip(axes, ("inputs_0", "inputs_1_3", "inputs_ge4"), ("cell types with no other track", "1 to 3 other tracks", "4 or more other tracks")):
    for j, (lab, tag, col) in enumerate(SETS):
        r = N.get("reverse" + tag)
        if not r:
            continue
        for i, rn in enumerate(("prom", "body", "ring20")):
            eb(ax, i + (j - 0.5) * 0.25, r[g][rn]["dE"], col, lab if i == 0 else None)
            ax.plot([i + (j - 0.5) * 0.25], [r[g][rn]["dM"]["median"]], "x", color="k", label="expression of a wrong cell type" if (i == 0 and j == 0) else None)
    ax.axhline(0, color="k", lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels(["promoter", "gene body", "ring 5-20 kb"])
    ax.set_title(f"{title}\n({r[g]['n_tracks']} tracks, {r[g]['prom']['dE']['n_cells']} cell types)", fontsize=10)
axes[0].set_ylabel("gain in held-out-gene R2 from adding\nthe cell type's expression (median, 95% interval)"); axes[0].legend(fontsize=7)
done(fig, "expression_gain_by_number_of_other_tracks")

# 2. similarity within and between labs
fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True)
for ax, (lab, tag, col) in zip(axes, SETS):
    c = N.get("cells" + tag)
    if not c:
        continue
    A = [a for a in c["d3"] if c["d3"][a]["spearman_diff_lab_pairs"] is not None]
    ax.bar(np.arange(len(A)) - 0.2, [c["d3"][a]["spearman_same_lab_pairs"] for a in A], 0.4, color="#2a6fbb", label="pairs of cell types from the same lab")
    ax.bar(np.arange(len(A)) + 0.2, [c["d3"][a]["spearman_diff_lab_pairs"] for a in A], 0.4, color="#999999", label="pairs from different labs")
    ax.axhline(0, color="k", lw=0.8); ax.set_xticks(range(len(A))); ax.set_xticklabels(A, rotation=30, ha="right"); ax.set_title(lab, fontsize=10)
axes[0].set_ylabel("Spearman of track similarity\nwith expression similarity"); axes[0].legend(fontsize=8)
done(fig, "track_similarity_follows_expression_only_within_a_lab")

# 3. gain of the validation targets
fig, axes = plt.subplots(1, 4, figsize=(15, 3.8))
for j, (lab, tag, col) in enumerate(SETS):
    try:
        T = json.load(open(f"{R}/numbers_tracks{tag}.json"))["gain_targets"]
    except Exception:
        continue
    ly = np.array([t["lg_y"] for t in T], float)
    for k, (key, name) in enumerate((("lg_pilot", "pilot model"), ("lg_mates", "mean of the cell type's training tracks"))):
        ax = axes[2 * j + k]; lp = np.array([t[key] for t in T], float); ok = np.isfinite(lp) & np.isfinite(ly)
        ax.scatter(ly[ok], lp[ok], s=14, color=col); lim = [-1.3, 1.0]; ax.plot(lim, lim, "k-", lw=0.7)
        ax.set_title(f"{name}\n{lab}: r = {np.corrcoef(ly[ok], lp[ok])[0, 1]:.2f}, n = {ok.sum()}", fontsize=9)
        ax.set_xlabel("true log enrichment level at promoters"); ax.set_ylabel("predicted")
done(fig, "promoter_enrichment_level_predicted_vs_true")

fig, ax = plt.subplots(figsize=(6.5, 3.8)); keys = [("share_removed_offset_only_pilot", "offset only"), ("share_removed_slope_given_offset_pilot", "slope, after offset"), ("share_removed_pilot", "offset and slope")]
for j, (lab, tag, col) in enumerate(SETS):
    g = N.get("gain" + tag)
    if g:
        for i, (k, _) in enumerate(keys):
            eb(ax, i + (j - 0.5) * 0.25, g[k], col, lab if i == 0 else None)
ax.axhline(0, color="k", lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels([k[1] for k in keys]); ax.legend(fontsize=8)
ax.set_ylabel("share of the pilot model's squared error of\npromoter means removed by an oracle rescale")
done(fig, "pilot_error_removed_by_oracle_rescale")

# 4. identity
fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
for j, (lab, tag, col) in enumerate(SETS):
    x = N.get("extra" + tag, {}).get("summary")
    if not x:
        continue
    V = x["variants_on_tracks_with_a_lab_matched_average"]
    axes[0].bar(np.arange(3) + (j - 0.5) * 0.35, [V[k]["frac_rank1"] for k in ("_plain", "_lab", "_fit")], 0.35, color=col, label=lab)
    t = x["identity_gain_by_nuisance_tertile"]
    axes[1].plot(range(3), [t[k]["rank1_plain"] for k in ("low", "mid", "high")], "o--", color=col, label=f"{lab}: cross-cell average removed")
    axes[1].plot(range(3), [t[k]["rank1_fit"] for k in ("low", "mid", "high")], "s-", color=col, label=f"{lab}: level and CpG-island term removed")
axes[0].axhline(N["extra"]["summary"]["chance_rank1"], color="k", lw=0.8, ls=":"); axes[0].set_xticks(range(3))
axes[0].set_xticklabels(["cross-cell average\nremoved", "lab-matched average\nremoved", "level and CpG-island\nterm removed"], fontsize=8)
axes[0].set_ylabel("share of tracks whose own cell type's\nexpression is the best match of 40"); axes[0].legend(fontsize=8)
axes[1].set_xticks(range(3)); axes[1].set_xticklabels(["low", "middle", "high"]); axes[1].set_xlabel("share of the track's deviation explained by level and CpG-island term (tertile)"); axes[1].legend(fontsize=7)
done(fig, "expression_identifies_the_cell_type_of_a_track")

# 5. residual of the pilot model against expression
fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
for j, (lab, tag, col) in enumerate(SETS):
    r = N.get("resid" + tag, {}).get("ps")
    if not r:
        continue
    for i, (g, rn) in enumerate((("all", "prom"), ("all", "body"), ("active_marks_and_accessibility", "prom"), ("broad_histone", "body"))):
        eb(axes[0], i + (j - 0.5) * 0.3 - 0.05, r[g][rn]["excess_ratio_spec_p"], col, (lab + ", pilot model") if i == 0 else None)
        eb(axes[0], i + (j - 0.5) * 0.3 + 0.05, r[g][rn]["excess_ratio_spec_l"], col, (lab + ", linear baseline") if i == 0 else None, fmt="s")
    for i, rn in enumerate(("prom", "body")):
        for k, (key, mk) in enumerate((("rel_p_vs_l_all", "o"), ("rel_p_vs_l_spec", "^"), ("rel_p_vs_l_expr", "v"))):
            eb(axes[1], i + (j - 0.5) * 0.4 + (k - 1) * 0.1, r["all"][rn][key], col, f"{lab}: {('all genes', 'cell-specific genes', 'expressed genes')[k]}" if i == 0 else None, fmt=mk)
axes[0].axhline(1, color="k", lw=0.8); axes[0].set_xticks(range(4)); axes[0].set_xticklabels(["all, promoter", "all, body", "active marks,\npromoter", "broad marks,\nbody"], fontsize=8)
axes[0].set_ylabel("excess error in the 20% most cell-specific genes\nrelative to other genes, at equal predicted level"); axes[0].legend(fontsize=7)
axes[1].axhline(0, color="k", lw=0.8); axes[1].set_xticks(range(2)); axes[1].set_xticklabels(["promoter", "gene body"]); axes[1].legend(fontsize=7)
axes[1].set_ylabel("relative error difference,\npilot model against linear baseline")
done(fig, "pilot_error_against_cell_specific_expression")

# 6. forward lens
fig, ax = plt.subplots(figsize=(7.5, 3.8))
keys = [("xm|+rings|noE", "cross-cell average\ntracks"), ("all|+rings|noE", "the cell type's\ntracks"), ("base_r2", "mean expression of\nother cell types"), ("inp|+rings|E", "that mean +\ntraining tracks"), ("all|+rings|E", "that mean +\nall tracks")]
for j, (lab, tag, col) in enumerate(SETS):
    f = N.get("forward" + tag)
    if f:
        for i, (k, _) in enumerate(keys):
            eb(ax, i + (j - 0.5) * 0.25, f[k] if k == "base_r2" else f[k]["r2"], col, lab if i == 0 else None)
ax.set_xticks(range(len(keys))); ax.set_xticklabels([k[1] for k in keys], fontsize=8); ax.set_ylabel("R2 of expression over genes,\ncell type held out (median over 40)"); ax.legend(fontsize=8)
done(fig, "expression_predicted_from_tracks")
print("figures done")
