"""The deck's figures, drawn with matplotlib from the reduced tables (reduce.py) and returned as
SVG text. build_deck.py embeds them in index.html. Set PREVIEW=<dir> to also write PNG copies.

No measured number is typed here: every value comes from D (board), C (calibration) or V (numbers
the reports state in prose, each tied to an exact quote in report_values.json).
"""
import io, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.lines import Line2D

plt.rcParams.update({
    "svg.fonttype": "none", "font.family": "Arial", "font.size": 13, "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": "#8a8780", "axes.labelcolor": "#333", "xtick.color": "#555",
    "ytick.color": "#555", "axes.titlesize": 14, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "legend.frameon": False, "legend.fontsize": 12, "axes.grid": True, "grid.color": "#ecebe7", "grid.linewidth": 0.8,
    "axes.axisbelow": True, "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "svg.hashsalt": "t434-deck",
})
ALONE, BLEND, AVO, REG, GREY = "#2f6fb3", "#7a4ea3", "#e07b1a", "#4d4d4d", "#b9b6ae"
SEED, ENS, CAL = "#8fb3d9", "#17365f", "#222222"
SHARP, BROAD = "#2a9d8f", "#c8553d"
GCOL = {"sharp active": "#2a9d8f", "other acetylation, H2A.Z": "#6c8ebf", "broad active": "#c8553d",
        "repressive": "#7b5ea7", "accessibility": "#8a8780"}
EVID = {"strong": "#1b5e3b", "moderate": "#58a55c", "weak": "#c9d98f", "none": "#d9d6ce"}
W, H = 11.6, 5.1
OUT = {}


def done(fig, name):
    buf = io.StringIO()
    fig.savefig(buf, format="svg", metadata={"Date": None, "Creator": None})
    if os.environ.get("PREVIEW"):
        fig.savefig(os.path.join(os.environ["PREVIEW"], name + ".png"), dpi=110, facecolor="white")
    plt.close(fig)
    s = buf.getvalue()
    s = s[s.index("<svg"):]
    s = s.replace("'Arial'", "Arial, Helvetica, sans-serif")
    OUT[name] = re.sub(r">\s+<", "><", s)


def better(ax, axis="x", txt="better"):
    """An arrow saying which direction is better (lower values)."""
    if axis == "x":
        ax.annotate("← " + txt, xy=(0.0, -0.17), xycoords="axes fraction", fontsize=12, color="#777", ha="left", va="top")
    else:
        ax.annotate(txt + " ↓", xy=(-0.02, 1.03), xycoords="axes fraction", fontsize=12, color="#777", ha="right", va="bottom")


def panel(ax, letter, title):
    ax.set_title(f"({letter}) {title}")


# ------------------------------------------------------------------------------------------ board
def standing(D, V):
    fig, ax = plt.subplots(figsize=(W, H))
    rows = D["standing"][::-1]
    y = np.arange(len(rows))
    col = [BLEND if r["ours"] else AVO if r["avo"] else GREY for r in rows]
    ax.barh(y, [r["mean"] for r in rows], xerr=[r["sd"] for r in rows], color=col, height=0.68,
            error_kw=dict(ecolor="#333", lw=1.2, capsize=3))
    ax.set_yticks(y, [r["name"] + (", model share 0.625" if r["ours"] else "") for r in rows])
    for lab, r in zip(ax.get_yticklabels(), rows):
        if r["ours"] or r["avo"]:
            lab.set_fontweight("bold"); lab.set_color(BLEND if r["ours"] else AVO)
    for yi, r in zip(y, rows):
        ax.text(r["mean"] + r["sd"] + 0.006, yi, f"{r['mean']:.3f}", va="center", fontsize=12, color="#333")
    ax.axvline(V["floor"], color="#999", ls=":", lw=1.2)
    ax.text(V["floor"], len(rows) - 0.36, f"floor {V['floor']:.3f}: first on every experiment", fontsize=11, color="#777", va="bottom", ha="center")
    ax.axvline(V["cap"][1], color="#999", ls=":", lw=1.2)
    ax.text(V["cap"][1], len(rows) - 0.36, "cap", fontsize=11, color="#777", va="bottom", ha="center")
    t = D["tie"]
    yb = len(rows) - 1.5
    ax.plot([0.325, 0.335, 0.335, 0.325], [yb + 0.75, yb + 0.75, yb - 0.75, yb - 0.75], color="#333", lw=1.2)
    ax.plot([0.335, 0.52], [yb, yb], color="#333", lw=1.2)
    ax.text(0.53, yb, f"difference {t['diff']:+.4f}\nstandard deviation over the 10\nchromosome bootstraps: {t['sd']:.4f}\na tie (below {V['tie']})",
            fontsize=12.5, color="#222", va="center", bbox=dict(fc="white", ec="none", pad=2))
    ax.set_xlim(0, 0.82); ax.set_ylim(-0.6, len(rows) - 0.4); ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
    ax.set_xlabel(f"board mean over {D['n_exp']} validation experiments (lower is better; capped at {V['cap'][1]})", loc="left")
    ax.grid(axis="y", visible=False)
    fig.tight_layout(); done(fig, "standing")


def measures(D, V):
    fig, ax = plt.subplots(figsize=(W, H))
    rows = D["measures"] + [dict(name="combined rank (all 8 measures)", **D["combined"])]
    y = np.arange(len(rows))[::-1]
    for yi, r in zip(y, rows):
        lead = BLEND if r["blend"] < r["avo"] else AVO
        ax.plot([r["blend"], r["avo"]], [yi, yi], color=lead, lw=5, alpha=0.28, solid_capstyle="round")
        ax.plot(r["alone"], yi, "o", ms=9, mfc="white", mec=ALONE, mew=2)
        ax.plot(r["blend"], yi, "o", ms=11, color=BLEND)
        ax.plot(r["avo"], yi, "D", ms=10, color=AVO)
        if "win" in r:
            ax.text(7.9, yi, f"{r['win']} : {r['lose']}", va="center", ha="center", fontsize=13,
                    color=BLEND if r["win"] > r["lose"] else AVO, fontweight="bold")
    ax.text(7.9, y[0] + 0.6, "experiments won in all 10\nbootstraps, miniCANDI : Avocado", ha="center", va="bottom", fontsize=11, color="#555")
    ax.axhline(0.5, color="#bbb", lw=1)
    ax.set_yticks(y, [r["name"] for r in rows]); ax.set_xlim(1.6, 9.0); ax.set_ylim(-0.6, len(rows) + 0.75); ax.set_xticks(range(2, 8))
    ax.set_xlabel(f"mean rank among the {D['n_entries']} entries, {D['n_exp']} experiments (rank 1 is best)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=11, color=BLEND, label="miniCANDI, blended recipe (model share 0.625)"),
                       Line2D([], [], marker="o", ls="", ms=9, mfc="white", mec=ALONE, mew=2, label="miniCANDI, model alone"),
                       Line2D([], [], marker="D", ls="", ms=10, color=AVO, label="Avocado")],
              loc="upper center", bbox_to_anchor=(0.36, 1.12), ncol=3, columnspacing=1.2, handletextpad=0.3)
    ax.grid(axis="y", visible=False)
    fig.tight_layout(); done(fig, "measures")


def field(D, V):
    fig, ax = plt.subplots(figsize=(W, H))
    for r in D["standing"]:
        c = BLEND if r["ours"] else AVO if r["avo"] else "#8a8780"
        ax.scatter(r["gwcorr"], r["mse1imp"], s=40 + 900 * (0.55 - r["mean"]), color=c, alpha=0.9, zorder=3, edgecolor="white")
    off = {"Avocado": (10, -16), "miniCANDI, blended recipe": (-14, 0), "Hongyang Li and Yuanfang Guan": (-4, 17), "BrokenNodes": (12, -4),
           "KKT model 1": (12, 0), "KKT model 2": (-12, 10), "LiPingChun": (12, 0), "noml": (12, -6),
           "Average of training cell types (baseline)": (12, 10), "ENCODE DCC Imputes": (12, -12), "MLeipzig": (-12, 0)}
    for r in D["standing"]:
        dx, dy = off[r["name"]]
        ax.annotate(r["name"], (r["gwcorr"], r["mse1imp"]), xytext=(dx, dy), textcoords="offset points", fontsize=12,
                    ha="left" if dx > 0 else "right", va="center",
                    color=BLEND if r["ours"] else AVO if r["avo"] else "#444", fontweight="bold" if (r["ours"] or r["avo"]) else "normal")
    ax.text(6.3, 2.3, "flat, low predictions:\nsmall error on the own top bins,\npoor correlation", fontsize=12, color="#666", ha="center", style="italic")
    ax.text(0.3, 9.6, "peaked predictions: good correlation,\nand every leading entry pays for it here", fontsize=12, color="#666", ha="left", style="italic")
    ax.set_xlim(0, 11.6); ax.set_ylim(0.6, 10.9); ax.set_xticks(range(1, 12))
    ax.set_xlabel("mean rank on linear correlation, genome-wide (rank 1 is best)")
    ax.set_ylabel("mean rank on squared error in the top 1%\nof bins by own prediction (rank 1 is best)")
    ax.text(11.5, 0.85, "marker size: larger for a better board mean", fontsize=11, color="#888", ha="right")
    fig.tight_layout(); done(fig, "field")


def groups(D, V):
    fig, ax = plt.subplots(figsize=(W, H))
    g = D["groups"]; x = np.arange(len(g)); w = 0.26
    for i, (k, c, lab) in enumerate((("alone", ALONE, "miniCANDI, model alone"), ("blend", BLEND, "miniCANDI, blended recipe (model share 0.625)"),
                                     ("avo", AVO, "Avocado"))):
        ax.bar(x + (i - 1) * w, [r[k] for r in g], w * 0.94, yerr=[r[k + "_sd"] for r in g], color=c, label=lab,
               error_kw=dict(ecolor="#333", lw=1.1, capsize=2.5))
    for xi, r in zip(x, g):
        tie = abs(r["diff"]) < 2 * r["diff_sd"]
        who = "tie" if tie else ("miniCANDI leads" if r["diff"] < 0 else "Avocado leads")
        c = "#555" if tie else (BLEND if r["diff"] < 0 else AVO)
        top = max(r[k] + r[k + "_sd"] for k in ("alone", "blend", "avo")) + 0.02
        ax.text(xi, top, f"{who}\n{r['diff']:+.3f} ± {r['diff_sd']:.3f}", ha="center", va="bottom", fontsize=12, color=c, fontweight="bold",
                bbox=dict(fc="white", ec="none", pad=1.0, alpha=0.85))
    names = {"sharp active": "sharp active\nH3K4me3, H3K27ac,\nH3K4me2, H3K9ac", "other acetylation, H2A.Z": "other acetylation\nmarks and H2A.Z\n",
             "broad active": "broad active\nH3K4me1, H3K36me3, H3K79me1,\nH3K79me2, H4K20me1", "repressive": "repressive\nH3K27me3, H3K9me3\n",
             "accessibility": "accessibility\nDNase-seq\n"}
    ax.set_xticks(x, [f"{names[r['group']]}\n({r['n']} experiments)" for r in g], fontsize=10.5)
    ax.set_ylabel("board value per experiment\n(lower is better)"); ax.set_ylim(0, 0.68)
    ax.axhline(V["cap"][1], color="#999", ls=":", lw=1.2); ax.text(-0.47, V["cap"][1] + 0.008, "cap", color="#777", fontsize=11, ha="left")
    ax.legend(loc="upper left", ncol=3, bbox_to_anchor=(0.0, 1.14), columnspacing=1.2)
    fig.text(0.995, 0.012, "label: blended recipe minus Avocado ± standard deviation over the 10 chromosome bootstraps; “tie” when the difference is under 2 standard deviations",
             ha="right", fontsize=10, color="#777")
    ax.grid(axis="x", visible=False)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); done(fig, "groups")


def avail(D, V):
    fig, axs = plt.subplots(1, 2, figsize=(W, H), sharey=True)
    spec = (("assays_bin", "a", "training assays in the target cell type", {"<=4": "4 or fewer", "5-8": "5 to 8", "9-12": "9 to 12", ">12": "more than 12"}),
            ("cells_bin", "b", "training cell types that carry the target assay", {"1-3": "1 to 3", "4-10": "4 to 10", "11-25": "11 to 25", ">25": "more than 25"}))
    for ax, (key, let, xl, nm) in zip(axs, spec):
        rows = D["avail"][key]; x = np.arange(len(rows))
        for k, c, lab, mk, dx in (("alone", ALONE, "miniCANDI, model alone", "o", -0.07), ("blend", BLEND, "miniCANDI, blended recipe", "s", 0.0),
                                  ("avo", AVO, "Avocado", "D", 0.07)):
            ax.errorbar(x + dx, [r[k] for r in rows], yerr=[r[k + "_se"] for r in rows], color=c, marker=mk, ms=9, lw=2.2, capsize=3,
                        elinewidth=1.1, label=lab)
        ax.set_xticks(x, [f"{nm[r['bin']]}\nn = {r['n']}" for r in rows]); ax.set_xlabel(xl + " (n: experiments)")
        panel(ax, let, "by " + xl.split(" in ")[0].split(" that ")[0])
        ax.grid(axis="x", visible=False); ax.set_xlim(-0.4, len(rows) - 0.6)
    axs[0].set_ylabel("mean combined rank among 11 entries\n(rank 1 is best)")
    axs[0].set_ylim(0.5, 9.4)
    axs[0].legend(loc="upper left", fontsize=11.5)
    axs[0].annotate("rich cell types:\nAvocado gains,\nthe model\ndoes not", xy=(3.02, D["avail"]["assays_bin"][3]["avo"] + 0.25), xytext=(2.5, 7.3), fontsize=11.5,
                    color="#444", arrowprops=dict(arrowstyle="->", color="#777"), va="center")
    axs[1].annotate("rare assays:\nthe model alone is worst", xy=(0, D["avail"]["cells_bin"][0]["alone"]), xytext=(0.5, 8.3), fontsize=11.5,
                    color="#444", arrowprops=dict(arrowstyle="->", color="#777"), va="center")
    axs[1].spines["left"].set_visible(False); axs[1].tick_params(left=False)
    fig.text(0.995, 0.012, "error bars: standard error over the experiments in the bin", ha="right", fontsize=10.5, color="#777")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); done(fig, "avail")


def whatif(D, V):
    fig, ax = plt.subplots(figsize=(W, 4.3))
    rows = D["whatif"][::-1]; y = np.arange(len(rows))
    ax.axvspan(-V["tie"], 0, color="#eeece6", zorder=0)
    ax.text(-V["tie"] / 2, len(rows) - 0.42, f"smaller than {V['tie']}:\na tie", ha="center", va="bottom", fontsize=11, color="#777")
    ax.barh(y, [r["change"] for r in rows], color=[GREY if abs(r["change"]) < V["tie"] else BLEND for r in rows], height=0.62)
    for yi, r in zip(y, rows):
        ax.text(r["change"] - 0.0008, yi, f"{r['change']:+.3f}", ha="right", va="center", fontsize=13, fontweight="bold", color="#222")
    ax.set_yticks(y, ["if miniCANDI matched Avocado on\n" + r["name"] if i == len(rows) - 1 else r["name"] for i, r in enumerate(rows)])
    ax.set_xlim(-0.06, 0.002); ax.set_ylim(-0.6, len(rows) + 0.25)
    ax.set_xlabel("change in the board mean of the blended recipe (negative is better)")
    ax.grid(axis="y", visible=False)
    fig.tight_layout(); done(fig, "whatif")


def sweep(D, V):
    fig, axs = plt.subplots(1, 2, figsize=(W, H))
    ax = axs[0]; s = D["sweep"]; x = [r["share"] for r in s]
    ax.errorbar(x, [r["mean"] for r in s], yerr=[r["sd"] for r in s], color=BLEND, marker="o", ms=9, lw=2.4, capsize=3,
                label=f"miniCANDI blend, the {D['sweep_common']} experiments scored at every share")
    s45 = [r for r in s if "mean45" in r]
    ax.errorbar([r["share"] for r in s45], [r["mean45"] for r in s45], yerr=[r["sd45"] for r in s45], color=BLEND, marker="o", mfc="white", ms=8,
                lw=1.6, ls="--", capsize=3, label=f"miniCANDI blend, all {D['n_exp']} experiments")
    ax.plot(x, [r["avo"] for r in s], color=AVO, lw=2.2, label=f"Avocado, the same {D['sweep_common']} experiments")
    ax.plot([r["share"] for r in s45], [r["avo45"] for r in s45], color=AVO, lw=1.6, ls="--", label=f"Avocado, all {D['n_exp']} experiments")
    ax.set_xticks(x, [f"{v:g}" + ("\nmodel\nalone" if v == 1 else "\nregression\nalone" if v == 0 else "") for v in x], fontsize=11); ax.set_xlim(1.06, -0.06)
    ax.set_xlabel("share of the model in the blend"); ax.xaxis.set_label_coords(0.5, -0.1)
    ax.set_ylabel("board mean (lower is better)"); ax.set_ylim(0.225, 0.325)
    ax.legend(loc="upper right", fontsize=10.5, handlelength=2.4)
    panel(ax, "a", "all mark groups")
    ax.text(0.03, 0.04, "error bars: standard deviation over\nthe 10 chromosome bootstraps", transform=ax.transAxes, fontsize=10.5, color="#777")
    ax = axs[1]
    for g in ("broad active", "repressive", "other acetylation, H2A.Z", "sharp active"):
        ax.plot(x, [r[g] for r in s], color=GCOL[g], marker="o", ms=7, lw=2.2)
        ax.text(-0.03, s[-1][g], f"{g} (n = {s[0][g + '_n']})", color=GCOL[g], fontsize=11.5, va="center", ha="left", fontweight="bold")
    ax.set_xticks(x, [f"{v:g}" for v in x], fontsize=11); ax.set_xlim(1.06, -0.72)
    ax.set_xlabel("share of the model in the blend"); ax.xaxis.set_label_coords(0.3, -0.1)
    panel(ax, "b", f"by mark group, the same {D['sweep_common']} experiments")
    ax.set_ylim(0.15, 0.40)
    fig.tight_layout(); done(fig, "sweep")


def per_exp(D, V):
    fig, ax = plt.subplots(figsize=(W, 5.3))
    big = [r for r in D["per_exp"] if abs(r["d"]) >= 0.1]
    y = np.arange(len(big))[::-1]; d = np.array([r["d"] for r in big])
    ax.barh(y, d, color=[BLEND if v < 0 else BROAD for v in d], height=0.68)
    for yi, r in zip(y, big):
        ax.text(r["d"] + (-0.008 if r["d"] < 0 else 0.008), yi, f"rank {r['r_from']:g} → {r['r_to']:g}", va="center",
                ha="right" if r["d"] < 0 else "left", fontsize=11, color="#333")
    ax.set_yticks(y, [r["label"] for r in big], fontsize=11)
    ax.axvline(0, color="#555", lw=1)
    c = D["per_exp_count"]
    ax.text(0.99, 0.97, f"all {c['n']} experiments:\n{c['improve']} improve, {c['worse']} get worse,\n{c['same']} do not move\n\nshown: the {len(big)} that move\nby 0.1 or more", transform=ax.transAxes,
            ha="right", va="top", fontsize=12.5, color="#222")
    ax.text(0.01, 0.03, "the blend helps", transform=ax.transAxes, color=BLEND, fontsize=13, fontweight="bold")
    ax.text(0.99, 0.03, "the blend harms", transform=ax.transAxes, color=BROAD, fontsize=13, fontweight="bold", ha="right")
    ax.set_xlim(-0.6, 0.6); ax.set_ylim(-1.3, len(big) - 0.4)
    ax.set_xlabel("change in board value of the experiment, model alone → model share 0.25 (negative is better)")
    ax.grid(axis="y", visible=False)
    fig.tight_layout(); done(fig, "per_exp")


def mask(D, V):
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(W, H), sharex=True, gridspec_kw=dict(height_ratios=[2.4, 1], hspace=0.12))
    n = [r["n"] for r in D["mask"]]; p = [100 * r["p"] for r in D["mask"]]
    ax.plot(n, p, color=ALONE, lw=2.6)
    ax.set_yscale("log"); ax.set_ylim(0.05, 110); ax.set_yticks([0.1, 1, 10, 100], ["0.1%", "1%", "10%", "100%"])
    pm = {r["n"]: 100 * r["p"] for r in D["mask"]}
    for k in (6, 12, 18, 25):
        ax.plot(k, pm[k], "o", ms=10, color=ALONE)
        ax.annotate(f"{pm[k]:.1f}%" if pm[k] < 1 else f"{pm[k]:.0f}%" if pm[k] >= 10 else f"{pm[k]:.1f}%", (k, pm[k]), xytext=(8, 8),
                    textcoords="offset points", fontsize=13, fontweight="bold", color=ALONE)
    ax.set_ylabel("training windows in which\nat most one assay is hidden")
    panel(ax, "a", f"arithmetic from the training mask (each assay hidden with a probability drawn from {V['mask_range'][0]} to {V['mask_range'][1]})")
    cnt = np.bincount(D["assay_counts"], minlength=31)
    ax2.bar(np.arange(31), cnt, color=[AVO if k > 12 else GREY for k in range(31)], width=0.8)
    ax2.set_ylabel("validation\nexperiments"); ax2.set_xlabel("number of training assays in the cell type")
    ax2.set_xlim(1.2, 26.5); ax2.set_xticks(range(2, 27, 2))
    rich = int(cnt[13:].sum())
    ax2.text(1.6, cnt.max() * 0.8, f"{rich} of the {len(D['assay_counts'])} scored experiments are in cell types with more than 12 assays",
             color=AVO, fontsize=12, fontweight="bold", ha="left", va="center")
    panel(ax2, "b", "where the validation experiments sit")
    ax2.grid(axis="x", visible=False)
    fig.subplots_adjust(left=0.105, right=0.985, top=0.93, bottom=0.12); done(fig, "mask")


def flat(D, V):
    fig, axs = plt.subplots(1, 3, figsize=(W, 4.5))
    ax = axs[0]; c = D["ceiling"]; x = np.arange(len(c))
    ax.plot(x, [r["rank"] for r in c], color=BLEND, marker="o", lw=2.2)
    ax.set_xticks(x, ["none" if r["x"] == "inf" else f"{float(r['x']):g}" for r in c], rotation=45, fontsize=10.5)
    ax.set_xlabel("ceiling on the signal value"); ax.set_ylabel(f"mean combined rank, {c[0]['n']} experiments\n(rank 1 is best)")
    panel(ax, "a", "ceiling"); ax.set_ylim(3.0, 4.3)
    ax = axs[1]; s = D["shrink"]
    ax.plot([r["x"] for r in s], [r["rank"] for r in s], color=BLEND, marker="o", lw=2.2)
    ax.set_xlabel("shrinkage factor toward the mean\n(1 = no change)"); panel(ax, "b", "shrinkage"); ax.set_ylim(3.0, 4.3)
    ax.set_xticks([r["x"] for r in s], [f"{r['x']:g}" for r in s], fontsize=10.5)
    ax = axs[2]
    for i, (k, pts) in enumerate(sorted(D["curve"].items())):
        ax.plot([a / 1000 for a, _ in pts], [b for _, b in pts], color=[ALONE, "#6b9fd6", "#9fc0e6"][i], lw=2, label=f"seed {k}")
    ax.set_xlabel("training step (thousands)"); ax.set_ylabel("held-out loss (lower is better)"); ax.legend()
    panel(ax, "c", "training length"); ax.set_ylim(1.24, 1.36)
    fig.tight_layout(w_pad=1.6); done(fig, "flat")


def model_schematic(D, V):
    fig, ax = plt.subplots(figsize=(W, 4.9)); ax.axis("off"); ax.set_xlim(0, 116); ax.set_ylim(0, 49)

    def box(x, y, w, h, txt, ec, fc="white", fs=12.5, bold=False, ls="-"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", ec=ec, fc=fc, lw=2, ls=ls))
        ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, color="#222", fontweight="bold" if bold else "normal")

    def arrow(x0, y0, x1, y1, c="#777", ls="-"):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=c, lw=1.8, ls=ls))
    ax.text(1, 47, "inputs", fontsize=12, color="#777", fontweight="bold")
    box(1, 37, 40, 7, "the other assays of the target cell type\n(some hidden at random in training)", "#777")
    box(1, 27, 40, 7, "mean of the target assay over\nthe other training cell types", "#777")
    box(1, 17, 40, 7, f"DNA sequence and 4 experiment covariates", "#777")
    box(1, 4, 40, 9, f"the target assay in the {V['regression']['nearest']} nearest\ncell types, one by one", AVO, fc="#fdf3e7")
    w = V["window"]
    box(55, 25, 30, 17, f"miniCANDI\n{V['params']['right']:,} parameters\nwindow of {w['bins']:,} bins of 25 bp\n= {w['bp'] / 1000:g} kb", ALONE, fc="#eaf1f9", bold=True)
    box(55, 3, 30, 13, "cross-cell regression\na ridge regression fitted\nfor each target, on training data", REG, fc="#f1f0ed", bold=True)
    for y in (40.5, 30.5, 20.5):
        arrow(42, y, 54.3, 33.5)
    for y in (40.5, 30.5):
        arrow(42, y - 1.2, 54.3, 11.5, c="#bbb")
    arrow(42, 8.5, 54.3, 8.5, c=AVO)
    box(96, 14, 19, 17, "blended\nprediction\n(model share\nsets the mix)", BLEND, fc="#f1ebf7", bold=True)
    arrow(86, 33.5, 95.3, 25.5, c=ALONE); arrow(86, 9.5, 95.3, 19.5, c=REG)
    ax.text(48, 3.2, "the one input\nthe model\ndoes not get", fontsize=11.5, color=AVO, ha="center", va="center", fontweight="bold")
    fig.tight_layout(); done(fig, "model_schematic")


# ------------------------------------------------------------------------------------ calibration
def cal_schematic(D, V):
    from scipy.stats import nbinom
    rng = np.random.default_rng(0)
    fig, axs = plt.subplots(1, 3, figsize=(W, 4.3), gridspec_kw=dict(width_ratios=[1.5, 1, 1]))
    mu, n = 4.0, 3.0; k = np.arange(0, 19); pm = nbinom.pmf(k, n, n / (n + mu))
    lo, hi = nbinom.ppf(0.05, n, n / (n + mu)), nbinom.ppf(0.95, n, n / (n + mu))
    ax = axs[0]
    ax.bar(k, pm, color=[SEED if lo <= j <= hi else "#dfe7f0" for j in k], width=0.85)
    ax.annotate("observed count", xy=(9, pm[9]), xytext=(11.2, 0.115), fontsize=12, arrowprops=dict(arrowstyle="->", color="#333"))
    ax.text((lo + hi) / 2, pm.max() * 1.07, "central 90% interval", ha="center", fontsize=12, color=ENS, fontweight="bold")
    ax.plot([lo - 0.4, hi + 0.4], [pm.max() * 1.03] * 2, color=ENS, lw=2)
    ax.set_xlabel("read count in one bin of 25 bp"); ax.set_ylabel("predicted probability"); ax.set_ylim(0, pm.max() * 1.25)
    panel(ax, "a", "one predicted distribution"); ax.grid(False)
    for ax, let, n_true, ttl in ((axs[1], "b", 3.0, "calibrated"), (axs[2], "c", 0.8, "too narrow")):
        y = rng.negative_binomial(n_true, n_true / (n_true + mu), 60000)
        u = nbinom.cdf(y - 1, n, n / (n + mu)) + rng.random(len(y)) * nbinom.pmf(y, n, n / (n + mu))
        ax.hist(u, bins=20, range=(0, 1), color=SEED if let == "b" else "#e3a08f", density=True)
        ax.axhline(1, color=CAL, ls="--", lw=1.4)
        ax.set_xlabel("position of the observed count inside\nits predicted distribution"); ax.set_yticks([]); ax.set_ylim(0, 2.6)
        panel(ax, let, ttl); ax.grid(False)
    axs[1].set_ylabel("share of bins")
    axs[2].text(0.5, 2.15, "too many counts land\nin the two tails", ha="center", fontsize=12, color="#8a3a28")
    fig.text(0.995, 0.01, "illustration with simulated counts, not model output", ha="right", fontsize=10.5, color="#777")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); done(fig, "cal_schematic")


STORES = (("seed0", "seed 0"), ("seed1", "seed 1"), ("seed2", "seed 2"), ("ens3", "3-seed ensemble"))


def coverage(C, V):
    fig, ax = plt.subplots(figsize=(W, 4.6))
    lev = (("cov50", "50%"), ("cov90", "90%"), ("cov98", "98%")); x = np.arange(3)
    for i, (s, lab) in enumerate(STORES):
        g = [100 * (C["cov"][s][k + "_obs"] - C["cov"][s][k + "_calibrated"]) for k, _ in lev]
        ax.bar(x + (i - 1.5) * 0.2, g, 0.18, color=ENS if s == "ens3" else SEED, label=lab if i in (0, 3) else None)
        for xi, v in zip(x + (i - 1.5) * 0.2, g):
            ax.text(xi, v - 0.08, f"{v:.1f}", ha="center", va="top", fontsize=11, color="#333")
    ax.axhline(0, color=CAL, lw=1.6); ax.text(2.48, 0.06, "calibrated", ha="right", va="bottom", fontsize=12, color=CAL)
    obs = [C["cov"]["seed0"][k + "_calibrated"] for k, _ in lev]
    ax.set_xticks(x, [f"central {n} interval\n(a calibrated model covers {100 * o:.0f}%\nbecause counts are discrete)" for (_, n), o in zip(lev, obs)])
    ax.set_ylabel("observed coverage minus calibrated\ncoverage (percentage points)"); ax.set_ylim(-4.1, 0.6)
    h, l = ax.get_legend_handles_labels()
    ax.legend([Patch(color=SEED), Patch(color=ENS)], ["one seed (three shown)", "3-seed ensemble"], loc="lower right")
    ax.text(0.365, 0.05, f"all bins pooled, {C['n_targets']} validation libraries\nnegative = the predicted intervals are too narrow", transform=ax.transAxes,
            fontsize=11.5, color="#666")
    ax.grid(axis="x", visible=False)
    fig.tight_layout(); done(fig, "coverage")


def _slab(s):
    a, b = s[3:-1].split(",")
    return f"above {a}" if b == "inf" else (f"below {b}" if a == "0" else f"{a} to {b}")


def by_mean(C, V):
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(W, H), sharex=True, gridspec_kw=dict(height_ratios=[2.7, 1], hspace=0.1))
    st = C["strata"]; x = np.arange(len(st))
    mid = [i for i, s in enumerate(st) if s in ("mu[0.4,0.8)", "mu[0.8,1.6)", "mu[1.6,3.2)")]
    for a in (ax, ax2):
        a.axvspan(mid[0] - 0.5, mid[-1] + 0.5, color="#e6f2ea", zorder=0)
    for s, lab in STORES:
        r = C["by_mean"][s]
        ax.plot(x, [v["ratio"] for v in r], color=ENS if s == "ens3" else SEED, lw=3 if s == "ens3" else 1.6, marker="o",
                ms=8 if s == "ens3" else 5, label=lab if s in ("seed0", "ens3") else None, zorder=3 if s == "ens3" else 2)
    ax.axhline(1, color=CAL, ls="--", lw=1.4)
    ax.set_yscale("log", base=2); ax.set_yticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"]); ax.set_ylim(0.6, 8)
    ax.set_ylabel("observed mean count over\npredicted mean count")
    ax.text((mid[0] + mid[-1]) / 2, 5.6, "calibrated middle", ha="center", fontsize=12.5, color="#2e6b45", fontweight="bold")
    ax.text(0.9, 5.6, "background: the prediction\nis too empty", ha="center", fontsize=12, color="#8a3a28", va="center")
    ax.text(9.0, 1.55, "strong signal: the pooled\nprediction is too high", ha="center", fontsize=12, color="#8a3a28", va="center")
    hs = [Line2D([], [], color=SEED, lw=1.6, marker="o", ms=5), Line2D([], [], color=ENS, lw=3, marker="o", ms=8)]
    ax.legend(hs, ["one seed (three shown)", "3-seed ensemble"], loc="upper right", bbox_to_anchor=(1.0, 1.02), fontsize=11.5)
    sh = [100 * v["share"] for v in C["by_mean"]["ens3"]]
    ax2.bar(x, sh, color=GREY, width=0.75)
    for xi, v in zip(x, sh):
        ax2.text(xi, v + 0.8, f"{v:.0f}%" if v >= 1 else f"{v:.1f}%", ha="center", fontsize=10.5, color="#555")
    ax2.set_ylabel("share of\nbins"); ax2.set_ylim(0, max(sh) * 1.4); ax2.set_yticks([])
    ax2.set_xticks(x, [_slab(s) for s in st], fontsize=11); ax2.set_xlabel("predicted mean count per bin of 25 bp")
    ax.grid(axis="x", visible=False); ax2.grid(False)
    fig.subplots_adjust(left=0.1, right=0.985, top=0.97, bottom=0.12); done(fig, "by_mean")


def tail(C, V):
    fig, axs = plt.subplots(1, 2, figsize=(W, 4.4))
    for ax, key, let, ttl in ((axs[0], "above_p99", "a", "above the predicted 99th percentile"), (axs[1], "above_p999", "b", "above the predicted 99.9th percentile")):
        v = [100 * C["cov"][s][key + "_obs"] for s, _ in STORES]; cal = 100 * C["cov"]["seed0"][key + "_calibrated"]
        ax.bar(range(4), v, color=[SEED, SEED, SEED, ENS], width=0.62)
        for i, t in enumerate(v):
            ax.text(i, t + max(v) * 0.02, f"{t:.2f}%\n({t / cal:.1f} times)", ha="center", fontsize=11.5, color="#333")
        ax.axhline(cal, color=CAL, ls="--", lw=1.6, label=f"calibrated value {cal:.2f}%")
        ax.legend(loc="upper right", fontsize=11.5)
        ax.set_xticks(range(4), [l for _, l in STORES]); ax.set_ylim(0, max(v) * 1.36); ax.set_ylabel("share of observed counts")
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda t, _: f"{t:g}%"))
        panel(ax, let, ttl); ax.grid(axis="x", visible=False)
    fig.tight_layout(w_pad=2); done(fig, "tail")


def libs(C, V):
    fig, ax = plt.subplots(figsize=(W, 4.7))
    L = C["libs"]; x = np.arange(len(L))
    for xi, r in zip(x, L):
        ax.plot([xi, xi], [min(r["seeds"]), max(r["seeds"])], color=SEED, lw=2.2, zorder=2)
        ax.plot([xi] * 3, r["seeds"], "o", color=ALONE, ms=5.5, zorder=3)
        ax.plot(xi, np.mean(r["seeds"]), "_", color=ENS, ms=14, mew=2.6, zorder=4)
    ax.axhline(0, color=CAL, ls="--", lw=1.4)
    ax.set_yticks([-2, -1, 0, 1, 2], ["4 times too high", "2 times too high", "right", "2 times too low", "4 times too low"])
    ax.set_ylim(-1.9, 1.9)
    ax.set_xticks(x, [r["assay"] for r in L], rotation=90, fontsize=9.5)
    ax.set_xlabel(f"the {len(L)} validation libraries with enough bins in both bands, sorted (label: assay)")
    ax.set_ylabel("predicted peak height against observed\n(bins with a predicted mean above 6.4)")
    s = C["libs_sd"]
    ax.text(0.015, 0.97, f"standard deviation across libraries: {s['across']:.2f} log2 units (a factor of {2 ** s['across']:.1f})\n"
                         f"standard deviation across seeds, inside one library: {s['within']:.2f} log2 units", transform=ax.transAxes, va="top",
            fontsize=12.5, color="#222", fontweight="bold")
    ax.legend([Line2D([], [], marker="o", ls="", color=ALONE, ms=6), Line2D([], [], marker="_", ls="", color=ENS, ms=14, mew=2.6)],
              ["one seed", "mean of the 3 seeds"], loc="lower right", ncol=2)
    ax.grid(axis="x", visible=False)
    fig.tight_layout(); done(fig, "libs")


def scan(C, V):
    fig, axs = plt.subplots(1, 2, figsize=(W, 4.5), sharey=True)
    pick = ["mu[0,0.05)", "mu[0.1,0.2)", "mu[1.6,3.2)", "mu[6.4,12.8)", "mu[25.6,inf)"]
    cols = ["#c8553d", "#e3a08f", "#58a55c", "#6b9fd6", "#17365f"]
    for ax, s, let, ttl in ((axs[0], "seed0", "a", "seed 0"), (axs[1], "ens3", "b", "3-seed ensemble")):
        for st, c in zip(pick, cols):
            y = C["scan"][s][st]
            ax.plot(C["scan_x"], y, color=c, lw=2.4, label="predicted mean " + _slab(st))
            ax.plot(C["scan_x"][int(np.argmin(y))], min(y), "o", color=c, ms=8)
        ax.axvline(0, color=CAL, ls="--", lw=1.2)
        ax.set_xticks([-3, -2, -1, 0, 1, 2, 3], ["÷8", "÷4", "÷2", "stored", "×2", "×4", "×8"])
        ax.set_xlabel("factor on the size parameter n\n← wider distribution          narrower distribution →")
        panel(ax, let, ttl)
    axs[0].set_ylabel("PIT deviation (lower is better)")
    axs[1].legend(loc="upper left", fontsize=11, bbox_to_anchor=(0.02, 1.0)); axs[1].spines["left"].set_visible(False); axs[1].tick_params(left=False)
    axs[0].text(0.3, 0.012, "dot: the best factor", fontsize=11, color="#666")
    axs[0].annotate("low mean: nearly flat,\nno factor repairs it", xy=(-2, C["scan"]["seed0"]["mu[0,0.05)"][2]), xytext=(-2.9, 0.085), fontsize=11.5,
                    color="#8a3a28", arrowprops=dict(arrowstyle="->", color="#8a3a28"))
    fig.tight_layout(); done(fig, "scan")


def depth_mark(C, V):
    fig, axs = plt.subplots(1, 3, figsize=(W, 4.5), gridspec_kw=dict(width_ratios=[1, 1.25, 1.25]))
    ax = axs[0]
    for s, lab in STORES:
        r = C["depth"][s]
        ax.plot([0, 1, 2], [100 * v["gap"] for v in r], color=ENS if s == "ens3" else SEED, lw=3 if s == "ens3" else 1.6, marker="o",
                ms=8 if s == "ens3" else 5)
    r = C["depth"]["ens3"]
    ax.set_xticks([0, 1, 2], [f"shallowest\n({r[0]['n']})", f"middle\n({r[1]['n']})", f"deepest\n({r[2]['n']})"]); ax.axhline(0, color=CAL, ls="--", lw=1.4)
    ax.set_xlabel("third of the libraries by sequencing depth\n(number of libraries)")
    ax.set_ylabel("90% interval: observed minus calibrated\ncoverage (percentage points)")
    ax.set_ylim(-4.8, 0.6); ax.set_xlim(-0.35, 2.35); panel(ax, "a", "by depth")
    names = {"sharp_active": "sharp\nactive", "broad_active": "broad\nactive", "repressive": "repres-\nsive", "accessibility": "DNase-\nseq"}
    for ax, key, mult, let, ttl, yl in ((axs[1], "gap", 100, "b", "by mark group: interval width", "90% interval: observed minus calibrated\ncoverage (percentage points)"),
                                        (axs[2], "scale", 1, "c", "by mark group: track total", "error of the track total\n(absolute log2 units)")):
        g = [v["group"] for v in C["mark"]["ens3"]]; x = np.arange(len(g))
        for i, (s, lab) in enumerate(STORES):
            ax.plot(x + (i - 1.5) * 0.1, [mult * v[key] for v in C["mark"][s]], "o" if s != "ens3" else "D", color=ENS if s == "ens3" else SEED,
                    ms=10 if s == "ens3" else 7, ls="")
        ax.set_xticks(x, [f"{names[k]}\n({v['n']})" for k, v in zip(g, C["mark"]["ens3"])], fontsize=11)
        ax.set_ylabel(yl); panel(ax, let, ttl); ax.set_xlim(-0.5, 3.5); ax.grid(axis="x", visible=False)
        if key == "gap":
            ax.axhline(0, color=CAL, ls="--", lw=1.4); ax.set_ylim(-4.8, 0.6)
        else:
            ax.set_ylim(0, 0.23)
    axs[2].legend([Line2D([], [], marker="o", ls="", color=SEED, ms=7), Line2D([], [], marker="D", ls="", color=ENS, ms=10)],
                  ["one seed", "3-seed ensemble"], loc="upper right", fontsize=11)
    fig.tight_layout(w_pad=1.0); done(fig, "depth_mark")


def options(C, V):
    fig, ax = plt.subplots(figsize=(W, H))
    h = C["headline"]; now, sd = h["seed_mean"]["pit"], h["seed_sd"]["pit"]
    rows = [
        ("now: one seed (mean of 3 seeds)", now, "m", ENS, f"{now:.3f} ± {sd:.3f} across seeds"),
        ("now: the 3-seed ensemble", h["ens3"]["pit"], "m", ENS, f"{h['ens3']['pit']:.3f}"),
        ("bound: track total corrected with the truth, per library", h["seed_mean"]["rescaled"], "m", "#8a8780", f"{h['seed_mean']['rescaled']:.3f} (uses the truth: a bound only)"),
        ("bound: recalibration fitted on the scored libraries, seed 0", V["cal_forbidden"][1], "m", "#8a8780", f"{V['cal_forbidden'][1]:.3f} (ruled out by the PI: a bound only)"),
        ("option: a mixture head or an additive background term", V["cal_optA"], "e", BROAD, f"about {V['cal_optA']:.3f}"),
        ("option: fit the size parameter on libraries the mean did not see", V["cal_optB"], "e", BROAD, f"about {V['cal_optB']:.3f}"),
        ("option: a loss term for the track total", V["cal_optC"], "e", BROAD, f"{V['cal_optC']:.4f} at best"),
        ("option: a loss that weights every bin of a track equally", None, "e", BROAD, "size unknown"),
    ]
    y = np.arange(len(rows))[::-1]
    ax.axvspan(now - sd, now + sd, color="#e8edf4", zorder=0)
    ax.text(now, len(rows) - 0.42, "one seed standard deviation\naround the current value", ha="center", va="bottom", fontsize=11, color="#567")
    for yi, (lab, v, kind, c, txt) in zip(y, rows):
        if v is not None:
            ax.barh(yi, v, color=c if kind == "m" else "white", edgecolor=c, hatch=None if kind == "m" else "////", height=0.6, lw=1.5)
        ax.text((v or 0) + (sd if yi == len(rows) - 1 else 0) + 0.0008, yi, txt, va="center", fontsize=12, color="#222")
    ax.errorbar(now, y[0], xerr=sd, color="#111", capsize=4, lw=1.4)
    ax.set_yticks(y, [r[0] for r in rows]); ax.set_xlim(0, 0.07); ax.set_ylim(-0.6, len(rows) + 0.3)
    ax.axhline(y[3] - 0.5, color="#bbb", lw=1)
    ax.set_xlabel("headline PIT deviation, mean over 9 assays (lower is better; 0 is calibrated)")
    ax.legend([Patch(fc=ENS), Patch(fc="#8a8780"), Patch(fc="white", ec=BROAD, hatch="////")],
              ["measured", "measured bound (not a usable method)", "estimate (not measured)"], loc="lower right", fontsize=11)
    ax.grid(axis="y", visible=False)
    fig.tight_layout(); done(fig, "options")


# ------------------------------------------------------------------------------------- literature
def lit_marks(V):
    fig, axs = plt.subplots(1, 5, figsize=(W, 5.0), sharey=True, gridspec_kw=dict(width_ratios=[2, 3, 4, 3, 2.2]))
    p, o, a, t, e = V["lit_predictd"], V["lit_ocelot"], V["lit_dhica"], V["lit_dhit"], V["lit_eic"]
    spec = [
        ("PREDICTD\ngenome-wide\ncorrelation", [("H3K4\nme3\n(best)", p["sharp"], SHARP, 0), ("H3K36\nme3\n(lowest\ntissue)", p["broad"], BROAD, 0)]),
        ("Ocelot (challenge winner)\nPearson correlation\n", [("H3K4\nme3", o["sharp"], SHARP, 0), ("H3K27\nac", o["around"], SHARP, 1), ("H3K36\nme3", o["around"], BROAD, 1)]),
        ("dHICA\npeak recovery (auPRC), K562\n", [("H3K4\nme3", a["h3k4me3"], SHARP, 0), ("H3K27\nac", a["h3k27ac"], SHARP, 0),
                                              ("H3K27\nme3\n(ATAC)", a["h3k27me3_atac"], BROAD, 0), ("H3K27\nme3\n(DNase)", a["h3k27me3_dnase"], BROAD, 0)]),
        ("dHIT\nmedian Pearson\ncorrelation", [("active\nmarks", t["active"], SHARP, 0), ("H3K27\nme3", t["h3k27me3"], BROAD, 0), ("H3K27\nme3\n(mouse\nstem cell)", t["mesc"], BROAD, 0)]),
        ("one experiment,\nprocessed twice\n(Spearman)", [("H3K4me3,\nDNase\n(best)", e["high"], SHARP, 0), ("repres-\nsive\n(lowest)", e["low"], BROAD, 0)]),
    ]
    for ax, (ttl, bars), let in zip(axs, spec, "abcde"):
        x = np.arange(len(bars))
        for xi, (lab, v, c, approx) in zip(x, bars):
            ax.bar(xi, v, color="white" if approx else c, edgecolor=c, hatch="////" if approx else None, width=0.7, lw=1.4)
            up = (t["hi"] - v) if (ax is axs[3] and xi == 0) else 0
            ax.text(xi, v + up + 0.02, ("≈" if approx else "") + f"{v:.2f}", ha="center", fontsize=11.5, color="#222")
        ax.set_xticks(x, [b[0] for b in bars], fontsize=10, rotation=0); ax.set_title(f"({let}) {ttl}", fontsize=11.2)
        ax.set_ylim(0, 1.08); ax.grid(axis="x", visible=False); ax.set_xlim(-0.6, len(bars) - 0.4)
        if ax is not axs[0]:
            ax.spines["left"].set_visible(False); ax.tick_params(left=False)
    ax = axs[3]; ax.errorbar(0, t["active"], yerr=[[t["active"] - t["lo"]], [t["hi"] - t["active"]]], color="#111", capsize=4, lw=1.3)
    axs[0].set_ylabel("score reported by each paper\n(scales differ between panels)")
    fig.legend([Patch(fc=SHARP), Patch(fc=BROAD), Patch(fc="white", ec="#555", hatch="////")],
               ["sharp active mark", "broad or repressive mark", "approximate: the paper says “around”"], loc="lower center", ncol=3, fontsize=11.5)
    fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=1.2); done(fig, "lit_marks")


def chromimpute(V):
    fig, ax = plt.subplots(figsize=(W, 3.9))
    c = V["lit_chromimpute"]
    rows = [("H3K36me3, H3K27me3, H3K9me3\n(broad and repressive)", c["broad"], BROAD), ("H3K4me1, H3K4me2, H3K4me3", c["h3k4"], SHARP), ("acetylation marks", c["acetyl"], SHARP)]
    for yi, (lab, (lo, hi), col) in zip((2, 1, 0), rows):
        ax.barh(yi, hi - lo, left=lo, color=col, height=0.5)
        ax.text(hi + 2 if hi < 60 else lo - 2, yi, f"{lo} to {hi}%", va="center", ha="left" if hi < 60 else "right", fontsize=14, fontweight="bold", color=col)
    ax.axvline(100, color=CAL, ls="--", lw=1.4)
    ax.text(101.5, 2.45, "full performance:\nthe same mark in\nother cell types\nis also an input", fontsize=11.5, color="#444", va="top")
    ax.set_yticks((2, 1, 0), [r[0] for r in rows]); ax.set_xlim(0, 128); ax.set_ylim(-0.5, 2.6)
    ax.set_xlabel("ChromImpute: share of full performance kept when only the other marks\nof the same sample are inputs (%)", loc="left")
    ax.set_xticks([0, 20, 40, 60, 80, 100]); ax.grid(axis="y", visible=False)
    fig.tight_layout(); done(fig, "chromimpute")


def pvalue(V):
    from scipy.stats import poisson
    fig, ax = plt.subplots(figsize=(W, 4.4))
    k = np.arange(0, 17)
    for lam, c in ((1, "#9fc0e6"), (V["lit_pvalue"]["background"], ALONE), (4, ENS)):
        ax.plot(k, -np.log10(poisson.sf(k - 1, lam)), color=c, lw=2.6, marker="o", ms=5, label=f"expected background of {lam} read{'s' if lam > 1 else ''}")
    lam = V["lit_pvalue"]["background"]
    for kk in V["lit_pvalue"]["points"]:
        v = -np.log10(poisson.sf(kk - 1, lam))
        ax.annotate(f"{kk} reads → {v:.2f}", (kk, v), xytext=(-40, 62), textcoords="offset points", fontsize=12.5, fontweight="bold", color=ALONE,
                    arrowprops=dict(arrowstyle="-", color=ALONE), bbox=dict(fc="white", ec="none", pad=1.5), ha="center")
    ax.set_xlabel("read count in the bin"); ax.set_ylabel("signal value: −log10 of the Poisson p-value")
    ax.set_xlim(0, 16); ax.set_ylim(0, 12); ax.legend(loc="upper left")
    ax.text(0.99, 0.05, "arithmetic of the conversion; its effect on the scores was not tested", transform=ax.transAxes, ha="right", fontsize=11, color="#777")
    fig.tight_layout(); done(fig, "pvalue")


# ------------------------------------------------------------------------------------- discussion
def leads(D, V):
    fig, ax = plt.subplots(figsize=(W, 5.5))
    rows = [
        ("Make the model learn what the cross-cell\nregression knows (rare assays, nearest cell types)", V["lead_crosscell"], "board and literature"),
        ("Make the model use many visible assays\nin rich cell types (training mask)", V["lead_rich"], "board"),
        ("Predict the two DNase-seq experiments\nthat are now filled with the average", V["lead_dnase"], "board"),
        ("Background order of the signal track\n(count-to-signal conversion, control)", V["lead_background"], "board and literature"),
        ("Ceiling, shrinkage, metadata conditioning,\nloss function, more regions", V["lead_closed"], "board"),
        ("Longer training", V["lead_training"], "board"),
        ("Longer context, coarse-scale loss or inputs", V["lead_context"], "board and literature"),
        ("Pretrained sequence encoder", V["lead_sequence"], "board and literature"),
        ("Output distribution shape", V["lead_shape"], "board and calibration"),
        ("Bigger model", V["lead_size"], "board"),
    ]
    y = np.arange(len(rows))[::-1]
    ax.axvspan(0, V["tie"], color="#eeece6", zorder=0)
    ax.text(V["tie"] + 0.0008, -0.72, f"shaded: below {V['tie']}, a tie on the board", ha="left", va="center", fontsize=10.5, color="#777")
    for yi, (lab, v, src) in zip(y, rows):
        c = EVID[v["evidence"]]
        if "hi" in v:
            ax.barh(yi, v["hi"] - v["lo"], left=v["lo"], color=c, height=0.56, edgecolor="#444", lw=0.8)
            if v["lo"] == 0:
                ax.text(v["hi"] + 0.0008, yi, f"up to {v['hi']:g}" if "hi_low" not in v else f"at most {v['hi_low']:g} to {v['hi']:g}", va="center", fontsize=12, fontweight="bold")
            else:
                ax.text(v["hi"] + 0.0008, yi, f"{v['lo']:g} to {v['hi']:g}", va="center", fontsize=12, fontweight="bold")
        else:
            ax.plot(0.0012, yi, "s", ms=11, color=c, mec="#444", mew=0.8)
            ax.text(0.003, yi, v["text"] + " (no number)", va="center", fontsize=12, style="italic", color="#444")
        ax.text(0.063, yi, v["cost"], va="center", fontsize=11, color="#333")
    ax.plot([0.0535, 0.0535], [y[0] + 0.3, y[1] - 0.3], color="#555", lw=1.4)
    ax.text(0.0542, (y[0] + y[1]) / 2, "may be\none lead", fontsize=10.5, color="#555", va="center")
    ax.text(0.063, len(rows) - 0.35, "cheapest test, as the reports give it", fontsize=11, color="#777", va="bottom", fontweight="bold")
    ax.set_yticks(y, [r[0] for r in rows], fontsize=11.5); ax.set_xlim(0, 0.104); ax.set_ylim(-1.0, len(rows) + 0.35)
    ax.set_xticks([0, 0.01, 0.02, 0.03, 0.04, 0.05])
    ax.set_xlabel("room on the board mean (a bound, not a forecast)", loc="left", fontsize=12)
    ax.legend([Patch(fc=EVID[k], ec="#444") for k in ("strong", "moderate", "weak", "none")],
              ["strong evidence", "moderate", "weak", "none"], loc="lower right", bbox_to_anchor=(1.0, -0.19), ncol=4, fontsize=11, columnspacing=1.0)
    ax.grid(axis="y", visible=False)
    fig.tight_layout(rect=(0, 0.02, 1, 1)); done(fig, "leads")


def make_all(D, C, V):
    for f in (standing, measures, field, groups, avail, whatif, sweep, per_exp, mask, flat, model_schematic, leads):
        f(D, V)
    cal_schematic(D, V)
    for f in (coverage, by_mean, tail, libs, scan, depth_mark, options):
        f(C, V)
    for f in (lit_marks, chromimpute, pvalue):
        f(V)
    return OUT
