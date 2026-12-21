"""Figures and summary numbers of the t434 data study, from the small JSON results.
    python -m tools.t434.gaze.figs <dir with marg/reps/xcell/xassay/arms/deep .json> <out dir>
Runs on the laptop (no counts are read). Writes fig*.png and numbers.json into <out dir>."""
from __future__ import annotations

import collections
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CLS = {"narrow_histone": "#1f77b4", "broad_histone": "#d62728", "accessibility_dnase": "#2ca02c",
       "accessibility_atac": "#9467bd", "control": "#7f7f7f"}
CLN = {"narrow_histone": "narrow histone", "broad_histone": "broad histone",
       "accessibility_dnase": "DNase-seq", "accessibility_atac": "ATAC-seq", "control": "control"}
BIG = ["DNase-seq", "H3K4me3", "H3K27ac", "H3K4me1", "H3K9ac", "H3K4me2", "H2AFZ", "H3K36me3",
       "H3K27me3", "H3K9me3", "H3K79me2", "H4K20me1"]
N = {}


def med(v):
    v = [float(x) for x in v if x is not None and np.isfinite(float(x))]
    return float(np.median(v)) if v else float("nan")


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(out / name, dpi=110)
    plt.close(fig)


def r2(y, cols):
    X = np.column_stack([np.ones(len(y))] + cols)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    n, p = X.shape   # adjusted R^2, so a factor with many levels (cell) is not flattered
    return 1 - (((y - X @ b) ** 2).sum() / max(n - p, 1)) / (((y - y.mean()) ** 2).sum() / (n - 1))


def onehot(v):
    u = sorted(set(v))
    return [np.array([float(x == k) for x in v]) for k in u[1:]]


def main(src, out):
    src, out = Path(src), Path(out)
    L = lambda n: json.loads((src / n).read_text())
    marg = L("marg.json")
    R = marg["rows"]
    for r in R:
        r["cls"] = r["assay_class"]
    byrow = {r["row"]: r for r in R}
    bya = collections.defaultdict(list)
    byc = collections.defaultdict(list)
    for r in R:
        bya[r["assay"]].append(r)
        byc[r["cls"]].append(r)
    N["n_base"] = len(R)
    N["n_by_role"] = dict(collections.Counter(r["in_eic"] for r in R))

    # ---- fig01 marginals
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    for c, v in byc.items():
        ax[0].scatter([r["mean"] for r in v], [r["zero"] for r in v], s=9, c=CLS[c], label=CLN[c], alpha=.7)
    x = np.logspace(-1, 2, 100)
    ax[0].plot(x, np.exp(-x), "k--", lw=1, label="Poisson with the same mean")
    ax[0].set(xscale="log", xlabel="mean count per 25 bp bin", ylabel="fraction of bins with count 0",
              title="Zeros: far more than a Poisson with the same mean")
    ax[0].legend(fontsize=7)
    names = [a for a in BIG + ["chipseq-control"] if a in bya]
    ax[1].boxplot([[r["top1_share"] for r in bya[a]] for a in names], labels=[a.replace("chipseq-", "") for a in names], showfliers=False)
    ax[1].set(ylabel="share of all counts in the top 1% of bins", title="Signal concentration by assay")
    ax[1].tick_params(axis="x", rotation=70)
    pools = marg["pools"]
    for c, v in byc.items():
        ax[2].plot([p * 25 for p in pools], [med([r[f"cv2_{p}"] for r in v]) for p in pools], "o-", c=CLS[c], label=CLN[c])
    ax[2].set(xscale="log", yscale="log", xlabel="window size (bp)", ylabel="extra-Poisson CV$^2$ of window sums (= 1 / NB size)",
              title="Marginal over-dispersion across the genome")
    ax[2].legend(fontsize=7)
    save(fig, out, "fig01_marginals.png")
    N["marg"] = {c: {k: med([r.get(k) for r in v]) for k in
                     ("mean", "zero", "zero_poisson", "zero_nb", "nb_size_mom", "vmr_1", "top1_share", "top10_share",
                      "hill_alpha", "q99", "q9999", "pr_pearson", "pr_spearman", "ceil_pearson", "pr_pearson_40",
                      "pr_pearson_400", "floor_mse", "floor_mse_top1", "t_var", "peak_w_massmedian", "peak_cov",
                      "peak_reads", "cv2_1", "cv2_40", "cv2_400")} | {"n": len(v)} for c, v in byc.items()}
    # depth scaling of the per-experiment statistics within class
    dep = {}
    for c, v in byc.items():
        if len(v) < 10:
            continue
        ld = np.log2([float(r["depth_reads"]) for r in v])
        dep[c] = {k: float(np.corrcoef(ld, [r[k] for r in v])[0, 1]) for k in ("zero", "top1_share", "pr_pearson", "hill_alpha")}
        dep[c]["corr_log_mean_log_depth"] = float(np.corrcoef(ld, np.log2([r["mean"] for r in v]))[0, 1])
        dep[c]["depth_median_M"] = med([float(r["depth_reads"]) / 1e6 for r in v])
        dep[c]["depth_p10_M"] = float(np.quantile([float(r["depth_reads"]) / 1e6 for r in v], .1))
        dep[c]["depth_p90_M"] = float(np.quantile([float(r["depth_reads"]) / 1e6 for r in v], .9))
    N["depth_corr"] = dep

    # ---- fig02 noise autocorrelation
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    infl = {}
    for c, v in byc.items():
        A = np.array([r["noise_acf_count"] for r in v if "noise_acf_count" in r])
        ax[0].plot(np.array(marg["noise_lags"]) * 25, np.median(A, 0), "o-", ms=3, c=CLS[c], label=CLN[c])
        f = 1 + 2 * A[:, 1:].sum(1)
        infl[c] = float(np.median(f))
        ax[1].hist(f, bins=np.linspace(1, 12, 34), color=CLS[c], alpha=.55, label=CLN[c])
    for r in R:
        if "noise_acf_count" in r:
            r["infl"] = 1 + 2 * float(np.sum(r["noise_acf_count"][1:]))
    ax[0].set(xlim=(0, 500), xlabel="distance between bins (bp)", ylabel="correlation of the sampling noise",
              title="Noise is shared between neighbouring bins")
    ax[0].legend(fontsize=7)
    ax[1].set(xlabel="variance inflation of a window sum (1 + 2 x sum of noise correlations)", ylabel="experiments",
              title="Each read is counted this many times")
    ax[1].legend(fontsize=7)
    fl = [float(r["frag_len"]) for r in R if r.get("frag_len") not in ("", None) and "infl" in r]
    ax[2].scatter(fl, [r["infl"] for r in R if r.get("frag_len") not in ("", None) and "infl" in r], s=8,
                  c=[CLS[r["cls"]] for r in R if r.get("frag_len") not in ("", None) and "infl" in r])
    xx = np.linspace(50, 400, 10)
    ax[2].plot(xx, xx / 25, "k--", lw=1, label="fragment length / 25 bp")
    ax[2].set(xlabel="fragment length in the table (bp)", ylabel="variance inflation", title="The inflation is the fragment length in bins")
    ax[2].legend(fontsize=7)
    save(fig, out, "fig02_noise_autocorrelation.png")
    N["noise_inflation"] = infl
    N["noise_acf_lag1"] = {c: med([r["noise_acf_count"][1] for r in v if "noise_acf_count" in r]) for c, v in byc.items()}

    # ---- fig03 replicate dispersion
    reps = L("reps.json")
    E = reps["edges"]
    rb = collections.defaultdict(list)
    for r in reps["rows"]:
        rb[r["assay_class"]].append(r)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    N["reps"] = {}
    for c, v in rb.items():
        F = np.array([[np.nan if f is None else f for f in r["F"]] for r in v], float)
        S = np.array([[np.nan if f is None else f for f in r["S"]] for r in v], float)
        okc = np.sum(np.isfinite(F), 0) >= max(3, len(v) // 4)
        f, s = np.nanmedian(F[:, okc], 0), np.nanmedian(S[:, okc], 0)
        ax[0].plot(s, f, "o-", ms=3, c=CLS[c], label=f"{CLN[c]} (n={len(v)})")
        size = (s - f) / (2 * np.maximum(f - 1, 1e-6))
        m = (f > 1.03) & (s >= 3)
        ax[1].plot(s[m] / 2, size[m], "o-", ms=3, c=CLS[c], label=CLN[c])
        F40 = np.array([r["F40"] for r in v if len(r["F40"]) == 12])
        in40 = med([byr for byr in [0]])
        N["reps"][c] = {"n": len(v), "pearson": med([r["pearson"] for r in v]), "spearman": med([r["spearman"] for r in v]),
                        "mse": med([r["mse"] for r in v]), "mse_top1": med([r["mse_top1"] for r in v]),
                        "pearson_1kb": med([r["pearson_40"] for r in v]), "pearson_10kb": med([r["pearson_400"] for r in v]),
                        "F_1kb_median": float(np.median(F40[:, 2:10])) if len(F40) else None,
                        "nb_size_25bp": {f"{a:.0f}": float(b) for a, b in zip(s[m] / 2, size[m])},
                        "F_25bp": {f"{a:.0f}": float(b) for a, b in zip(s, f)}}
        if len(F40):
            ax[2].bar(CLN[c], np.median(F40[:, 2:10]), color=CLS[c])
            ax[2].plot([CLN[c]], [infl.get(c, np.nan)], "k_", ms=30, mew=2)
    ax[0].axhline(1, c="k", ls="--", lw=1)
    ax[0].set(xscale="log", yscale="log", xlabel="count in the bin, both replicates summed", ylabel="variance between replicates / Poisson variance",
              title="Replicates at 25 bp: Poisson at low counts")
    ax[0].legend(fontsize=7)
    ax[1].set(xscale="log", yscale="log", xlabel="mean count per replicate", ylabel="implied NB size (larger = closer to Poisson)",
              title="Implied NB size between replicates")
    ax[1].legend(fontsize=7)
    ax[2].set(ylabel="variance between replicates / Poisson, 1 kb windows", title="1 kb: bars = replicates, line = read sharing alone")
    ax[2].tick_params(axis="x", rotation=20)
    save(fig, out, "fig03_replicate_dispersion.png")

    # ---- fig04 noise ceiling
    fig, ax = plt.subplots(1, 2, figsize=(15, 4.6))
    names = sorted([a for a in bya if len(bya[a]) >= 3], key=lambda a: -med([r.get("ceil_pearson") for r in bya[a]]))
    x = np.arange(len(names))
    for k, lab, mk in (("pr_pearson", "two halves of the reads, 25 bp", "o"), ("pr_pearson_40", "two halves, 1 kb", "s"), ("pr_pearson_400", "two halves, 10 kb", "^"),
                       ("ceil_pearson", "ceiling for a perfect model at 25 bp", "*")):
        ax[0].plot(x, [med([r.get(k) for r in bya[a]]) for a in names], mk + "-", lw=.6, ms=6 if mk == "*" else 4, label=lab)
    ax[0].set_xticks(x)
    ax[0].set_xticklabels([a.replace("chipseq-", "") for a in names], rotation=80, fontsize=7)
    ax[0].set(ylabel="Pearson correlation (arcsinh of fold over uniform)", ylim=(0, 1), title="Noise ceiling by assay (median over experiments)")
    ax[0].legend(fontsize=7)
    for c, v in byc.items():
        ax[1].scatter([float(r["depth_reads"]) / 1e6 for r in v], [r.get("ceil_pearson", np.nan) for r in v], s=9, c=CLS[c], label=CLN[c], alpha=.7)
    ax[1].set(xscale="log", xlabel="depth (million reads)", ylabel="ceiling Pearson at 25 bp", title="The ceiling is set by depth and by how concentrated the signal is")
    ax[1].legend(fontsize=7)
    save(fig, out, "fig04_noise_ceiling.png")
    N["ceiling_by_assay"] = {a: {"n": len(bya[a]), "pr25": med([r.get("pr_pearson") for r in bya[a]]), "ceil25": med([r.get("ceil_pearson") for r in bya[a]]),
                                 "pr1kb": med([r.get("pr_pearson_40") for r in bya[a]]), "pr10kb": med([r.get("pr_pearson_400") for r in bya[a]]),
                                 "floor_mse": med([r.get("floor_mse") for r in bya[a]]), "t_var": med([r.get("t_var") for r in bya[a]])} for a in bya}

    # ---- fig05 / fig06 cross-cell
    xc = L("xcell.json")
    blk = {(b["assay"], b["res"]): b for b in xc["blocks"]}
    big = [a for a in BIG if (a, 1) in blk and blk[(a, 1)]["n_train"] >= 6]
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    x = np.arange(len(big))
    ax[0].bar(x - .2, [blk[(a, 1)]["mean_share"] for a in big], .4, label="25 bp")
    ax[0].bar(x + .2, [blk[(a, 40)]["mean_share"] for a in big], .4, label="1 kb")
    ax[0].set_xticks(x); ax[0].set_xticklabels(big, rotation=70, fontsize=8)
    ax[0].set(ylabel="share of variance explained by the cross-cell mean", title="How much of a track is the same in every cell")
    ax[0].legend(fontsize=7)
    for a in big:
        sp = np.cumsum(blk[(a, 40)]["spectrum"])
        ax[1].plot(np.arange(1, len(sp) + 1), sp, "o-", ms=3, label=f"{a} (n={blk[(a, 40)]['n_train']}, eff. rank {blk[(a, 40)]['eff_rank']:.0f})")
    ax[1].set(xlabel="number of principal directions", ylabel="cumulative share of the cell-specific variance (1 kb)", title="Cell-specific variance has no sharp low-rank cut")
    ax[1].legend(fontsize=6)
    ks = ["corr_mean_cal", "corr_rank1", "corr_rank2", "corr_rank3", "corr_rank5", "corr_rank8", "corr_ols"]
    kl = ["mean", "1", "2", "3", "5", "8", "all cells"]
    N["xcell"] = {}
    for a in big:
        for res, ls in ((1, "-"), (40, ":")):
            T = [t for t in blk[(a, res)]["targets"] if t["in_eic"] == "train" and "corr_ols" in t]
            vals = [med([t.get(k) for t in T]) for k in ks]
            if res == 1:
                ax[2].plot(range(len(ks)), vals, "o" + ls, ms=3, label=a)
            ce = med([byrow[t["row"]].get("ceil_pearson") for t in T]) if res == 1 else med([np.sqrt(2 * byrow[t["row"]]["pr_pearson_40"] / (1 + byrow[t["row"]]["pr_pearson_40"])) for t in T])
            V = [t for t in blk[(a, res)]["targets"] if t["in_eic"] == "val" and "corr_mean" in t]
            N["xcell"][f"{a}@{res}"] = dict(zip(kl, vals)) | {"ceiling": ce, "knn1": med([t.get("corr_knn1") for t in T]), "knn5": med([t.get("corr_knn5") for t in T]),
                                                             "mean_share": blk[(a, res)]["mean_share"], "eff_rank": blk[(a, res)]["eff_rank"], "n_train": blk[(a, res)]["n_train"],
                                                             "pc1_share": blk[(a, res)]["spectrum"][0], "mse_mean": med([t["mse_mean"] for t in T]), "mse_mean_cal": med([t["mse_mean_cal"] for t in T]),
                                                             "mse_ols": med([t.get("mse_ols") for t in T]), "val_mean": med([t["corr_mean"] for t in V]), "val_ols": med([t.get("corr_ols") for t in V]),
                                                             "floor_mse": med([byrow[t["row"]].get("floor_mse") for t in T])}
    ax[2].set_xticks(range(len(ks))); ax[2].set_xticklabels(kl)
    ax[2].set(xlabel="mean of other cells + k principal directions", ylabel="Pearson on chr8 + chr21 (25 bp, left-out training track)", title="Low rank is enough: 3 directions match all cells")
    ax[2].legend(fontsize=6)
    save(fig, out, "fig05_cross_cell_rank.png")

    fig, ax = plt.subplots(1, 2, figsize=(15, 4.6))
    w = .2
    for i, (k, lab) in enumerate((("mean", "mean of other cells"), ("knn5", "mean of 5 most similar cells (oracle)"), ("all cells", "best linear mix of all other cells"), ("ceiling", "noise ceiling"))):
        ax[0].bar(x + (i - 1.5) * w, [N["xcell"][f"{a}@1"][k] for a in big], w, label=lab)
    ax[0].plot(x - 1.5 * w, [N["xcell"][f"{a}@1"]["val_mean"] for a in big], "kx", label="validation tracks, mean of other cells")
    ax[0].set_xticks(x); ax[0].set_xticklabels(big, rotation=70, fontsize=8)
    ax[0].set(ylabel="Pearson at 25 bp", title="Same-assay baselines against the noise ceiling", ylim=(0, 1))
    ax[0].legend(fontsize=7)
    st = xc["strata"]
    lab = ["bottom 80%", "80-95%", "95-99%", "top 1%"]
    bot = np.zeros(len(big))
    sh = {}
    for j in range(4):
        vals = []
        for a in big:
            T = [t for t in blk[(a, 1)]["targets"] if "sse_share" in t]
            vals.append(float(np.median([t["sse_share"][j] for t in T])))
        vals = np.array(vals)
        ax[1].bar(x, vals, bottom=bot, label=lab[j] + " of bins (by the target's own signal)")
        bot += vals
        sh[lab[j]] = float(np.median(vals))
    ax[1].set_xticks(x); ax[1].set_xticklabels(big, rotation=70, fontsize=8)
    ax[1].set(ylabel="share of the squared error of the cross-cell mean", title="Where the baseline's error sits")
    ax[1].legend(fontsize=7, loc="lower right")
    save(fig, out, "fig06_baseline_gap.png")
    N["sse_share"] = sh
    N["bias_stratum"] = {a: np.nanmedian(np.array([[np.nan if q is None else q for q in t["bias_stratum"]] for t in blk[(a, 1)]["targets"] if "bias_stratum" in t], float), 0).tolist() for a in big}
    N["mse_stratum"] = {a: np.nanmedian(np.array([[np.nan if q is None else q for q in t["mse_stratum"]] for t in blk[(a, 1)]["targets"] if "mse_stratum" in t], float), 0).tolist() for a in big}

    # ---- fig07 cross-assay
    xa = L("xassay.json")
    core = [a for a in xa["core"]]

    def cm(res):
        acc = collections.defaultdict(list)
        for c in xa["cells"]:
            M = np.array(c["corr"][str(res)])
            for i, a in enumerate(c["assays"]):
                for j, b in enumerate(c["assays"]):
                    if i != j:
                        acc[(a, b)].append(M[i, j])
        return np.array([[np.median(acc[(a, b)]) if (a, b) in acc else np.nan for b in core] for a in core])
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    for i, res in enumerate((1, 400)):
        M = cm(res)
        im = ax[i].imshow(M, vmin=-.3, vmax=1, cmap="RdBu_r")
        ax[i].set_xticks(range(len(core))); ax[i].set_yticks(range(len(core)))
        ax[i].set_xticklabels([a.replace("chipseq-", "") for a in core], rotation=80, fontsize=7)
        ax[i].set_yticklabels([a.replace("chipseq-", "") for a in core], fontsize=7)
        for p in range(len(core)):
            for q in range(len(core)):
                if np.isfinite(M[p, q]):
                    ax[i].text(q, p, f"{M[p, q]:.1f}".replace("0.", "."), ha="center", va="center", fontsize=5.5)
        ax[i].set_title(f"Correlation between assays in one cell, {res * 25} bp bins")
        N[f"xassay_corr_{res}"] = {f"{a}|{b}": float(M[p, q]) for p, a in enumerate(core) for q, b in enumerate(core) if p < q and np.isfinite(M[p, q])}
    ols = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in xa["cells"]:
        for i, a in enumerate(c["assays"]):
            for res in xa["res"]:
                ols[a][res].append(c["ols"][str(res)][i])
    N["xassay_ols"] = {}
    for a in BIG + ["chipseq-control"]:
        if a in ols and len(ols[a][1]) >= 3:
            v = [float(np.median(ols[a][r])) for r in xa["res"]]
            ax[2].plot([r * 25 for r in xa["res"]], v, "o-", ms=3, label=a.replace("chipseq-", ""))
            N["xassay_ols"][a] = dict(zip([str(r * 25) for r in xa["res"]], v))
    ax[2].set(xscale="log", xlabel="bin size (bp)", ylabel="Pearson, assay predicted from the cell's other assays (linear)", title="Other assays of the same cell predict each assay better at coarse scale")
    ax[2].legend(fontsize=6)
    save(fig, out, "fig07_cross_assay.png")

    # ---- fig08 lag structure
    lg = collections.defaultdict(list)
    for c in xa["cells"]:
        for k, v in c["lag"].items():
            lg[k].append(v)
            a, b = k.split("|")
            if a != b:
                lg[f"{b}|{a}"].append(v)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    lags = np.array(xa["lags"]) * 25
    N["lag_half"] = {}
    for k in ["DNase-seq|H3K4me3", "DNase-seq|H3K27ac", "H3K27ac|H3K4me1", "H3K4me3|H3K27ac", "H3K36me3|H3K79me2", "H3K27me3|H3K9me3", "H3K36me3|H3K27me3", "H3K4me3|chipseq-control", "H3K9me3|chipseq-control"]:
        if k in lg:
            m = np.median(lg[k], 0)
            ax[0].plot(lags[1:], m[1:], "o-", ms=3, label=f"{k.replace('|', ' x ').replace('chipseq-', '')} (0 bp: {m[0]:.2f})")
            N["lag_half"][k] = {"r0": float(m[0]), "r_1kb": float(np.interp(1000, lags, m)), "r_10kb": float(m[-1])}
    ax[0].set(xscale="log", xlabel="distance (bp)", ylabel="cross-correlation at 25 bp", title="Assay pairs stay correlated over kilobases")
    ax[0].legend(fontsize=6)
    ml = np.array(marg["lags"]) * 25
    N["acf"] = {}
    for a in BIG + ["chipseq-control"]:
        if a in bya:
            A = np.median([r["acf_signal"] for r in bya[a] if "acf_signal" in r], 0)
            Ar = np.median([r["acf"] for r in bya[a]], 0)
            ax[1].plot(ml, A, "-", label=a.replace("chipseq-", ""))
            half = float(np.interp(0.5, A[::-1], ml[::-1]))
            N["acf"][a] = {"half_bp": half, "at_1kb": float(np.interp(1000, ml, A)), "at_10kb": float(np.interp(10000, ml, A)), "at_100kb": float(A[-1]),
                           "raw_lag1": float(Ar[0]), "raw_at_200bp": float(np.interp(200, ml, Ar)), "signal_at_200bp": float(np.interp(200, ml, A))}
    ax[1].set(xscale="log", xlabel="distance (bp)", ylabel="autocorrelation of the signal (noise removed with read halves)", title="Signal autocorrelation: a fast part and a very slow part")
    ax[1].legend(fontsize=6)
    names = [a for a in BIG + ["chipseq-control"] if a in bya]
    ax[2].boxplot([[r["peak_w_massmedian"] * 25 for r in bya[a] if "peak_w_massmedian" in r] for a in names], labels=[a.replace("chipseq-", "") for a in names], showfliers=False)
    ax[2].set(yscale="log", ylabel="width of enriched runs holding half of the enriched reads (bp)", title="Width of enriched regions by assay")
    ax[2].tick_params(axis="x", rotation=70)
    save(fig, out, "fig08_spatial_structure.png")
    N["peaks"] = {a: {k: med([r.get(k) for r in bya[a]]) for k in ("peak_w_median", "peak_w_massmedian", "peak_w_p90", "peak_cov", "peak_reads", "n_peaks")} for a in names}

    # ---- fig09 covariates
    tg = [r for r in R if r["cls"] != "control" and "pr_pearson" in r]
    lm = {}
    for b in xc["blocks"]:
        if b["res"] == 1:
            for t in b["targets"]:
                if "corr_mean" in t:
                    lm[t["row"]] = t["corr_mean"]
    stats_ = {"zero fraction": lambda r: r["zero"], "top-1% share": lambda r: r["top1_share"], "half-vs-half Pearson": lambda r: r["pr_pearson"],
              "signal variance": lambda r: r["t_var"], "autocorrelation at 1 kb": lambda r: float(np.interp(1000, ml, r["acf_signal"])),
              "agreement with the cross-cell mean": lambda r: lm.get(r["row"], np.nan)}
    cov = {"depth": lambda rs: [np.log2([float(r["depth_reads"]) for r in rs])], "read length": lambda rs: [np.array([float(r["read_length"]) for r in rs])],
           "run type": lambda rs: onehot([r["run_type"] for r in rs]), "lab": lambda rs: onehot([r["lab"] for r in rs]),
           "fragment length": lambda rs: [np.array([float(r["frag_len"] or 0) for r in rs])], "pipeline/layer": lambda rs: onehot([r["layer"] for r in rs]),
           "cell": lambda rs: onehot([r["cell"] for r in rs])}
    fig, ax = plt.subplots(1, 2, figsize=(16, 4.6))
    N["cov_r2"] = {}
    xs = np.arange(len(stats_))
    wd = .1
    for ci, (cn, cf) in enumerate([("assay only", None)] + list(cov.items())):
        vals = []
        for sn, sf in stats_.items():
            rs = [r for r in tg if np.isfinite(sf(r))]
            y = np.array([sf(r) for r in rs])
            base = onehot([r["assay"] for r in rs])
            r0 = r2(y, base)
            if cf is None:
                vals.append(r0)
                N["cov_r2"].setdefault(sn, {})["assay"] = float(r0)
            else:
                n_, p_ = len(y), len(base) + len(cf(rs))
                r1 = r2(y, base + cf(rs))
                gain = (r1 - r0) / max(1 - r0, 1e-9)
                vals.append(gain)
                N["cov_r2"][sn][cn] = float(gain)
        ax[0].bar(xs + (ci - 3.5) * wd, vals, wd, label=cn if cf is None else f"+ {cn} (share of what assay leaves)")
    ax[0].set_xticks(xs); ax[0].set_xticklabels(list(stats_), rotation=20, fontsize=8)
    ax[0].set(ylabel="adjusted R$^2$", title="What explains between-experiment differences in track statistics", ylim=(0, 1))
    ax[0].legend(fontsize=6)
    arms = [r for r in L("arms.json")["rows"] if "error" not in r]
    ab = collections.defaultdict(list)
    for r in arms:
        ab[r["arm_knob"] + r["arm_value"]].append(r)
    order = [k for k in ("crop36", "crop50", "nodedup", "se1", "mapq0", "depth0.125") if k in ab]
    nice = {"crop36": "reads cut to 36 bp", "crop50": "reads cut to 50 bp", "nodedup": "duplicates kept", "se1": "read 1 only", "mapq0": "no mapping-quality filter", "depth0.125": "1/8 of the reads"}
    ax[1].boxplot([[r["mse"] for r in ab[k]] for k in order], labels=[f"{nice[k]}\n(n={len(ab[k])})" for k in order], showfliers=False)
    ax[1].axhline(med([r.get("floor_mse") for r in tg]), c="r", ls="--", lw=1, label="median sampling-noise floor of a full-depth track")
    ax[1].set(yscale="log", ylabel="MSE against the base view (same reads)", title="Same reads, processed another way: effect size of each covariate")
    ax[1].tick_params(axis="x", labelsize=7)
    ax[1].legend(fontsize=7)
    save(fig, out, "fig09_covariates.png")
    N["arms"] = {}
    for k, v in ab.items():
        bc = collections.defaultdict(list)
        for r in v:
            bc[r["assay_class"]].append(r)
        N["arms"][k] = {c: {"n": len(q), "pearson": med([r["pearson"] for r in q]), "mse": med([r["mse"] for r in q]), "count_ratio_top1": med([r["count_ratio_top1"] for r in q]),
                            "count_ratio_rest": med([r["count_ratio_rest"] for r in q]), "mean_ratio": med([r["arm"]["mean"] / r["base"]["mean"] for r in q]),
                            "vmr_arm": med([r["arm"]["vmr"] for r in q]), "vmr_base": med([r["base"]["vmr"] for r in q]), "zero_arm": med([r["arm"]["zero"] for r in q]), "zero_base": med([r["base"]["zero"] for r in q])} for c, q in bc.items()}
    # principal directions of the cell x position matrix against covariates
    pcc = {}
    for a in big:
        b = blk[(a, 40)]
        rs = [byrow[i] for i in b["pc_rows"]]
        ld = np.log2([float(r["depth_reads"]) for r in rs])
        pcc[a] = {"pc1_share": b["spectrum"][0], "pc1_r2_depth": float(np.corrcoef(ld, b["pc_scores"][0])[0, 1] ** 2), "pc2_r2_depth": float(np.corrcoef(ld, b["pc_scores"][1])[0, 1] ** 2),
                  "pc1_r2_lab": float(r2(np.array(b["pc_scores"][0]), onehot([r["lab"] for r in rs]))) if len(set(r["lab"] for r in rs)) > 1 else None,
                  "pc1_r2_quality": float(np.corrcoef([r["pr_pearson"] for r in rs], b["pc_scores"][0])[0, 1] ** 2), "n": len(rs), "n_labs": len(set(r["lab"] for r in rs))}
    N["pc_vs_covariates"] = pcc

    # ---- fig10 validation against training
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    val = [r for r in tg if r["in_eic"] == "val"]
    trn = [r for r in tg if r["in_eic"] == "train"]
    feats = {"log2 depth": lambda r: np.log2(float(r["depth_reads"])), "zero fraction": lambda r: r["zero"], "top-1% share": lambda r: r["top1_share"],
             "half-vs-half Pearson": lambda r: r["pr_pearson"], "agreement with cross-cell mean": lambda r: lm.get(r["row"], np.nan)}
    Z = collections.defaultdict(list)
    for r in val:
        ref = [q for q in trn if q["assay"] == r["assay"]]
        if len(ref) < 3:
            continue
        for fn, f in feats.items():
            x = np.array([f(q) for q in ref])
            x = x[np.isfinite(x)]
            if len(x) >= 3 and np.isfinite(f(r)):
                Z[fn].append((f(r) - x.mean()) / (x.std() + 1e-9))
    ax[0].boxplot([Z[k] for k in feats], labels=[k.replace(" ", "\n") for k in feats], showfliers=True)
    ax[0].axhline(0, c="k", lw=.5); ax[0].axhline(2, c="r", ls=":", lw=.8); ax[0].axhline(-2, c="r", ls=":", lw=.8)
    ax[0].set(ylabel="z-score against training tracks of the same assay", title=f"Validation tracks inside the training range (n={len(Z['zero fraction'])})")
    ax[0].tick_params(axis="x", labelsize=7)
    N["val_z"] = {k: {"median": med(v), "frac_abs_gt2": float(np.mean(np.abs(v) > 2)), "n": len(v)} for k, v in Z.items()}
    cats = {}
    for k in ("lab", "run_type", "read_length", "layer"):
        seen = collections.defaultdict(set)
        for q in trn:
            seen[q["assay"]].add(q[k])
        allv = {q[k] for q in trn}
        cats[k] = {"unseen_for_assay": int(sum(r[k] not in seen[r["assay"]] for r in val)), "unseen_anywhere": int(sum(r[k] not in allv for r in val)), "n": len(val),
                   "val": dict(collections.Counter(r[k] for r in val)), "train": dict(collections.Counter(r[k] for r in trn))}
    N["val_categorical"] = cats
    ax[1].hist([np.log2(float(r["depth_reads"]) / 1e6) for r in trn], bins=25, alpha=.6, density=True, label=f"training (n={len(trn)})")
    ax[1].hist([np.log2(float(r["depth_reads"]) / 1e6) for r in val], bins=12, alpha=.6, density=True, label=f"validation (n={len(val)})")
    ax[1].set(xlabel="log2 depth (million reads)", ylabel="density", title="Depth")
    ax[1].legend(fontsize=7)
    ax[2].scatter([lm.get(r["row"], np.nan) for r in trn], [r["ceil_pearson"] for r in trn], s=8, alpha=.5, label="training (left out)")
    ax[2].scatter([lm.get(r["row"], np.nan) for r in val], [r["ceil_pearson"] for r in val], s=22, marker="x", c="r", label="validation")
    ax[2].plot([0, 1], [0, 1], "k--", lw=.8)
    ax[2].set(xlabel="Pearson of the cross-cell mean (25 bp)", ylabel="noise ceiling (25 bp)", title="Every track sits well below its ceiling", xlim=(0, 1), ylim=(0, 1))
    ax[2].legend(fontsize=7)
    save(fig, out, "fig10_validation_vs_training.png")
    N["val_assays"] = dict(collections.Counter(r["assay"] for r in val))
    N["val_cells"] = dict(collections.Counter(r["cell"] for r in val))
    N["gap_all"] = {"train_mean": med([lm.get(r["row"]) for r in trn if r["row"] in lm]), "train_ceiling": med([r["ceil_pearson"] for r in trn if r["row"] in lm]),
                    "val_mean": med([lm.get(r["row"]) for r in val if r["row"] in lm]), "val_ceiling": med([r["ceil_pearson"] for r in val if r["row"] in lm])}

    # ---- fig11 ladder (deep dive)
    if (src / "deep.json").exists():
        D = [r for r in L("deep.json")["rows"] if "corr_all" in r]
        steps = [("mean", "mean of\nother cells"), ("knn_transfer", "5 nearest cells\n(found by other assays)"), ("knn_oracle", "5 nearest cells\n(oracle)"), ("xc", "mean + 5\ndirections"),
                 ("sa", "other assays,\nsame cell"), ("xc+sa", "both"), ("xc+sa+sam", "both + other\nassays' means"), ("all", "+ smoothed\ncopies")]
        fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
        N["ladder"] = {}
        for split, col in (("train", "#1f77b4"), ("val", "#d62728")):
            q = [r for r in D if r["in_eic"] == split]
            v = [med([r.get(f"corr_{k}") for r in q]) for k, _ in steps]
            ce = med([byrow[r["row"]]["ceil_pearson"] for r in q])
            ax[0].plot(range(len(steps)), v, "o-", c=col, label=f"{split} tracks (n={len(q)})")
            ax[0].axhline(ce, c=col, ls="--", lw=1)
            N["ladder"][split] = {k: x for (k, _), x in zip(steps, v)} | {"ceiling": ce, "n": len(q), "mse": {k: med([r.get(f"mse_{k}") for r in q]) for k, _ in steps},
                                                                           "floor_mse": med([byrow[r["row"]]["floor_mse"] for r in q]), "var_y": med([r["var_y"] for r in q]),
                                                                           "knn_overlap": med([r["knn_overlap"] for r in q]), "sa_dnase_only": med([r.get("corr_sa_dnase_only") for r in q]),
                                                                           "xc_smooth": med([r.get("corr_xc_smooth") for r in q]), "sa_smooth": med([r.get("corr_sa_smooth") for r in q]),
                                                                           "mse_top1": {k: med([r.get(f"mse_top1_{k}") for r in q]) for k in ("mean", "xc+sa", "all")},
                                                                           "mse_rest": {k: med([r.get(f"mse_rest_{k}") for r in q]) for k in ("mean", "xc+sa", "all")},
                                                                           "bias_top1": {k: med([r.get(f"bias_top1_{k}") for r in q]) for k in ("mean", "xc+sa", "all")},
                                                                           "floor_mse_top1": med([byrow[r["row"]]["floor_mse_top1"] for r in q])}
        ax[0].set_xticks(range(len(steps))); ax[0].set_xticklabels([s for _, s in steps], fontsize=6.5)
        ax[0].set(ylabel="Pearson at 25 bp on chr8 + chr21 (median over tracks)", title="Linear ladder toward the noise ceiling (dashed)", ylim=(0.3, 1))
        ax[0].legend(fontsize=7)
        da = collections.defaultdict(list)
        for r in D:
            da[r["assay"]].append(r)
        an = [a for a in BIG if a in da]
        xx = np.arange(len(an))
        N["ladder_by_assay"] = {}
        for i, (k, lab) in enumerate((("mean", "mean of other cells"), ("xc+sa", "+ directions + same-cell assays"), ("all", "+ smoothed copies"))):
            ax[1].bar(xx + (i - 1.5) * .2, [med([r[f"corr_{k}"] for r in da[a]]) for a in an], .2, label=lab)
        ax[1].bar(xx + 1.5 * .2, [med([byrow[r["row"]]["ceil_pearson"] for r in da[a]]) for a in an], .2, label="noise ceiling", color="k", alpha=.4)
        for a in an:
            N["ladder_by_assay"][a] = {k: med([r.get(f"corr_{k}") for r in da[a]]) for k, _ in steps} | {"ceiling": med([byrow[r["row"]]["ceil_pearson"] for r in da[a]]), "n": len(da[a])}
        ax[1].set_xticks(xx); ax[1].set_xticklabels(an, rotation=70, fontsize=8)
        ax[1].set(ylabel="Pearson at 25 bp", title="The same ladder by assay", ylim=(0, 1))
        ax[1].legend(fontsize=6)
        g = np.array([[r["n_sa"], r["corr_all"] / byrow[r["row"]]["ceil_pearson"], r["corr_mean"] / byrow[r["row"]]["ceil_pearson"]] for r in D])
        ax[2].scatter(g[:, 0], g[:, 2], s=10, alpha=.6, label="mean of other cells")
        ax[2].scatter(g[:, 0], g[:, 1], s=10, alpha=.6, label="full linear ladder")
        ax[2].set(xlabel="number of other assays measured in the same cell", ylabel="Pearson / noise ceiling", title="Share of the ceiling reached against the cell's panel size")
        ax[2].legend(fontsize=7)
        N["ladder_frac_by_nsa"] = {lab: {"mean": med(g[m, 2]), "all": med(g[m, 1]), "n": int(m.sum())} for lab, m in (("1-3", g[:, 0] <= 3), ("4-9", (g[:, 0] > 3) & (g[:, 0] < 10)), ("10+", g[:, 0] >= 10))}
        save(fig, out, "fig11_linear_ladder.png")
    if (src / "occ.json").exists():
        O = L("occ.json")
        ed = ["0", "0-10%", "10-25%", "25-50%", "50-75%", "75-90%", "90-100%"]
        fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
        an = [a for a in BIG if a in O["assays"]]
        bot = np.zeros(len(an))
        cmap = plt.get_cmap("viridis")
        for j, e in enumerate(ed):
            vals = np.array([O["assays"][a]["spread"][j] for a in an])
            ax[0].bar(range(len(an)), vals, bottom=bot, color=cmap(j / 6), label=f"enriched in {e} of other cells")
            bot += vals
        ax[0].set_xticks(range(len(an))); ax[0].set_xticklabels(an, rotation=70, fontsize=8)
        ax[0].set(ylabel="share of a cell's enriched 200 bp windows", title="How shared are a cell's enriched windows")
        ax[0].legend(fontsize=6)
        for a in an:
            ax[1].plot(range(7), O["assays"][a]["p_enriched"], "o-", ms=3, label=a)
        ax[1].set_xticks(range(7)); ax[1].set_xticklabels(ed, fontsize=7)
        ax[1].set(xlabel="share of the other cells enriched at the window", ylabel="P(enriched in this cell)", title="The other cells give a graded prior, not a yes/no")
        ax[1].legend(fontsize=6)
        for a, col in zip(["H3K27ac", "H3K4me3", "H3K4me1", "H3K27me3", "H3K9me3", "H3K36me3"], plt.rcParams["axes.prop_cycle"].by_key()["color"]):
            if a in O["assays"] and O["assays"][a]["gate_on"]:
                ax[2].plot(range(7), O["assays"][a]["gate_on"], "o-", ms=3, c=col, label=f"{a}, DNase-seq enriched")
                ax[2].plot(range(7), O["assays"][a]["gate_off"], "o:", ms=3, c=col, label=f"{a}, not enriched")
        ax[2].set_xticks(range(7)); ax[2].set_xticklabels(ed, fontsize=7)
        ax[2].set(xlabel="share of the other cells enriched at the window", ylabel="P(enriched in this cell)", title="The cell's own DNase-seq decides which shared sites are on")
        ax[2].legend(fontsize=6)
        save(fig, out, "fig12_enriched_window_sharing.png")
        N["occ"] = {a: {k: O["assays"][a][k] for k in ("n", "spread", "p_enriched", "unique", "gate_on", "gate_off", "n_gate", "gate_on_n", "gate_off_n")} for a in O["assays"]}
    (out / "numbers.json").write_text(json.dumps(N, indent=1, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:3]))
