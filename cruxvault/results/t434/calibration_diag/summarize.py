#!/usr/bin/env python
"""Compact tables behind DIAGNOSIS.md, from the tables diag_bins.py and pit_shape.py wrote.

    python summarize.py [tables_dir]      -> tables_dir/summary_*.tsv  (no cluster data is read)

summary_headline.tsv      per store: the board's macro over the 9 headline assays, as predicted and
                          after one oracle rescale of the mean per target; coverage; variance ratios
summary_by_mean.tsv       per store and stratum of the predicted mean, all bins
summary_by_mark_group.tsv per store and mark group: means over targets (every target has the same
                          number of bins, so a mean of per-target rates is the pooled rate; the PIT
                          deviation columns are means of per-target values, not pooled curves)
summary_by_depth.tsv      per store and depth tertile (pooled bins)
summary_scale.tsv         the oracle mean scale per target: size, seed share, link to PIT deviation
summary_n_factor.tsv      PIT deviation at the stored n and at the best common factor on n
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

T = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent / "tables")
HEADLINE = ["H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me2", "H3K4me3", "H3K79me2",
            "H3K9ac", "H3K9me3"]
GROUP = {"DNase-seq": "accessibility", "H3K27me3": "repressive", "H3K9me3": "repressive",
         "H3K36me3": "broad_active", "H3K79me2": "broad_active", "H3K79me1": "broad_active",
         "H4K20me1": "broad_active", "H3K4me1": "broad_active"}       # every other assay: sharp_active
STORES = ["seed0", "seed1", "seed2", "ens3"]
COLS = ["pit_dev", "pit_dev_mean_rescaled", "y_over_mu", "cov50_obs", "cov50_calibrated",
        "cov90_obs", "cov90_calibrated", "cov98_obs", "cov98_calibrated", "above_p99_obs",
        "above_p99_calibrated", "above_p999_obs", "above_p999_calibrated", "below_p05_obs",
        "below_p05_calibrated", "zero_obs", "zero_exp", "pred_var_over_sq_err",
        "pred_var_over_sq_err_mean_rescaled", "pred_over_half_pair_var", "sampling_share_of_sq_err",
        "n_geo_mean"]


def seeds_row(df):
    """Append mean and sample SD over the three seeds to a frame indexed by store."""
    s = df.loc[["seed0", "seed1", "seed2"]]
    df.loc["seed_mean"] = s.mean()
    df.loc["seed_sd"] = s.std(ddof=1)
    return df


def main():
    d = pd.read_csv(T / "by_stratum.tsv", sep="\t")
    p = pd.read_csv(T / "per_target.tsv", sep="\t")
    nf = pd.read_csv(T / "n_factor_scan.tsv", sep="\t")

    a = d[(d.stratum == "all") & d.group.str.startswith("assay:")].copy()
    a["assay"] = a.group.str[6:]
    h = seeds_row(a[a.assay.isin(HEADLINE)].groupby("store")[COLS].mean())
    h.round(5).to_csv(T / "summary_headline.tsv", sep="\t")

    m = d[(d.group == "ALL_BINS")].copy()
    m["bin_share"] = m.N / m[m.stratum == "all"].N.iloc[0]
    for k in ("nll", "obs_sq_err"):
        tot = m[m.stratum == "all"].set_index("store")[k]
        m[k + "_share"] = m.N * m[k] / (m[m.stratum == "all"].N.iloc[0] * m.store.map(tot))
    m[["store", "stratum", "bin_share", "nll_share", "obs_sq_err_share", "mean_y"] + COLS].round(
        5).to_csv(T / "summary_by_mean.tsv", sep="\t", index=False)

    p["mark_group"] = p.assay.map(GROUP).fillna("sharp_active")
    pc = [c for c in COLS if c in p.columns] + ["best_log2_n_factor", "pit_dev_at_best_factor"]
    g = p.groupby(["store", "mark_group"])[pc].mean()
    g.insert(0, "n_targets", p.groupby(["store", "mark_group"]).size())
    g["abs_log2_oracle_mean_scale"] = p.assign(v=np.abs(np.log2(p.oracle_mean_scale))).groupby(
        ["store", "mark_group"]).v.mean()
    g.round(5).to_csv(T / "summary_by_mark_group.tsv", sep="\t")

    dd = d[(d.stratum == "all") & d.group.str.startswith("depth:")]
    dd[["store", "group", "n_targets"] + COLS].round(5).to_csv(T / "summary_by_depth.tsv", sep="\t",
                                                               index=False)

    c = np.log2(p.pivot(index="target", columns="store", values="oracle_mean_scale"))
    s3 = c[["seed0", "seed1", "seed2"]]
    rows = []
    for st in STORES:
        q = p[p.store == st]
        rows.append([st, float(c[st].abs().mean()), float(c[st].std(ddof=1)),
                     float(np.corrcoef(np.abs(np.log2(q.oracle_mean_scale)), q.pit_dev)[0, 1]),
                     float(q.pit_dev.mean()), float(q.pit_dev_mean_rescaled.mean()),
                     float(q.pit_dev_at_factor_1_subsample.mean()),
                     float(q.pit_dev_at_best_factor.mean()), float(q.best_log2_n_factor.median()),
                     float((q.best_log2_n_factor < 0).mean()),
                     float((q.best_log2_n_factor > 0).mean())])
    sc = pd.DataFrame(rows, columns=[
        "store", "mean_abs_log2_scale", "sd_log2_scale_over_targets", "corr_abs_log2_scale_pit_dev",
        "mean_target_pit_dev", "mean_target_pit_dev_mean_rescaled",
        "mean_target_pit_dev_subsample", "mean_target_pit_dev_best_n_factor",
        "median_best_log2_n_factor", "share_targets_want_smaller_n", "share_targets_want_larger_n"])
    within = float(s3.var(axis=1, ddof=1).mean())          # seed variance of one target's log2 scale
    between = float(s3.mean(axis=1).var(ddof=1))           # variance over targets of the seed mean
    sc["seed_var_log2_scale"] = within
    sc["target_var_log2_scale_of_seed_mean"] = between
    sc["seed_share_of_single_seed_var"] = within / (within + max(between - within / 3.0, 0.0))
    sc.round(5).to_csv(T / "summary_scale.tsv", sep="\t", index=False)

    dc = [x for x in nf.columns if x.startswith("pit_dev@")]
    nf["pit_dev_at_stored_n"] = nf["pit_dev@n*2^0"]
    nf["pit_dev_at_best_factor"] = nf[dc].min(axis=1)
    k = nf[nf.group.isin(["ALL_BINS", "class:broad_histone", "class:narrow_histone",
                          "class:accessibility_dnase"])]
    k[["store", "group", "stratum", "N_subsample", "best_log2_n_factor", "pit_dev_at_stored_n",
       "pit_dev_at_best_factor"]].round(5).to_csv(T / "summary_n_factor.tsv", sep="\t", index=False)
    for f in sorted(T.glob("summary_*.tsv")):
        print(f.name, f.stat().st_size)


if __name__ == "__main__":
    main()
