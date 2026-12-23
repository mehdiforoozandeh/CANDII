"""Height-shift diagnosis: tables from the per-track files of fam.py.
usage: analyze.py <dir of fam/*.json> <out dir>"""
import glob, json, math, statistics as st, sys
from collections import defaultdict
SRC, OUT = sys.argv[1], sys.argv[2]
rows = [json.load(open(f)) for f in sorted(glob.glob(SRC + "/*.json"))]
ORDER = ["base_s0", "base_s1", "base_s2", "xs_ms", "xs_mi", "embed", "dna", "coarsefx", "big", "hpo_s0", "hpo_s1", "hpo_s2"]
GROUPS = {"sharp active": {"H3K4me3", "H3K4me2", "H3K27ac", "H3K9ac"},
          "broad active": {"H3K4me1", "H3K36me3", "H3K79me2", "H3K79me1", "H4K20me1"},
          "repressive": {"H3K27me3", "H3K9me3"}, "accessibility": {"DNase-seq"}}
def group(a):
    for g, s in GROUPS.items():
        if a in s:
            return g
    return "other acetylation and H2A.Z"
for CH in ("chr21", "chr8"):
    per = defaultdict(dict)       # run -> track -> stats
    for r in rows:
        for x in r["runs"]:
            if x["chrom"] == CH:
                per[x["run"]][r["track"]] = dict(x, assay=r["assay"])
    runs = [k for k in ORDER if k in per]
    if "base_s0" not in per:
        continue
    lines = ["run\tn_experiments\tcore_top1_over_seed0_median\tshare_of_experiments_above_seed0\tcore_mean_over_seed0_median\tsize_at_top_over_seed0_median\tr_core_mean\tr_logcore_mean\tr_rendered_mean\tbest_slope_median\tlog_mse_over_var_mean\trendered_top1_over_observed_top1_median\trendered_at_observed_peaks_over_observed_median"]
    for k in runs:
        tr = [t for t in per[k] if t in per["base_s0"]]
        g = lambda f: [per[k][t][f] for t in tr]
        ratio = lambda f: [per[k][t][f] / per["base_s0"][t][f] for t in tr]
        lines.append("\t".join([k, str(len(tr)), f"{st.median(ratio('core_top1')):.3f}",
            f"{st.mean(x > 1 for x in ratio('core_top1')):.2f}", f"{st.median(ratio('core_mean')):.3f}",
            f"{st.median(ratio('size_at_core_top1')):.3f}", f"{st.mean(g('r_core')):.4f}", f"{st.mean(g('r_logcore')):.4f}",
            f"{st.mean(g('r')):.4f}", f"{st.median(g('best_slope')):.3f}", f"{st.mean(math.log(x) for x in g('mse_over_var')):.3f}",
            f"{st.median(per[k][t]['x_top1'] / per[k][t]['y_top1'] for t in tr):.3f}",
            f"{st.median(per[k][t]['x_at_obs_top1'] / per[k][t]['y_at_obs_top1'] for t in tr):.3f}"]))
    open(f"{OUT}/runs_{CH}.tsv", "w").write("\n".join(lines) + "\n")
    # by mark group: core top 1% over seed 0, and r_core difference to seed 0
    lines = ["group\tn\trun\tcore_top1_over_seed0_median\tr_core_minus_seed0_mean\tr_rendered_minus_seed0_mean\tlog_mse_ratio_to_seed0_mean"]
    for gname in list(GROUPS) + ["other acetylation and H2A.Z"]:
        for k in runs[1:]:
            tr = [t for t in per[k] if t in per["base_s0"] and group(per[k][t]["assay"]) == gname]
            if not tr:
                continue
            lines.append("\t".join([gname, str(len(tr)), k,
                f"{st.median(per[k][t]['core_top1'] / per['base_s0'][t]['core_top1'] for t in tr):.3f}",
                f"{st.mean(per[k][t]['r_core'] - per['base_s0'][t]['r_core'] for t in tr):+.4f}",
                f"{st.mean(per[k][t]['r'] - per['base_s0'][t]['r'] for t in tr):+.4f}",
                f"{st.mean(math.log(per[k][t]['mse_over_var'] / per['base_s0'][t]['mse_over_var']) for t in tr):+.3f}"]))
    open(f"{OUT}/groups_{CH}.tsv", "w").write("\n".join(lines) + "\n")
    # pairwise matrices: median over experiments
    pr = defaultdict(list)
    for r in rows:
        for p in r["pairs"]:
            if p["chrom"] == CH:
                pr[(p["a"], p["b"])].append(p)
    lines = ["run_a\trun_b\tn_experiments\tr_log_median\trms_log_diff_median\tlog_top_ratio_b_over_a_median\tshare_b_taller\tlog_top_ratio_sd_over_experiments"]
    for (a, b), v in sorted(pr.items(), key=lambda kv: (ORDER.index(kv[0][0]), ORDER.index(kv[0][1]))):
        lt = [p["log_top_ratio_b_over_a"] for p in v]
        lines.append("\t".join([a, b, str(len(v)), f"{st.median(p['r_log'] for p in v):.4f}",
            f"{st.median(p['rms_log_diff'] for p in v):.4f}", f"{st.median(lt):+.3f}",
            f"{st.mean(x > 0 for x in lt):.2f}", f"{st.pstdev(lt):.3f}"]))
    open(f"{OUT}/pairs_{CH}.tsv", "w").write("\n".join(lines) + "\n")
# long per-experiment table, chr21
lines = ["track\tassay\trun\tcore_top1\tcore_mean\tsize_at_core_top1\tr_core\tr\tbest_slope\tmse_over_var"]
for r in rows:
    for x in r["runs"]:
        if x["chrom"] == "chr21":
            lines.append("\t".join([r["track"], r["assay"], x["run"]] + [f"{x[f]:.5g}" for f in ("core_top1", "core_mean", "size_at_core_top1", "r_core", "r", "best_slope", "mse_over_var")]))
open(f"{OUT}/per_experiment_chr21.tsv", "w").write("\n".join(lines) + "\n")
print("experiments", len(rows))
