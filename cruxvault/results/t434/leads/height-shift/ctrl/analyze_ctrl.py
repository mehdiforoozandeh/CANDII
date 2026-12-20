"""Control retrain: the reading of the fixed rule from the per-track files of fam_ctrl.py.
usage: analyze_ctrl.py <dir of fam/*.json> <out dir>

The height of a run is the mean of the top 1 per cent of its core values. The statistic of the
rule is the median over experiments of the height of the control divided by the height of stored
baseline seed 0, and the share of experiments in which the control is taller. The rule was fixed
before the run and is not changed here:
  1.16 or lower, and not taller in every experiment -> the shift belongs to the arms tested.
  1.25 or higher                                    -> the height varies between training runs.
  between the two                                   -> not decided.
"""
import glob
import json
import math
import statistics as st
import sys
from collections import defaultdict

SRC, OUT = sys.argv[1], sys.argv[2]
rows = [json.load(open(f)) for f in sorted(glob.glob(SRC + "/*.json"))]
ORDER = ["base_s0", "base_s1", "base_s2", "ctrl"]
GROUPS = {"sharp active": {"H3K4me3", "H3K4me2", "H3K27ac", "H3K9ac"},
          "broad active": {"H3K4me1", "H3K36me3", "H3K79me2", "H3K79me1", "H4K20me1"},
          "repressive": {"H3K27me3", "H3K9me3"}, "accessibility": {"DNase-seq"}}


def group(a):
    for g, s in GROUPS.items():
        if a in s:
            return g
    return "other acetylation and H2A.Z"


verdicts = {}
for CH in ("chr21", "chr8"):
    per = defaultdict(dict)
    for r in rows:
        for x in r["runs"]:
            if x["chrom"] == CH:
                per[x["run"]][r["track"]] = dict(x, assay=r["assay"])
    runs = [k for k in ORDER if k in per]
    if "base_s0" not in per:
        continue
    head = ("run\tn_experiments\tcore_top1_over_seed0_median\tshare_of_experiments_above_seed0\t"
            "core_mean_over_seed0_median\tr_core_mean\tr_logcore_mean\tr_rendered_mean\t"
            "best_slope_median\tlog_mse_over_var_mean")
    lines = [head]
    for k in runs:
        tr = [t for t in per[k] if t in per["base_s0"]]
        g = lambda f: [per[k][t][f] for t in tr]
        ratio = lambda f: [per[k][t][f] / per["base_s0"][t][f] for t in tr]
        h = st.median(ratio("core_top1"))
        sh = st.mean(x > 1 for x in ratio("core_top1"))
        if k == "ctrl":
            verdicts[CH] = (len(tr), h, sh)
        lines.append("\t".join([
            k, str(len(tr)), f"{h:.3f}", f"{sh:.2f}",
            f"{st.median(ratio('core_mean')):.3f}", f"{st.mean(g('r_core')):.4f}",
            f"{st.mean(g('r_logcore')):.4f}", f"{st.mean(g('r')):.4f}",
            f"{st.median(g('best_slope')):.3f}",
            f"{st.mean(math.log(x) for x in g('mse_over_var')):.3f}"]))
    open(f"{OUT}/ctrl_runs_{CH}.tsv", "w").write("\n".join(lines) + "\n")

    lines = ["group\tn\trun\tcore_top1_over_seed0_median\tr_core_minus_seed0_mean\t"
             "r_rendered_minus_seed0_mean\tlog_mse_ratio_to_seed0_mean"]
    for gname in list(GROUPS) + ["other acetylation and H2A.Z"]:
        for k in runs[1:]:
            tr = [t for t in per[k] if t in per["base_s0"] and group(per[k][t]["assay"]) == gname]
            if not tr:
                continue
            lines.append("\t".join([
                gname, str(len(tr)), k,
                f"{st.median(per[k][t]['core_top1'] / per['base_s0'][t]['core_top1'] for t in tr):.3f}",
                f"{st.mean(per[k][t]['r_core'] - per['base_s0'][t]['r_core'] for t in tr):+.4f}",
                f"{st.mean(per[k][t]['r'] - per['base_s0'][t]['r'] for t in tr):+.4f}",
                f"{st.mean(math.log(per[k][t]['mse_over_var'] / per['base_s0'][t]['mse_over_var']) for t in tr):+.3f}"]))
    open(f"{OUT}/ctrl_groups_{CH}.tsv", "w").write("\n".join(lines) + "\n")

lines = ["track\tassay\trun\tchrom\tcore_top1\tcore_mean\tr_core\tr\tbest_slope\tmse_over_var"]
for r in rows:
    for x in r["runs"]:
        lines.append("\t".join([r["track"], r["assay"], x["run"], x["chrom"]]
                               + [f"{x[f]:.5g}" for f in ("core_top1", "core_mean", "r_core",
                                                          "r", "best_slope", "mse_over_var")]))
open(f"{OUT}/ctrl_per_experiment.tsv", "w").write("\n".join(lines) + "\n")

out = ["chrom\tn_experiments\tcontrol_height_over_seed0_median\tshare_taller\treading"]
for CH, (n, h, sh) in verdicts.items():
    if h <= 1.16 and sh < 1.0:
        v = "shift belongs to the arms tested"
    elif h >= 1.25:
        v = "height varies between training runs"
    else:
        v = "not decided"
    out.append(f"{CH}\t{n}\t{h:.3f}\t{sh:.2f}\t{v}")
open(f"{OUT}/ctrl_reading.tsv", "w").write("\n".join(out) + "\n")
print("\n".join(out))
print("experiments", len(rows))
