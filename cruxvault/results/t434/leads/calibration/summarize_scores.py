"""Board measures of every head beside the unchanged head, from the per-target score files.

    python summarize_scores.py <scores dir with seed*/score_*.json> <out dir>

Aggregation as the frozen scorer (tools/onion_eval/score.py): a measure is the mean over the 9
scorable imputation assays of the assay's value; the assay's PIT deviation pools the PIT curves of
its targets; the worst stratum is taken per assay. Targets on the defective list, or with a defective input, are dropped.
Writes board_compare.tsv (per seed, seed mean, sample SD over seeds, and the paired difference
to the unchanged head with its SD), by_group.tsv (mark groups, all scored targets of the group),
by_mean_stratum.tsv (strata of the unchanged predicted mean, bins pooled over targets).
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

SCORABLE = ["H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me2", "H3K4me3", "H3K79me2",
            "H3K9ac", "H3K9me3"]                      # evalset.json: scorable.imputation
GRID = np.linspace(0, 1, 21)
MU_EDGES = [0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6]
LABELS = ["<0.05"] + [f"{a}-{b}" for a, b in zip(MU_EDGES[:-1], MU_EDGES[1:])] + [">25.6"]
MEAN_KEYS = ["crps", "crps_oracle_scaled", "scale_error", "cov50", "cov50_cal", "cov90",
             "cov90_cal", "cov98", "cov98_cal", "above_p99", "above_p99_cal", "nll",
             "mean_abs_log_ratio_to_base", "log1p_corr_to_base"]
HERE = Path(__file__).resolve()
DEFECTIVE = HERE.parents[5] / "tools" / "onion_eval" / "defective_rows.tsv"


def pit_dev(rs, arm, key):
    cs = [r["arms"][arm]["pit"][key] for r in rs if key in r["arms"][arm]["pit"]]
    tot = sum(c[1] for c in cs)
    if not tot:
        return None
    return float(np.mean(np.abs(sum(np.array(c[0]) for c in cs) / tot - GRID)))


def macro(recs, arm):
    by = {}
    for r in recs:
        by.setdefault(r["assay"], []).append(r)
    use = [a for a in SCORABLE if a in by]
    strata = sorted({k for r in recs for k in r["arms"]["base"]["pit"]} - {"__pooled__"})
    out = {"pit_deviation_pooled": np.mean([pit_dev(by[a], arm, "__pooled__") for a in use]),
           "pit_deviation_worst_stratum": np.mean(
               [max(v for v in (pit_dev(by[a], arm, s) for s in strata) if v is not None)
                for a in use])}
    for k in MEAN_KEYS:
        out[k] = np.mean([np.mean([r["arms"][arm][k] for r in by[a]]) for a in use])
    out["total_ratio_to_base"] = np.mean(
        [np.mean([r["arms"][arm]["sum_mean"] / r["arms"]["base"]["sum_mean"] for r in by[a]])
         for a in use])
    return {k: float(v) for k, v in out.items()}, len(use), sum(len(by[a]) for a in use)


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    bad = {r["measurement_id"] for r in csv.DictReader(open(DEFECTIVE), delimiter="\t")}
    # the scorer also drops a target with a defective input (checked: with this rule the
    # unchanged head's per-assay values equal the board's stored values to 4 digits)
    for r in csv.DictReader(open(HERE.parent / "tables" / "libs.tsv"), delimiter="\t"):
        if r["role"] == "val" and set(r["inputs"].split(",")) & bad:
            bad.add(r["target"])
    seeds = {}
    for d in sorted(src.glob("seed*")):
        recs = [json.loads(p.read_text()) for p in sorted(d.glob("score_*.json"))]
        seeds[d.name] = [r for r in recs if r["target"] not in bad]
        print(d.name, len(recs), "targets,", len(seeds[d.name]), "not defective")
    arms = sorted({k for rs in seeds.values() for r in rs for k in r["arms"]},
                  key=lambda k: (k != "base", k))
    sn = sorted(seeds)
    has = {arm: [s for s in sn if all(arm in r["arms"] for r in seeds[s])] for arm in arms}
    M = {}
    for s in sn:
        for arm in arms:
            if s in has[arm]:
                M[s, arm], na, nt = macro(seeds[s], arm)
        print(s, "assays", na, "targets in them", nt)
    sd = lambda v: float(np.std(v, ddof=1)) if len(v) > 1 else float("nan")  # noqa
    with open(out / "board_compare.tsv", "w") as f:
        f.write("measure\thead\t" + "\t".join(sn) + "\tseed_mean\tseed_sd\t"
                + "\t".join(f"diff_{s}" for s in sn) + "\tdiff_mean\tdiff_sd\n")
        for k in M[sn[0], "base"]:
            for arm in arms:
                v = [M[s, arm][k] for s in has[arm]]
                d = [M[s, arm][k] - M[s, "base"][k] for s in has[arm]]
                pad = lambda xs, fmt: [format(M[s, arm][k] - (M[s, "base"][k] if fmt == "+.5f"  # noqa
                                              else 0), fmt) if s in has[arm] else "NA" for s in sn]
                f.write("\t".join([k, arm] + pad(v, ".5f")
                                  + [f"{np.mean(v):.5f}", f"{sd(v):.5f}"]
                                  + pad(d, "+.5f")
                                  + [f"{np.mean(d):+.5f}", f"{sd(d):.5f}"]) + "\n")
    # mark groups: every scored target of the group (not only the 9 assays), seed mean
    groups = ["sharp_active", "broad_active", "repressive", "accessibility"]
    with open(out / "by_group.tsv", "w") as f:
        keys = ["pit_dev_per_target", "pit_dev_pooled", "cov90", "cov90_cal", "above_p99",
                "above_p99_cal", "crps", "crps_oracle_scaled", "scale_error", "total_ratio_to_base"]
        f.write("mark_group\ttargets\thead\t" + "\t".join(f"{k}\t{k}_seed_sd" for k in keys) + "\n")
        for g in groups:
            for arm in arms:
                vals = {k: [] for k in keys}
                n = 0
                for s in has[arm]:
                    rs = [r for r in seeds[s] if r["group"] == g]
                    n = len(rs)
                    if not rs:
                        continue
                    vals["pit_dev_per_target"].append(np.mean([pit_dev([r], arm, "__pooled__")
                                                               for r in rs]))
                    vals["pit_dev_pooled"].append(pit_dev(rs, arm, "__pooled__"))
                    for k in keys[2:9]:
                        vals[k].append(np.mean([r["arms"][arm][k] for r in rs]))
                    vals["total_ratio_to_base"].append(np.mean(
                        [r["arms"][arm]["sum_mean"] / r["arms"]["base"]["sum_mean"] for r in rs]))
                if n:
                    f.write("\t".join([g, str(n), arm] + [f"{np.mean(vals[k]):.5f}\t{sd(vals[k]):.5f}"
                                                         for k in keys]) + "\n")
    with open(out / "by_mean_stratum.tsv", "w") as f:
        f.write("stratum_of_unchanged_mean\thead\tseed\tbins\tobs_over_pred\tcov90\tabove_p99\t"
                "pit_dev\n")
        for si, lab in enumerate(LABELS):
            for arm in arms:
                for s in has[arm]:
                    cs = [r["arms"][arm]["by_mu"][si] for r in seeds[s]
                          if r["arms"][arm]["by_mu"][si]]
                    N = sum(c["N"] for c in cs)
                    if not N:
                        continue
                    pit = sum(np.array(c["pit"]) for c in cs) / N
                    f.write("\t".join([lab, arm, s, str(N),
                                       f"{sum(c['sum_y'] for c in cs) / sum(c['sum_mean'] for c in cs):.4f}",
                                       f"{sum(c['cov90'] for c in cs) / N:.4f}",
                                       f"{sum(c['above_p99'] for c in cs) / N:.5f}",
                                       f"{np.mean(np.abs(pit - GRID)):.5f}"]) + "\n")


if __name__ == "__main__":
    main()
