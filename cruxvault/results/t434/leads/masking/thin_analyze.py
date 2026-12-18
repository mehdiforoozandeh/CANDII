"""Tables of the input-thinning check from the per-target rows of thin.py.

    python thin_analyze.py thin_s0/ [more folders, one per checkpoint]

Reads <folder>/<track>_s<seed>.tsv and targets_rich.tsv (mark group). Writes, beside this script:
  thin_rows.tsv       every row of every target (the raw table)
  thin_by_target.tsv  per target and level: the mean and SD over the random subsets, and the
                      difference from "all visible"
  thin_curve.tsv      per mark group and level: the mean over targets, the SE over targets of the
                      paired difference from "all visible", the mean SD over subsets, and the
                      number of targets that are better than "all visible"
Measures: nll_per_bin (lower is better), pearson_25bp, pearson_800bp, pearson_log_800bp (higher).
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
LEVELS = ("none", "core", "25pct", "50pct", "75pct", "all")
MEAS = ("nll_per_bin", "pearson_25bp", "pearson_800bp", "pearson_log_800bp")
group = {r["track"]: r["group"] for r in csv.DictReader(open(HERE / "targets_rich.tsv"), delimiter="\t")}

rows = []
for d in sys.argv[1:]:
    for f in sorted(Path(d).glob("*_s*.tsv")):
        rows += list(csv.DictReader(open(f), delimiter="\t"))
rows.sort(key=lambda r: (r["seed"], r["track"], LEVELS.index(r["level"]), int(r["subset"])))
with open(HERE / "thin_rows.tsv", "w", newline="") as fh:
    cols = [c for c in rows[0] if c != "visible"]
    w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

# (seed, track) -> level -> measure -> list over subsets
T = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
meta = {}
for r in rows:
    k = (r["seed"], r["track"])
    meta[k] = r
    for m in MEAS:
        T[k][r["level"]][m].append(float(r[m]))

by_t = []
for k in sorted(T):
    for lev in LEVELS:
        if lev not in T[k]:
            continue
        o = {"seed": k[0], "track": k[1], "assay": meta[k]["assay"], "cell": meta[k]["cell"],
             "group": group[k[1]], "n_input_assays": meta[k]["n_input_assays"], "level": lev,
             "n_subsets": len(T[k][lev][MEAS[0]])}
        for m in MEAS:
            v = T[k][lev][m]
            o[m] = mean(v)
            o[m + "_sd_subsets"] = stdev(v) if len(v) > 1 else float("nan")
            o[m + "_minus_all"] = mean(v) - T[k]["all"][m][0]
        by_t.append(o)
with open(HERE / "thin_by_target.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(by_t[0]), delimiter="\t")
    w.writeheader()
    for o in by_t:
        w.writerow({c: (f"{v:.5f}" if isinstance(v, float) else v) for c, v in o.items()})

out = []
seeds = sorted({o["seed"] for o in by_t})
for seed in seeds:
    for g in sorted(set(group.values())) + ["all groups"]:
        sel = [o for o in by_t if o["seed"] == seed and (g == "all groups" or o["group"] == g)]
        for lev in LEVELS:
            s = [o for o in sel if o["level"] == lev]
            if not s:
                continue
            o = {"seed": seed, "group": g, "level": lev, "n_targets": len(s)}
            for m in MEAS:
                d = [x[m + "_minus_all"] for x in s]
                sd = [x[m + "_sd_subsets"] for x in s if x[m + "_sd_subsets"] == x[m + "_sd_subsets"]]
                better = sum((x < 0) if m == "nll_per_bin" else (x > 0) for x in d)
                o[m] = mean(x[m] for x in s)
                o[m + "_minus_all"] = mean(d)
                o[m + "_minus_all_se_targets"] = stdev(d) / len(d) ** 0.5 if len(d) > 1 else float("nan")
                o[m + "_sd_subsets"] = mean(sd) if sd else float("nan")
                o[m + "_n_better_than_all"] = better
            out.append(o)
with open(HERE / "thin_curve.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(out[0]), delimiter="\t")
    w.writeheader()
    for o in out:
        w.writerow({c: (f"{v:.5f}" if isinstance(v, float) else v) for c, v in o.items()})
for o in out:
    print(o["seed"], f'{o["group"]:28s}', f'{o["level"]:6s}', o["n_targets"],
          *(f'{m.split("_", 1)[0][:4]}{m[-6:]} {o[m]:.4f} ({o[m + "_minus_all"]:+.4f} se {o[m + "_minus_all_se_targets"]:.4f}, '
            f'sd_sub {o[m + "_sd_subsets"]:.4f}, better {o[m + "_n_better_than_all"]})' for m in MEAS))
