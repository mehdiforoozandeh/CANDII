"""Yardstick V tables of the cell-type embedding probe (after collect.sh fetched score/*.json).

    python analyze.py

Per experiment (43 validation experiments, chr8 and chr21, model alone): the correlation of the
rendered track with the truth, and the log of squared error over variance. Paired differences:
  own      embedding run with each experiment's own cell-type row, minus baseline seed 0
  unknown  embedding run with the unknown row forced, minus baseline seed 0
  own_minus_unknown   the effect of the row alone, inside one set of weights
  s1-s0, s2-s0, s2-s1 between two seeds of the unchanged model (the noise reference)
Rule (DECISIONS.md, entry 1): a gain counts when the mean paired difference is above 2 SE over
experiments and above the largest absolute mean of the same statistic over the three seed pairs.
Writes v_by_experiment.tsv, v_summary.tsv and v_verdict.tsv. One seed: a direction only.
"""
import csv
import json
import math
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
av = {r["experiment"]: r for r in csv.DictReader(
    open(HERE / "../../room_diag/availability_noceil_w0.625.tsv"), delimiter="\t")}
# measure: (key in the json, transform, sign of "better")
MEAS = {"correlation": ("r", lambda x: x, +1),
        "log_mse_over_var": ("mse_over_var", math.log, -1),
        "correlation_of_core": ("r_core", lambda x: x, +1),
        "rank_correlation": ("spearman", lambda x: x, +1),
        "correlation_chr8": ("r_chr8", lambda x: x, +1),
        "correlation_chr21": ("r_chr21", lambda x: x, +1)}
HEAD = ("correlation", "log_mse_over_var")
PAIRS = {"own": ("arm_own", "base_s0"), "unknown": ("arm_unknown", "base_s0"),
         "own_minus_unknown": ("arm_own", "arm_unknown"),
         "s1-s0": ("base_s1", "base_s0"), "s2-s0": ("base_s2", "base_s0"),
         "s2-s1": ("base_s2", "base_s1")}
SEEDP = ("s1-s0", "s2-s0", "s2-s1")
VARS = ("base_s0", "base_s1", "base_s2", "arm_own", "arm_unknown")

T = []
for f in sorted((HERE / "score").glob("*.json")):
    d = json.loads(f.read_text())
    v = d["variants"]
    if not all(k in v for k in VARS):
        print("incomplete, skipped:", d["track"], sorted(v))
        continue
    a = av[d["track"]]
    o = {"track": d["track"], "assay": a["assay"], "cell": a["cell"], "group": a["group"],
         "n_train_assays_in_cell": int(a["n_train_assays_in_cell"]), "run_type": d["run_type"]}
    for m, (k, fn, _) in MEAS.items():
        for name in VARS:
            o[f"{m}:{name}"] = fn(v[name][k])
        for p, (x, y) in PAIRS.items():
            o[f"{m}:d:{p}"] = o[f"{m}:{x}"] - o[f"{m}:{y}"]
    o["core_mean_ratio_own_over_base"] = d["core"]["arm_own"]["mean"] / d["core"]["base_s0"]["mean"]
    o["core_top1_ratio_own_over_base"] = (d["core"]["arm_own"]["top1pct_mean"]
                                          / d["core"]["base_s0"]["top1pct_mean"])
    T.append(o)
print(len(T), "experiments with all five variants")


def dump(path, rows):
    with open(HERE / path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        for o in rows:
            w.writerow({c: (f"{x:.5f}" if isinstance(x, float) else x) for c, x in o.items()})


dump("v_by_experiment.tsv", T)

groups = sorted({o["group"] for o in T})
rich = lambda o: o["n_train_assays_in_cell"] > 12
cuts = [("all", lambda o: True), ("rich cell types (more than 12 training assays)", rich),
        ("other cell types (12 or fewer)", lambda o: not rich(o))]
cuts += [(g, lambda o, g=g: o["group"] == g) for g in groups]
cuts += [(g + ", rich cell types", lambda o, g=g: o["group"] == g and rich(o)) for g in groups]
cuts += [("single-end experiments", lambda o: o["run_type"] != "paired-ended"),
         ("paired-end experiments", lambda o: o["run_type"] == "paired-ended")]

S, V = [], []
for name, f in cuts:
    s = [o for o in T if f(o)]
    if not s:
        continue
    for m, (_, _, sign) in MEAS.items():
        row = {"subset": name, "n": len(s), "measure": m,
               "baseline_seed0": mean(o[f"{m}:base_s0"] for o in s),
               "arm_own": mean(o[f"{m}:arm_own"] for o in s),
               "arm_unknown": mean(o[f"{m}:arm_unknown"] for o in s)}
        for p in PAIRS:
            d = [o[f"{m}:d:{p}"] for o in s]
            row[f"{p}:mean"] = mean(d)
            row[f"{p}:se"] = stdev(d) / len(d) ** 0.5 if len(d) > 1 else float("nan")
            row[f"{p}:n_better"] = sum(sign * x > 0 for x in d)
        row["seed_noise"] = max(abs(row[f"{p}:mean"]) for p in SEEDP)
        S.append(row)
        if m in HEAD:
            for p in ("own", "unknown", "own_minus_unknown"):
                g, se = sign * row[f"{p}:mean"], row[f"{p}:se"]
                above_se = len(s) > 1 and g > 2 * se
                above_seed = g > row["seed_noise"]
                loss = len(s) > 1 and -g > 2 * se and -g > row["seed_noise"]
                V.append({"subset": name, "n": len(s), "measure": m, "pair": p,
                          "mean_diff": row[f"{p}:mean"], "se": se,
                          "seed_noise": row["seed_noise"],
                          "above_2se": above_se, "above_seed_noise": above_seed,
                          "verdict": "gain" if above_se and above_seed else
                                     "loss" if loss else "tie"})
dump("v_summary.tsv", S)
dump("v_verdict.tsv", V)
for r in V:
    if r["subset"].startswith(("all", "rich")) or r["verdict"] != "tie":
        print(f'{r["subset"][:44]:44s} n={r["n"]:2d} {r["measure"]:17s} {r["pair"]:18s} '
              f'{r["mean_diff"]:+.4f} (SE {r["se"]:.4f}; seed noise {r["seed_noise"]:.4f}) '
              f'{r["verdict"]}')
