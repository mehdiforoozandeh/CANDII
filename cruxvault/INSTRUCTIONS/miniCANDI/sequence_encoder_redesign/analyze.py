"""Tables of the staged DNA encoder lead (after collect.sh fetched score/*.json).

    python analyze.py

Per experiment (43 validation experiments, chr8 and chr21, model alone) and per measure:
  gain        staged run (seed 0) minus the mean of baseline seeds 0, 1 and 2
  paired      staged run minus baseline seed 0 (same start outside the encoder, same batches)
  s1-s0, s2-s0, s2-s1   between two seeds of the unchanged model
For a set of experiments: the mean gain, its SE over experiments, and the seed noise (the largest
absolute mean difference between two baseline seeds on the same set).
Rule (RESULT.md, section 5), at 25 bp: (1) correlation gain on all 43 above 2 x seed noise; (2) no
mark group loses more than 2 x its seed noise in correlation; (3) no mark group loses more than 5%
in squared error unless the loss is inside 2 x its seed noise.
Writes by_experiment.tsv, summary.tsv, verdict.tsv. One seed: a direction only.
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
MEAS = {"correlation_25bp": ("r", lambda x: x, +1),
        "log_mse_over_var_25bp": ("mse_over_var", math.log, -1),
        "correlation_1kb": ("r_1kb", lambda x: x, +1),
        "log_mse_over_var_1kb": ("mse_over_var_1kb", math.log, -1),
        "correlation_in_top5pct_observed": ("r_top5", lambda x: x, +1),
        "share_of_top5pct_observed_in_top5pct_predicted": ("top5_overlap", lambda x: x, +1),
        "correlation_of_core": ("r_core", lambda x: x, +1),
        "rank_correlation": ("spearman", lambda x: x, +1),
        "correlation_chr8": ("r_chr8", lambda x: x, +1),
        "correlation_chr21": ("r_chr21", lambda x: x, +1)}
SEEDS = ("base_s0", "base_s1", "base_s2")
SEEDP = {"s1-s0": ("base_s1", "base_s0"), "s2-s0": ("base_s2", "base_s0"),
         "s2-s1": ("base_s2", "base_s1")}
VARS = SEEDS + ("arm",)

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
        o[f"{m}:base_mean"] = mean(o[f"{m}:{s}"] for s in SEEDS)
        o[f"{m}:d:gain"] = o[f"{m}:arm"] - o[f"{m}:base_mean"]
        o[f"{m}:d:paired"] = o[f"{m}:arm"] - o[f"{m}:base_s0"]
        for p, (x, y) in SEEDP.items():
            o[f"{m}:d:{p}"] = o[f"{m}:{x}"] - o[f"{m}:{y}"]
    o["core_top1_ratio_arm_over_base_s0"] = (d["core"]["arm"]["top1pct_mean"]
                                             / d["core"]["base_s0"]["top1pct_mean"])
    o["best_slope_arm"] = v["arm"]["best_slope"]
    o["best_slope_base_s0"] = v["base_s0"]["best_slope"]
    T.append(o)
print(len(T), "experiments with all four variants")


def dump(path, rows):
    with open(HERE / path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        for o in rows:
            w.writerow({c: (f"{x:.5f}" if isinstance(x, float) else x) for c, x in o.items()})


dump("by_experiment.tsv", T)
groups = sorted({o["group"] for o in T})
rich = lambda o: o["n_train_assays_in_cell"] > 12
cuts = [("all", lambda o: True)] + [(g, lambda o, g=g: o["group"] == g) for g in groups]
cuts += [("cell types with 12 or fewer training assays", lambda o: not rich(o)),
         ("cell types with more than 12 training assays", rich),
         ("sharp active and accessibility", lambda o: o["group"] in ("sharp active", "accessibility")),
         ("broad active and repressive", lambda o: o["group"] in ("broad active", "repressive"))]

S = []
for name, f in cuts:
    s = [o for o in T if f(o)]
    if not s:
        continue
    for m, (_, _, sign) in MEAS.items():
        row = {"subset": name, "n": len(s), "measure": m,
               "baseline_mean_of_3_seeds": mean(o[f"{m}:base_mean"] for o in s),
               "staged": mean(o[f"{m}:arm"] for o in s)}
        for p in ("gain", "paired", *SEEDP):
            d = [o[f"{m}:d:{p}"] for o in s]
            row[f"{p}:mean"] = mean(d)
            row[f"{p}:se"] = stdev(d) / len(d) ** 0.5 if len(d) > 1 else float("nan")
            row[f"{p}:n_better"] = sum(sign * x > 0 for x in d)
        row["seed_noise"] = max(abs(row[f"{p}:mean"]) for p in SEEDP)
        row["gain_in_better_direction"] = sign * row["gain:mean"]
        row["gain_over_seed_noise"] = row["gain_in_better_direction"] / row["seed_noise"]
        S.append(row)
dump("summary.tsv", S)

get = lambda sub, m: next(r for r in S if r["subset"] == sub and r["measure"] == m)
r1 = get("all", "correlation_25bp")
rule1 = r1["gain_over_seed_noise"] > 2
V = [{"rule": "1 correlation gain on all 43 above 2 x seed noise", "subset": "all",
      "value": r1["gain:mean"], "seed_noise": r1["seed_noise"], "pass": rule1}]
ok2 = ok3 = True
group_gain = False
for g in groups:
    c, e = get(g, "correlation_25bp"), get(g, "log_mse_over_var_25bp")
    p2 = c["gain_over_seed_noise"] >= -2
    p3 = not (e["gain:mean"] > math.log(1.05) and e["gain:mean"] > 2 * e["seed_noise"])
    ok2 &= p2
    ok3 &= p3
    group_gain |= c["gain_over_seed_noise"] > 2
    V.append({"rule": "2 no group loses more than 2 x seed noise in correlation", "subset": g,
              "value": c["gain:mean"], "seed_noise": c["seed_noise"], "pass": p2})
    V.append({"rule": "3 no group loses more than 5% in squared error outside 2 x seed noise",
              "subset": g, "value": e["gain:mean"], "seed_noise": e["seed_noise"], "pass": p3})
verdict = ("adds value" if rule1 and ok2 and ok3 else
           "a direction in a group" if group_gain and not rule1 else
           "no value" if not rule1 else "gain on all 43, with a group loss")
V.append({"rule": "verdict: " + verdict, "subset": "", "value": float("nan"),
          "seed_noise": float("nan"), "pass": rule1 and ok2 and ok3})
dump("verdict.tsv", V)
for r in S:
    if r["measure"] in ("correlation_25bp", "log_mse_over_var_25bp", "correlation_1kb",
                        "correlation_in_top5pct_observed"):
        print(f'{r["subset"][:44]:44s} n={r["n"]:2d} {r["measure"]:32s} base {r["baseline_mean_of_3_seeds"]:+.4f} '
              f'gain {r["gain:mean"]:+.4f} (SE {r["gain:se"]:.4f}; seed noise {r["seed_noise"]:.4f}; '
              f'paired {r["paired:mean"]:+.4f})')
print("VERDICT:", verdict)
