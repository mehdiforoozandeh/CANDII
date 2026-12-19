"""Tables of the cross-cell statistics lead (after collect.sh fetched score/*.json).

    python analyze.py [score dir]

Implements the two rules of RESULT.md exactly as written there before any score:
  primary.tsv / verdict.tsv   model alone, recorded processing: each variant against the three
                              baseline seeds (seed noise = SD, n - 1 form, of the per-seed means)
  ridge.tsv / ridge_verdict.tsv   tag-capped rendering: variant alone against baseline with blend,
                              and variant with blend against variant alone (SE over experiments)
  by_experiment.tsv           every per-experiment value
Mark groups come from ../../room_diag/availability_noceil_w0.625.tsv. One seed per variant: a
direction, not a measured gain.
"""
import csv
import json
import math
import sys
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
SCORE = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "score"
av = {r["experiment"]: r for r in csv.DictReader(
    open(HERE / "../../room_diag/availability_noceil_w0.625.tsv"), delimiter="\t")}
SEEDS = ("base_s0", "base_s1", "base_s2")
ARMS = {"arm_meanstd": "mean + standard deviation", "arm_medianiqr": "median + interquartile range"}
# measure: (json key, sign of "better", is a squared error)
MEAS = {"correlation_25bp": ("r", +1, False), "correlation_1kb": ("r_1kb", +1, False),
        "squared_error_25bp": ("mse_over_var", -1, True),
        "squared_error_1kb": ("mse_over_var_1kb", -1, True)}
FORMS = ("plain", "meanmatched")


def se(d):
    return stdev(d) / len(d) ** 0.5 if len(d) > 1 else float("nan")


def dump(path, rows):
    if not rows:
        return
    cols = list(rows[0])
    with open(HERE / path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for o in rows:
            w.writerow({c: (f"{x:.5f}" if isinstance(x, float) else x) for c, x in o.items()})


E, missing_ridge = [], []
for f in sorted(SCORE.glob("*.json")):
    d = json.loads(f.read_text())
    arms = [a for a in ARMS if a in d["variants"]]
    if not all(s in d["variants"] for s in SEEDS):
        print("incomplete, skipped:", d["track"])
        continue
    a = av[d["track"]]
    o = {"experiment": d["track"], "assay": a["assay"], "group": a["group"],
         "run_type": d["run_type"], "ridge_source": d.get("ridge_source", ""), "_d": d,
         "_arms": arms}
    if d.get("ridge_source") == "missing":
        missing_ridge.append(d["track"])
    E.append(o)
ARMS_IN = [a for a in ARMS if E and all(a in o["_arms"] for o in E)]
print(len(E), "experiments; variants present in all:", ARMS_IN, "; no ridge:", missing_ridge)

groups = sorted({o["group"] for o in E})
cuts = [("all", lambda o: True)] + [(g, lambda o, g=g: o["group"] == g) for g in groups]


def val(o, name, m, where="variants", form=None):
    k, _, sq = MEAS[m]
    x = o["_d"][where][name] if form is None else o["_d"][where][name][form]
    return math.log(x[k]) if sq else x[k]


# ------------------------------------------------------------ rule 1: model alone
P, V = [], []
flags = {a: {"gain": None, "group_corr_loss": [], "group_mse_loss": [], "harm": False} for a in ARMS_IN}
for sub, f in cuts:
    s = [o for o in E if f(o)]
    if not s:
        continue
    for m, (_, sign, sq) in MEAS.items():
        per_seed = [mean(val(o, k, m) for o in s) for k in SEEDS]
        base = mean(per_seed)
        noise = stdev(per_seed)
        for a in ARMS_IN:
            arm = mean(val(o, a, m) for o in s)
            paired = [val(o, a, m) - val(o, "base_s0", m) for o in s]
            row = {"subset": sub, "n": len(s), "measure": m, "variant": ARMS[a],
                   "baseline_seed0": per_seed[0], "baseline_seed1": per_seed[1],
                   "baseline_seed2": per_seed[2], "baseline_mean": base, "seed_noise": noise,
                   "variant_value": arm, "difference": arm - base,
                   "difference_over_seed_noise": (arm - base) / noise if noise > 0 else float("nan"),
                   "paired_to_seed0_mean": mean(paired), "paired_to_seed0_se": se(paired),
                   "n_better_than_seed0": sum(sign * x > 0 for x in paired)}
            if sq:      # values are logs: geometric mean ratio to the mean squared error of the seeds
                k = MEAS[m][0]
                ratio = [math.log(o["_d"]["variants"][a][k]
                                  / mean(o["_d"]["variants"][z][k] for z in SEEDS)) for o in s]
                row["squared_error_change_percent"] = 100.0 * (math.exp(mean(ratio)) - 1.0)
            else:
                row["squared_error_change_percent"] = float("nan")
            P.append(row)
            fl = flags[a]
            if not sq and row["difference"] < -2 * noise and sub != "all":
                fl["group_corr_loss"].append(f"{sub} ({m})")
            if sq and row["squared_error_change_percent"] > 5 and sub != "all":
                fl["group_mse_loss"].append(f"{sub} ({m})")
            if sub == "all" and m == "correlation_25bp":
                fl["gain"] = row["difference"] > 2 * noise
                fl["harm"] |= row["difference"] < -2 * noise
            if sub == "all" and m == "squared_error_25bp":
                fl["harm"] |= row["squared_error_change_percent"] > 5
for a, fl in flags.items():
    adds = bool(fl["gain"]) and not fl["group_corr_loss"] and not fl["group_mse_loss"]
    V.append({"variant": ARMS[a], "condition_1_gain_above_2_seed_noise": bool(fl["gain"]),
              "condition_2_groups_losing_correlation": "; ".join(fl["group_corr_loss"]) or "none",
              "condition_3_groups_squared_error_up_5_percent": "; ".join(fl["group_mse_loss"]) or "none",
              "verdict": "adds value" if adds else "harms" if fl["harm"] else "no measured value"})
dump("primary.tsv", P)
dump("verdict.tsv", V)

# ------------------------------------------------------------ rule 2: the ridge blend
R, RV = [], []
EB = [o for o in E if o["_d"].get("ridge_source") != "missing" and "blend" in o["_d"]
      and all("plain" in o["_d"]["blend"].get(k, {}) for k in list(SEEDS) + ARMS_IN)]
ok = {a: True for a in ARMS_IN}
for sub, f in cuts:
    s = [o for o in EB if f(o)]
    if not s:
        continue
    for m, (_, sign, sq) in MEAS.items():
        for form in FORMS:
            ref = [mean(val(o, k, m, "blend", form) for k in SEEDS)
                   - mean(val(o, k, m, "blend", "model") for k in SEEDS) for o in s]
            R.append({"subset": sub, "n": len(s), "measure": m, "blend_form": form,
                      "variant": "unchanged model (three seeds)",
                      "comparison": "baseline with blend minus baseline alone",
                      "mean": mean(ref), "se": se(ref), "inside_2se": abs(mean(ref)) <= 2 * se(ref),
                      "value_a": mean(mean(val(o, k, m, "blend", form) for k in SEEDS) for o in s),
                      "value_b": mean(mean(val(o, k, m, "blend", "model") for k in SEEDS) for o in s)})
            for a in ARMS_IN:
                d1 = [val(o, a, m, "blend", "model")
                      - mean(val(o, k, m, "blend", form) for k in SEEDS) for o in s]
                d2 = [val(o, a, m, "blend", form) - val(o, a, m, "blend", "model") for o in s]
                for name, d, va, vb in (
                        ("variant alone minus baseline with blend", d1,
                         mean(val(o, a, m, "blend", "model") for o in s),
                         mean(mean(val(o, k, m, "blend", form) for k in SEEDS) for o in s)),
                        ("variant with blend minus variant alone", d2,
                         mean(val(o, a, m, "blend", form) for o in s),
                         mean(val(o, a, m, "blend", "model") for o in s))):
                    R.append({"subset": sub, "n": len(s), "measure": m, "blend_form": form,
                              "variant": ARMS[a], "comparison": name, "mean": mean(d), "se": se(d),
                              "inside_2se": abs(mean(d)) <= 2 * se(d), "value_a": va, "value_b": vb})
                if sub == "all" and m in ("correlation_25bp", "squared_error_25bp"):
                    not_worse = sign * mean(d1) >= -2 * se(d1)
                    blend_inside = abs(mean(d2)) <= 2 * se(d2)
                    ok[a] &= not_worse and blend_inside
                    RV.append({"variant": ARMS[a], "measure": m, "blend_form": form,
                               "variant_alone_minus_baseline_with_blend": mean(d1), "se_1": se(d1),
                               "not_worse_by_more_than_2se": not_worse,
                               "variant_with_blend_minus_variant_alone": mean(d2), "se_2": se(d2),
                               "blend_gain_inside_2se": blend_inside})
for r in RV:
    r["verdict"] = "the ridge can be removed" if ok[r["variant_key"] if "variant_key" in r else
                                                  [a for a in ARMS if ARMS[a] == r["variant"]][0]] \
        else "the ridge stays"
dump("ridge.tsv", R)
dump("ridge_verdict.tsv", RV)

B = []
for o in E:
    row = {k: v for k, v in o.items() if not k.startswith("_")}
    for name in list(SEEDS) + ARMS_IN:
        for m in MEAS:
            k = MEAS[m][0]
            row[f"{m}:{name}"] = o["_d"]["variants"][name][k]
            for form in ("model",) + FORMS:
                x = o["_d"].get("blend", {}).get(name, {}).get(form)
                row[f"capped:{form}:{m}:{name}"] = x[k] if x else float("nan")
        row[f"correlation_of_core:{name}"] = o["_d"]["variants"][name]["r_core"]
    B.append(row)
dump("by_experiment.tsv", B)
# ------------------------------------------------------------ height shift check
from statistics import median
H = []
for sub, f in cuts:
    s = [o for o in E if f(o)]
    for name in list(SEEDS) + ARMS_IN:
        v = [o["_d"]["variants"][name] for o in s]
        c = [o["_d"]["core"][name] for o in s]
        H.append({"subset": sub, "n": len(s), "model": ARMS.get(name, name),
                  "median_best_slope": median(x["best_slope"] for x in v),
                  "mean_correlation_of_unrendered_core": mean(x["r_core"] for x in v),
                  "mean_correlation_25bp": mean(x["r"] for x in v),
                  "median_squared_error_over_variance": median(x["mse_over_var"] for x in v),
                  "median_rendered_mean_over_measured_mean": median(x["mean_x"] / x["mean_y"] for x in v),
                  "median_core_top1pct_mean": median(x["top1pct_mean"] for x in c)})
dump("height.tsv", H)
for r in V:
    print(r)
for r in RV:
    print(r)
