"""Step 2 table: the leave-one mask run beside the unchanged model, paired by target and window.

    python step2_analyze.py            (after step2_collect.sh fetched the per-target rows)

Both models predict each of the 43 validation targets with every other assay of the cell visible,
on the same 900 windows of chr1, chr8 and chr21 (thin.py, level "all"). Baseline rows: thin_s0/
(the 21 targets in cell types with more than 12 training assays) and wscore_base/ (the other 22).
Arm rows: wscore_arm/. Writes step2_by_target.tsv and step2_summary.tsv. The difference is arm
minus baseline; the SE is over targets (paired). One seed: a direction, not a measured gain.
"""
import csv
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
MEAS = ("nll_per_bin", "pearson_25bp", "pearson_800bp", "pearson_log_800bp")
av = {r["experiment"]: r for r in csv.DictReader(
    open(HERE / "../../room_diag/availability_noceil_w0.625.tsv"), delimiter="\t")}


def rows(*dirs):
    o = {}
    for d in dirs:
        for f in sorted((HERE / d).glob("*_s0.tsv")):
            for r in csv.DictReader(open(f), delimiter="\t"):
                if r["level"] == "all":
                    o[r["track"]] = r
    return o


base, arm = rows("thin_s0", "wscore_base"), rows("wscore_arm")
both = sorted(set(base) & set(arm))
print(f"baseline {len(base)} targets, arm {len(arm)}, both {len(both)}")


def size_bin(n):
    return "4 or fewer" if n <= 4 else "5 to 8" if n <= 8 else "9 to 12" if n <= 12 else "more than 12"


T = []
for t in both:
    a = av[t]
    o = {"track": t, "assay": a["assay"], "cell": a["cell"], "group": a["group"],
         "n_train_assays_in_cell": int(a["n_train_assays_in_cell"]),
         "size_bin": size_bin(int(a["n_train_assays_in_cell"]))}
    for m in MEAS:
        o[m + "_base"], o[m + "_arm"] = float(base[t][m]), float(arm[t][m])
        o[m + "_diff"] = o[m + "_arm"] - o[m + "_base"]
    T.append(o)
with open(HERE / "step2_by_target.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(T[0]), delimiter="\t")
    w.writeheader()
    for o in T:
        w.writerow({c: (f"{v:.5f}" if isinstance(v, float) else v) for c, v in o.items()})

S = []
cuts = [("all", lambda o: True)]
cuts += [("cell types with " + b + " training assays", lambda o, b=b: o["size_bin"] == b)
         for b in ("4 or fewer", "5 to 8", "9 to 12", "more than 12")]
cuts += [(g, lambda o, g=g: o["group"] == g) for g in sorted({o["group"] for o in T})]
cuts += [(g + ", more than 12", lambda o, g=g: o["group"] == g and o["size_bin"] == "more than 12")
         for g in sorted({o["group"] for o in T})]
for name, f in cuts:
    s = [o for o in T if f(o)]
    if not s:
        continue
    o = {"subset": name, "n_targets": len(s)}
    for m in MEAS:
        d = [x[m + "_diff"] for x in s]
        o[m + "_base"] = mean(x[m + "_base"] for x in s)
        o[m + "_arm"] = mean(x[m + "_arm"] for x in s)
        o[m + "_diff"] = mean(d)
        o[m + "_diff_se"] = stdev(d) / len(d) ** 0.5 if len(d) > 1 else float("nan")
        o[m + "_n_arm_better"] = sum((x < 0) if m == "nll_per_bin" else (x > 0) for x in d)
    S.append(o)
with open(HERE / "step2_summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(S[0]), delimiter="\t")
    w.writeheader()
    for o in S:
        w.writerow({c: (f"{v:.5f}" if isinstance(v, float) else v) for c, v in o.items()})
for o in S:
    print(f'{o["subset"]:52s} n={o["n_targets"]:2d}',
          *(f'{m[:12]} {o[m + "_base"]:.4f}->{o[m + "_arm"]:.4f} ({o[m + "_diff"]:+.4f} se '
            f'{o[m + "_diff_se"]:.4f}, better {o[m + "_n_arm_better"]})' for m in MEAS))
