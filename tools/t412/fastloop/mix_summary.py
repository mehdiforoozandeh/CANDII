"""t412 C25 (D38): arm x metric table of the exploratory chr21 training test, from score.json files.

    python3 tools/t412/fastloop/mix_summary.py <runs root> --baseline original_aug \
        --bar v3_anchored_labelonly__real_aug_syn_f0.1 --arms <arm> [<arm> ...] > table.md

Standard library only. <runs root>/<arm>/seed<k>/score.json is fast_score.py's output with the
headline terms under "headline" (run.py). Per arm and metric: mean, sample SD and range over seeds.
Per synthetic arm and metric, the difference of means against the baseline and against the bar,
with its seed standard error SE = sqrt(sd_a^2 / n_a + sd_b^2 / n_b). Call (fixed before any result):
"up" if diff > 2 SE, "down" if diff < -2 SE, else "flat". Verdict over the synthetic arms against
the baseline, on the three headline terms: helps (some up, none down), hurts (some down, none up),
mixed (both), no effect (all flat).
"""
import argparse
import glob
import json
import math
import os
import statistics as st

HEADLINE = ("imputation", "correction", "calibration")
METRICS = HEADLINE + ("composite_v3", "val_r_F", "holdout_r_F")


def load(root, arm):
    out = {}
    for f in sorted(glob.glob(os.path.join(root, arm, "seed*", "score.json"))):
        sc = json.load(open(f))
        hl = sc.get("headline") or {}
        row = {k: hl.get(k) for k in HEADLINE + ("composite_v3",)}
        row["val_r_F"] = sc["sets"]["val"]["summary"]["median_r_mu_obs_F"][0]
        row["holdout_r_F"] = sc["sets"]["holdout"]["summary"]["median_r_mu_obs_F"][0]
        out[f.split(os.sep)[-2]] = row
    return out


def stats(runs, m):
    v = [r[m] for r in runs.values() if r.get(m) is not None]
    if not v:
        return None
    sd = st.stdev(v) if len(v) > 1 else float("nan")
    return {"n": len(v), "mean": st.mean(v), "sd": sd, "range": max(v) - min(v)}


def diff(a, b):
    if a is None or b is None:
        return None
    d = a["mean"] - b["mean"]
    se = math.sqrt(a["sd"] ** 2 / a["n"] + b["sd"] ** 2 / b["n"])
    call = "up" if d > 2 * se else "down" if d < -2 * se else "flat"
    return {"diff": d, "se": se, "call": call}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--baseline", required=True)
    ap.add_argument("--bar", required=True)
    ap.add_argument("--arms", nargs="+", required=True)
    a = ap.parse_args(argv)
    names = [a.baseline] + a.arms + [a.bar]
    S = {n: {m: stats(load(a.root, n), m) for m in METRICS} for n in names}
    f = lambda s: "NA" if s is None else f"{s['mean']:.4f} (sd {s['sd']:.4f}, range {s['range']:.4f}, n {s['n']})"
    print("| arm | " + " | ".join(METRICS) + " |")
    print("|---|" + "---|" * len(METRICS))
    for n in names:
        print(f"| {n} | " + " | ".join(f(S[n][m]) for m in METRICS) + " |")
    calls = []
    for ref, label in ((a.baseline, "baseline"), (a.bar, "bar")):
        print(f"\nDifference of seed means against the {label} ({ref}); [SE]; call (2 SE rule)\n")
        print("| arm | " + " | ".join(METRICS) + " |")
        print("|---|" + "---|" * len(METRICS))
        for n in a.arms + ([a.bar] if label == "baseline" else [a.baseline]):
            cells = []
            for m in METRICS:
                d = diff(S[n][m], S[ref][m])
                cells.append("NA" if d is None else f"{d['diff']:+.4f} [{d['se']:.4f}] {d['call']}")
                if label == "baseline" and n in a.arms and m in HEADLINE and d is not None:
                    calls.append(d["call"])
            print(f"| {n} | " + " | ".join(cells) + " |")
    up, down = "up" in calls, "down" in calls
    verdict = ("mixed" if up and down else "helps" if up else "hurts" if down else "no effect")
    print(f"\nVerdict: {verdict}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
