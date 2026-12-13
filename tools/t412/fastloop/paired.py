"""Paired arm-vs-baseline comparison over evaluation targets for the t412 fast loop.

For each arm, r_mu_obs per target is averaged over seeds; the paired difference to the
baseline arm is taken per target, and a 95% bootstrap interval (over targets) is put on the
median difference. Usage: paired.py <runs root> <baseline arm> [--set holdout|val] [--mode F|A|B]
"""
import argparse, glob, json, os, random, statistics as st

ap = argparse.ArgumentParser()
ap.add_argument("root"); ap.add_argument("baseline")
ap.add_argument("--set", default="holdout"); ap.add_argument("--mode", default="F")
ap.add_argument("--boot", type=int, default=10000)
a = ap.parse_args()
key = f"r_mu_obs_{a.mode}"
arms = {}
for f in sorted(glob.glob(os.path.join(a.root, "*", "seed*", "score.json"))):
    arm = f.split(os.sep)[-3]
    per = json.load(open(f))["sets"][a.set]["per_target"]
    for t in per:
        arms.setdefault(arm, {}).setdefault(t["target"], []).append(t[key])
base = {k: st.mean(v) for k, v in arms[a.baseline].items()}
rng = random.Random(0)
print(f"set={a.set} mode={a.mode} baseline={a.baseline} (seeds averaged per target)")
for arm, tv in sorted(arms.items()):
    if arm == a.baseline:
        continue
    ts = sorted(set(tv) & set(base))
    nseed = min(len(v) for v in tv.values())
    d = [st.mean(tv[t]) - base[t] for t in ts]
    boots = sorted(st.median(rng.choices(d, k=len(d))) for _ in range(a.boot))
    lo, hi = boots[int(0.025 * a.boot)], boots[int(0.975 * a.boot) - 1]
    print(f"{arm:40s} seeds={nseed} n={len(ts)} median_diff={st.median(d):+.4f} "
          f"CI95=[{lo:+.4f},{hi:+.4f}] wins={sum(x > 0 for x in d)}/{len(d)}")
