"""t434 masking round 2: paired reads, one line per (pair, score, measure).

    python masking_pairs.py OUT_DIR ARM:REF[:ARM_KIT:REF_KIT] ... [--tsv FILE]

OUT_DIR holds `kit/<arm>_s<k>.json` (shared kit), `<arm>_s<k>_full.json` (coverage) and
`<arm>_s<k>_denoise.json` (denoising pass). ARM_KIT / REF_KIT name another kit folder under
OUT_DIR for that side (for example kit_dnaN against kit of the same runs).
Each line: mean over seeds of the arm minus the reference, the paired standard error over targets,
the seed-level standard error (unpaired, from the per-seed means), and the targets improved.
"""
import argparse
import glob
import json
import math
import os

import numpy as np

LOG = {"mse"}
LOWER = {"mse", "nll", "crps", "crps_oracle_scaled", "scale_error", "denoise_nll"}
KIT = ("gwcorr", "mse", "nll", "crps", "crps_oracle_scaled", "scale_error")
OWN = ("cov90", "cov50", "pit_mean")


def kit(d, arm, cond, m):
    out = []
    for f in sorted(glob.glob(os.path.join(d, arm + "_s[0-9]*.json"))):
        j = json.load(open(f))
        if j.get("complete"):
            out.append({r["track"]: (math.log(r[m]) if m in LOG else r[m]) for r in j["rows"]
                        if r["cond"] == cond and r.get(m) is not None})
    return out


def own(d, arm, kind, m):
    out = []
    for f in sorted(glob.glob(os.path.join(d, f"{arm}_s[0-9]*_{kind}.json"))):
        out.append({r["track"]: r[m] for r in json.load(open(f))["rows"] if r.get(m) is not None})
    return out


def line(tag, name, A, R, lower):
    A, R = [x for x in A if x], [x for x in R if x]
    if not A or not R:
        return None
    ts = sorted(set.intersection(*(set(x) for x in A + R)))
    sa = np.array([np.mean([x[t] for t in ts]) for x in A])
    sr = np.array([np.mean([x[t] for t in ts]) for x in R])
    d = np.array([np.mean([x[t] for x in A]) - np.mean([x[t] for x in R]) for t in ts])
    se_t = d.std(ddof=1) / math.sqrt(len(d))
    se_s = math.sqrt((sa.var(ddof=1) / len(sa) if len(sa) > 1 else float("nan")) +
                     (sr.var(ddof=1) / len(sr) if len(sr) > 1 else float("nan")))
    imp = int(((-d if lower else d) > 0).sum())
    return (tag, name, len(sa), len(sr), sr.mean(), sa.mean(), d.mean(), se_t, se_s, imp, len(d))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("pairs", nargs="+"); ap.add_argument("--tsv", default="")
    a = ap.parse_args()
    rows = []
    for p in a.pairs:
        q = p.split(":")
        arm, ref = q[0], q[1]
        ak = os.path.join(a.out, q[2] if len(q) > 2 else "kit")
        rk = os.path.join(a.out, q[3] if len(q) > 3 else "kit")
        for cond in ("full", "thin3"):
            for m in KIT:
                rows.append(line(p, f"{m}_{cond}", kit(ak, arm, cond, m), kit(rk, ref, cond, m),
                                 m in LOWER))
        if len(q) == 2:
            for m in OWN:
                rows.append(line(p, m, own(a.out, arm, "full", m), own(a.out, ref, "full", m), False))
            rows.append(line(p, "denoise_nll", own(a.out, arm, "denoise", "nll"),
                             own(a.out, ref, "denoise", "nll"), True))
    rows = [r for r in rows if r]
    head = "pair\tmeasure\tn_arm\tn_ref\tref\tarm\tdiff\tse_targets\tse_seeds\timproved\ttargets"
    txt = [head] + ["%s\t%s\t%d\t%d\t%.4f\t%.4f\t%+.4f\t%.4f\t%.4f\t%d\t%d" % r for r in rows]
    print("\n".join(txt))
    if a.tsv:
        open(a.tsv, "w").write("\n".join(txt) + "\n")


if __name__ == "__main__":
    main()
