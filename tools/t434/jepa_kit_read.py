"""t434 jepa: compare arms on the shared kit's score files (explore/evalkit/score.py output).

    python jepa_kit_read.py --ref NAME=a.json,b.json [--arm NAME=c.json,d.json ...] [--measures ...]

Per condition (full, thin3) and measure: the mean over targets of each arm's seed mean, and its
difference to the reference arm, paired over targets (per target: mean over the arm's seeds minus
mean over the reference's seeds; then mean and standard error over targets). The six mse measures
are read as ln(value), as in the kit's REFERENCE.md. Standard library and numpy only.
"""
import argparse
import json

import numpy as np

LOG = {"mse", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"}


def load(files, cond, m):
    per = []
    for f in files:
        d = json.load(open(f))
        per.append({r["track"]: r.get(m) for r in d["rows"] if r["cond"] == cond})
    return per


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--arm", action="append", default=[])
    ap.add_argument("--measures", default="gwcorr,mse,gwspear,nll,crps")
    a = ap.parse_args()
    arms = [x.split("=", 1) for x in [a.ref, *a.arm]]
    arms = [(n, fs.split(",")) for n, fs in arms]
    for cond in ("full", "thin3"):
        print(f"\n## inputs: {cond}")
        for m in a.measures.split(","):
            data = {n: load(fs, cond, m) for n, fs in arms}
            tracks = sorted(set.intersection(*(set(k for k, v in p.items() if v is not None)
                                               for ps in data.values() for p in ps)))
            f = (lambda v: np.log(v)) if m in LOG else (lambda v: v)
            mean = {n: np.mean([[f(p[t]) for t in tracks] for p in ps], 0) for n, ps in data.items()}
            ref = arms[0][0]
            print(f"{'ln ' if m in LOG else ''}{m} ({len(tracks)} targets)")
            for n, fs in arms:
                seeds = " ".join(f"{np.mean([f(p[t]) for t in tracks]):.4f}" for p in data[n])
                line = f"  {n:22s} seeds={len(fs)} mean={mean[n].mean():.4f} [{seeds}]"
                if n != ref:
                    d = mean[n] - mean[ref]
                    line += f" | d={d.mean():+.4f} (se {d.std(ddof=1) / np.sqrt(len(d)):.4f})"
                print(line)


if __name__ == "__main__":
    main()
