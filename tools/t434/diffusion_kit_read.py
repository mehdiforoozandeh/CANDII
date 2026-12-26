"""t434 diffusion: seed-mean differences on the shared kit's score files (explore/evalkit).

    python tools/t434/diffusion_kit_read.py --ref A.json,B.json --arm name=X.json,Y.json [--arm ...] [--cond full]

Per arm and measure: the mean over targets of (seed mean of the arm - seed mean of the reference),
with its standard error over targets. The six mse measures are read as ln(value). PILOT numbers.
"""
import argparse
import json
import sys

import numpy as np

MEAS = ["gwcorr", "mse", "gwspear", "mse1obs", "mse1imp", "mseprom", "msegene", "mseenh", "nll"]


def load(files, cond):
    per = {}
    for f in files:
        for r in json.load(open(f))["rows"]:
            if r["cond"] == cond:
                for m in MEAS:
                    v = r.get(m)
                    if v is not None:
                        per.setdefault((r["track"], m), []).append(
                            np.log(v) if m.startswith("mse") else v)
    return {k: float(np.mean(v)) for k, v in per.items() if len(v) == len(files)}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--arm", action="append", required=True)
    ap.add_argument("--cond", default="full")
    a = ap.parse_args(argv)
    ref = load(a.ref.split(","), a.cond)
    print("arm\ttargets\t" + "\t".join(("ln " + m if m.startswith("mse") else m) for m in MEAS))
    print("reference level\t-\t" + "\t".join(
        f"{np.mean([v for (t, mm), v in ref.items() if mm == m]):.4f}" for m in MEAS))
    for spec in a.arm:
        name, files = spec.split("=", 1)
        arm = load(files.split(","), a.cond)
        cells, nt = [], 0
        for m in MEAS:
            d = np.array([arm[k] - ref[k] for k in arm if k[1] == m and k in ref])
            nt = max(nt, len(d))
            cells.append(f"{d.mean():+.4f} ({d.std(ddof=1) / np.sqrt(len(d)):.4f})"
                         if len(d) > 1 else "-")
        print(f"{name}\t{nt}\t" + "\t".join(cells))
    return 0


if __name__ == "__main__":
    sys.exit(main())
