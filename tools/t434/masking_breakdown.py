"""t434 masking round 2: one arm against a reference per target and per assay group (kit files).

    python masking_breakdown.py KIT_DIR ARM REF [--measure gwcorr] [--cond full] [--tsv FILE]
        [--arm-dir DIR] [--ref-dir DIR]

Per target: the mean over the arm's seeds minus the mean over the reference's seeds. Prints the
group table (accessibility, narrow marks, broad marks, all): targets, mean difference, paired
standard error over targets, targets improved. `--arm-dir` / `--ref-dir` read the two sides from
different folders (for example an ablated score against the normal score of the same runs).
"""
import argparse
import glob
import json
import math
import os

import numpy as np

BROAD = {"H3F3A", "H3K27me3", "H3K36me3", "H3K4me1", "H3K79me1", "H3K79me2", "H3K9me1", "H3K9me2",
         "H3K9me3", "H4K20me1"}
ACC = {"ATAC-seq", "DNase-seq"}
LOG = {"mse", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"}
LOWER = LOG | {"nll", "crps", "crps_oracle_scaled", "scale_error"}


def load(d, arm, cond, m):
    out, meta = [], {}
    for f in sorted(glob.glob(os.path.join(d, arm + "_s[0-9]*.json"))):
        j = json.load(open(f))
        if not j.get("complete"):
            continue
        row = {}
        for r in j["rows"]:
            if r["cond"] == cond and r.get(m) is not None:
                row[r["track"]] = math.log(r[m]) if m in LOG else r[m]
                meta[r["track"]] = (r["assay"], r["cell"], r.get("n_inputs"))
        out.append(row)
    return out, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kit"); ap.add_argument("arm"); ap.add_argument("ref")
    ap.add_argument("--measure", default="gwcorr"); ap.add_argument("--cond", default="full")
    ap.add_argument("--tsv", default=""); ap.add_argument("--arm-dir", default="")
    ap.add_argument("--ref-dir", default="")
    a = ap.parse_args()
    A, meta = load(a.arm_dir or a.kit, a.arm, a.cond, a.measure)
    R, _ = load(a.ref_dir or a.kit, a.ref, a.cond, a.measure)
    ts = sorted(set.intersection(*(set(x) for x in A + R)))
    d = {t: float(np.mean([x[t] for x in A]) - np.mean([x[t] for x in R])) for t in ts}
    sign = -1 if a.measure in LOWER else 1
    print(f"{a.arm} ({len(A)} seeds) minus {a.ref} ({len(R)} seeds), {a.measure}, {a.cond}")
    for g in ("all", "access", "narrow", "broad"):
        sel = [t for t in ts if g == "all" or
               ("access" if meta[t][0] in ACC else "broad" if meta[t][0] in BROAD else "narrow") == g]
        v = np.array([d[t] for t in sel])
        se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else float("nan")
        print("%-7s targets %2d  diff %+.4f  se %.4f  improved %d/%d" %
              (g, len(v), v.mean(), se, int((sign * v > 0).sum()), len(v)))
    if a.tsv:
        with open(a.tsv, "w") as fh:
            fh.write("track\tassay\tcell\tn_inputs\tdiff\n")
            for t in sorted(ts, key=lambda t: d[t]):
                fh.write(f"{t}\t{meta[t][0]}\t{meta[t][1]}\t{meta[t][2]}\t{d[t]:+.5f}\n")


if __name__ == "__main__":
    main()
