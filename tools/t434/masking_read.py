"""t434 masking: read the pilot score files of every arm against the plain model.

    python masking_read.py OUT_DIR [--ref plain] [--metric nll] [--tsv FILE] [--seeds 0,1]

Files: OUT_DIR/<arm>_s<seed>_<condition>.json (tools/t434/iter_pilot.py), condition in full, thin,
denoise. Per arm and condition, on the targets present in every file of the arm and the
reference: the mean of the metric over targets and seeds, and the difference to the reference:
each target's mean over the arm's seeds minus its mean over the reference's seeds; reported as
the mean over targets with the paired standard error over targets (se_t). With 2 or more seeds
on both sides, se_s is the standard error of the difference between the two sets of seed levels
(unpaired). `--seeds` restricts both sides to the listed seeds. Standard library and numpy only.
"""
import argparse
import glob
import json
import os
import re

import numpy as np

CONDS = ("full", "thin", "denoise")
BROAD = {"H3F3A", "H3K27me3", "H3K36me3", "H3K4me1", "H3K79me1", "H3K79me2", "H3K9me1", "H3K9me2",
         "H3K9me3", "H4K20me1"}
ACC = {"ATAC-seq", "DNase-seq"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--ref", default="plain")
    ap.add_argument("--metric", default="nll")
    ap.add_argument("--tsv", default="")
    ap.add_argument("--seeds", default="")
    ap.add_argument("--group", default="", help="access | narrow | broad: only these targets")
    a = ap.parse_args()
    only = {int(s) for s in a.seeds.split(",") if s.strip()}
    data = {}                                   # arm -> cond -> seed -> {track: value}
    assay = {}
    for f in sorted(glob.glob(os.path.join(a.out, "*_s*_*.json"))):
        m = re.match(r"(.+)_s(\d+)_(full|thin|denoise)\.json$", os.path.basename(f))
        if not m:
            continue
        arm, seed, cond = m.group(1), int(m.group(2)), m.group(3)
        if only and seed not in only:
            continue
        try:
            rows = json.load(open(f))["rows"]
        except Exception:
            continue
        if len(rows) < 45:
            continue
        for r in rows:
            assay[r["track"]] = r["assay"]
        data.setdefault(arm, {}).setdefault(cond, {})[seed] = {r["track"]: r[a.metric] for r in rows}

    def grp(t):
        return "access" if assay[t] in ACC else "broad" if assay[t] in BROAD else "narrow"
    lines = []
    head = ["arm"] + [x for c in CONDS for x in (f"{c}_seeds", f"{c}_level", f"{c}_diff", f"{c}_se_t",
                                                 f"{c}_se_s", f"{c}_better")]
    for arm in sorted(data, key=lambda x: (x != a.ref, x)):
        row = [arm]
        for c in CONDS:
            mine, ref = data[arm].get(c, {}), data.get(a.ref, {}).get(c, {})
            if not mine or not ref:
                row += ["", "", "", "", "", ""]
                continue
            ts = sorted(set.intersection(*(set(v) for v in list(mine.values()) + list(ref.values()))))
            if a.group:
                ts = [t for t in ts if grp(t) == a.group]
            am = np.array([[mine[s][t] for t in ts] for s in sorted(mine)])
            rm = np.array([[ref[s][t] for t in ts] for s in sorted(ref)])
            d = am.mean(0) - rm.mean(0)
            la, lr = am.mean(1), rm.mean(1)
            se_s = (np.sqrt(la.var(ddof=1) / len(la) + lr.var(ddof=1) / len(lr))
                    if len(la) > 1 and len(lr) > 1 else float("nan"))
            lower = a.metric in ("nll", "mse_log1p")
            row += [",".join(str(s) for s in sorted(mine)), "%.4f" % am.mean(), "%+.4f" % d.mean(),
                    "%.4f" % (d.std(ddof=1) / np.sqrt(len(d))), "%.4f" % se_s,
                    "%d/%d" % (int(((d < 0) if lower else (d > 0)).sum()), len(d))]
        lines.append(row)
    w = [max(len(str(r[i])) for r in [head] + lines) for i in range(len(head))]
    for r in [head] + lines:
        print("  ".join(str(x).ljust(w[i]) for i, x in enumerate(r)))
    if a.tsv:
        with open(a.tsv, "w") as fh:
            for r in [head] + lines:
                fh.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
