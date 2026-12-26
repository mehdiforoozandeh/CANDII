"""t434 masking: every arm against the plain model on the shared scoring kit's files.

    python masking_kit_read.py KIT_OUT_DIR [--ref plain] [--measures gwcorr,mse,nll,crps,gwspear]
        [--extra-ref-glob 'DIR/plain_s*.json'] [--tsv FILE]

Files: KIT_OUT_DIR/<arm>_s<seed>.json (evalkit score.py; only files with "complete": true).
Per arm, condition (full, thin3) and measure: each target's mean over the arm's seeds minus its
mean over the reference's seeds, then the mean over the 45 targets (diff) and its paired standard
error over targets (se); the second figure in the brackets is the standard error of the
difference between the two sets of seed levels (unpaired; nan with one seed). The mse family is read as ln(value) per target, as the kit's
resolution.py does. `--extra-ref-glob` adds reference seeds from another folder (the kit's own
plain files). Standard library and numpy only.
"""
import argparse
import glob
import json
import math
import os
import re

import numpy as np

LOG = {"mse", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"}


def load(f):
    try:
        d = json.load(open(f))
    except Exception:
        return None
    if not d.get("complete"):
        return None
    out = {}
    for r in d["rows"]:
        out.setdefault(r["cond"], {})[r["track"]] = r
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--ref", default="plain")
    ap.add_argument("--measures", default="gwcorr,mse,nll,crps,gwspear")
    ap.add_argument("--extra-ref-glob", default="")
    ap.add_argument("--tsv", default="")
    a = ap.parse_args()
    ms = a.measures.split(",")
    data = {}
    for f in sorted(glob.glob(os.path.join(a.out, "*_s*.json"))):
        m = re.match(r"(.+)_s(\d+)\.json$", os.path.basename(f))
        d = load(f) if m else None
        if d:
            data.setdefault(m.group(1), {})[m.group(2)] = d
    for f in sorted(glob.glob(a.extra_ref_glob)) if a.extra_ref_glob else []:
        d = load(f)
        if d:
            data.setdefault(a.ref, {})["x" + os.path.basename(f)] = d

    def val(r, m):
        v = r.get(m)
        if v is None:
            return float("nan")
        return math.log(v) if m in LOG else v
    head = ["arm", "seeds"] + [f"{c}:{'ln ' if m in LOG else ''}{m}" for c in ("full", "thin3") for m in ms]
    lines = []
    ref = data.get(a.ref, {})
    for arm in sorted(data, key=lambda x: (x != a.ref, x)):
        row = [arm, str(len(data[arm]))]
        for c in ("full", "thin3"):
            for m in ms:
                mine = [s[c] for s in data[arm].values() if c in s]
                rf = [s[c] for s in ref.values() if c in s]
                if not mine or not rf:
                    row.append("")
                    continue
                ts = sorted(set.intersection(*(set(x) for x in mine + rf)))
                am = np.array([[val(x[t], m) for t in ts] for x in mine])
                rm = np.array([[val(x[t], m) for t in ts] for x in rf])
                if arm == a.ref:
                    row.append("%.4f" % np.nanmean(am))
                    continue
                d = am.mean(0) - rm.mean(0)
                d = d[np.isfinite(d)]
                la, lr = np.nanmean(am, 1), np.nanmean(rm, 1)      # seed levels
                se_s = (math.sqrt(la.var(ddof=1) / len(la) + lr.var(ddof=1) / len(lr))
                        if len(la) > 1 and len(lr) > 1 else float("nan"))
                row.append("%+.4f (%.4f; %.4f)" % (d.mean(), d.std(ddof=1) / np.sqrt(len(d)), se_s))
        lines.append(row)
    w = [max(len(str(r[i])) for r in [head] + lines) for i in range(len(head))]
    for r in [head] + lines:
        print("  ".join(str(x).ljust(w[i]) for i, x in enumerate(r)))
    if a.tsv:
        with open(a.tsv, "w") as fh:
            for r in [head] + lines:
                fh.write("\t".join(r) + "\n")


if __name__ == "__main__":
    main()
