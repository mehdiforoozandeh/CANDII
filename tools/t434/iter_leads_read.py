"""t434 iter-leads: read pilot proxy files (tools/t434/iter_pilot.py) per assay group.

    python iter_leads_read.py [--metric nll] [--ref "<run>|<spec>"] FILE.json [FILE.json ...]

Per run and spec, on the targets common to every run and spec given: the mean of the metric over
all targets and per assay group (accessibility: ATAC-seq, DNase-seq; broad: contract.BROAD_HISTONE;
narrow: every other histone mark), and the paired difference to the reference (mean and standard
error over targets). Default reference per run: its own first spec. A run is named
<run folder>/<seed folder>. Standard library and numpy only.
"""
import argparse
import json

import numpy as np

BROAD = {"H3F3A", "H3K27me3", "H3K36me3", "H3K4me1", "H3K79me1", "H3K79me2", "H3K9me1", "H3K9me2",
         "H3K9me3", "H4K20me1"}
ACC = {"ATAC-seq", "DNase-seq"}


def group(assay):
    return "access" if assay in ACC else "broad" if assay in BROAD else "narrow"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--metric", default="nll")
    ap.add_argument("--ref", default="")
    a = ap.parse_args()
    runs, order = {}, []
    for f in a.files:
        try:
            d = json.load(open(f))
        except Exception as e:      # a file still being written
            print("skip", f, e)
            continue
        for r in d["rows"]:
            if a.metric not in r:
                continue
            p = r["run"].rstrip("/").split("/")
            key = (p[-2] + "/" + p[-1], r["spec"])
            if key not in runs:
                order.append(key)
            runs.setdefault(key, {})[r["track"]] = r
    common = sorted(set.intersection(*(set(v) for v in runs.values()))) if runs else []
    g = {t: group(runs[order[0]][t]["assay"]) for t in common}
    cols = ["all", "access", "narrow", "broad"]
    print(f"metric {a.metric}; common targets {len(common)}: "
          + ", ".join(f"{c} {sum(1 for t in common if c == 'all' or g[t] == c)}" for c in cols))
    print("%-22s %-16s" % ("run", "spec") + "".join("%9s" % c for c in cols)
          + "   paired difference to the reference, mean (se): " + ", ".join(cols))
    first = {}
    for run, spec in order:
        first.setdefault(run, spec)
    for run, spec in order:
        ref = tuple(a.ref.split("|")) if a.ref else (run, first[run])
        line = "%-22s %-16s" % (run, spec)
        for c in cols:
            ts = [t for t in common if c == "all" or g[t] == c]
            line += "%9.4f" % np.mean([runs[(run, spec)][t][a.metric] for t in ts]) if ts else "%9s" % "-"
        line += "  "
        if ref in runs and ref != (run, spec):
            for c in cols:
                ts = [t for t in common if c == "all" or g[t] == c]
                if len(ts) < 2:
                    line += " %18s" % "-"
                    continue
                dd = np.array([runs[(run, spec)][t][a.metric] - runs[ref][t][a.metric] for t in ts])
                line += " %+8.4f (%.4f)" % (dd.mean(), dd.std(ddof=1) / np.sqrt(len(dd)))
        print(line)


if __name__ == "__main__":
    main()
