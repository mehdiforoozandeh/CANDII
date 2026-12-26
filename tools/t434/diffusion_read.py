"""t434 diffusion: read pilot score files (tools/t434/iter_pilot.py) into paired tables.

    python tools/t434/diffusion_read.py --ref "RUNDIR_GLOB|k=1" [--metrics nll,pearson,...] FILES

Per (arm = parent folder name of the run, spec): the mean over targets and seeds, and the paired
difference to the reference (the run of the same seed whose path matches --ref's left part, at the
spec of its right part): mean and standard error over targets of the seed-mean difference.
Teacher-forced rows: the gain nll - nll_ref with its standard error. PROXY numbers.
"""
from __future__ import annotations

import argparse
import fnmatch
import json
import re
import sys
from collections import defaultdict

import numpy as np

METRICS = "nll,mse_log1p,pearson_log1p,spearman,mse_log1p_top1obs,mse_log1p_top1imp"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--ref", default="*c1_base/*|k=1")
    ap.add_argument("--metrics", default=METRICS)
    ap.add_argument("--assays", default="", help="only targets whose assay is in this list")
    a = ap.parse_args(argv)
    mets = a.metrics.split(",")
    keep = set(x for x in a.assays.split(",") if x)
    rows = []
    for f in a.files:
        rows += json.load(open(f))["rows"]
    if keep:
        rows = [r for r in rows if r["assay"] in keep]
    arm = lambda r: r["run"].rstrip("/").split("/")[-2]                     # noqa: E731
    seed = lambda r: int(re.search(r"seed(\d+)", r["run"]).group(1))        # noqa: E731
    ref_glob, ref_spec = a.ref.split("|")
    ref = {(seed(r), r["track"]): r for r in rows
           if fnmatch.fnmatch(r["run"], ref_glob) and r["spec"] == ref_spec}
    groups = defaultdict(list)
    for r in rows:
        groups[(arm(r), r["spec"])].append(r)
    print("arm\tspec\tseeds\ttargets\t" + "\t".join(f"{m}\td_{m} (se)" for m in mets))
    for (ar, sp), rs in sorted(groups.items()):
        seeds = sorted({seed(r) for r in rs})
        if rs[0].get("teacher"):
            per = defaultdict(list)
            for r in rs:
                per[r["track"]].append((r["nll"] - r["nll_ref"], r["dlog_mu"]))
            g = np.array([np.mean([x[0] for x in v]) for v in per.values()])
            dl = np.mean([np.mean([x[1] for x in v]) for v in per.values()])
            print(f"{ar}\t{sp}\t{seeds}\t{len(per)}\tteacher-forced gain {g.mean():+.4f} "
                  f"({g.std(ddof=1) / np.sqrt(len(g)):.4f})\tmean |dlog mu| {dl:.3f}")
            continue
        cells = []
        for m in mets:
            per, dper = defaultdict(list), defaultdict(list)
            for r in rs:
                if m not in r:
                    continue
                per[r["track"]].append(r[m])
                q = ref.get((seed(r), r["track"]))
                if q is not None and m in q:
                    dper[r["track"]].append(r[m] - q[m])
            v = np.array([np.mean(x) for x in per.values()])
            d = np.array([np.mean(x) for x in dper.values()])
            cells.append(f"{np.nanmean(v):.4f}\t" + (
                f"{np.nanmean(d):+.4f} ({np.nanstd(d, ddof=1) / np.sqrt(len(d)):.4f})"
                if len(d) > 1 else "-"))
        print(f"{ar}\t{sp}\t{seeds}\t{len({r['track'] for r in rs})}\t" + "\t".join(cells))
    return 0


if __name__ == "__main__":
    sys.exit(main())
