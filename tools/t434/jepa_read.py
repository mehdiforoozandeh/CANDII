"""t434 jepa: read pilot proxy files (tools/t434/iter_pilot.py) as arms against a reference arm.

    python jepa_read.py --ref c1_base [--metrics nll,nll_b40,...] FILE.json [FILE.json ...]

An arm is the run folder name (runs/<arm>/seed<k>). For every arm and metric, on the targets common
to all rows read: the level per seed; the paired difference to the reference arm of the same seed
(mean and standard error over targets); and, on the seeds both arms have, the difference of the
seed means (per target: mean over seeds, then mean and standard error over targets). The same per
assay group (accessibility; broad marks; narrow marks) with --groups. Standard library and numpy.
"""
import argparse
import json
from pathlib import Path

import numpy as np

BROAD = {"H3F3A", "H3K27me3", "H3K36me3", "H3K4me1", "H3K79me1", "H3K79me2", "H3K9me1", "H3K9me2",
         "H3K9me3", "H4K20me1"}
ACC = {"ATAC-seq", "DNase-seq"}


def group(assay):
    return "access" if assay in ACC else "broad" if assay in BROAD else "narrow"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--metrics", default="nll,nll_b40,nll_b200,mse_log1p,pearson_log1p,spearman")
    ap.add_argument("--groups", action="store_true")
    a = ap.parse_args()
    data = {}            # (arm, seed) -> track -> row
    for f in a.files:
        try:
            d = json.load(open(f))
        except Exception as e:
            print("skip", f, e)
            continue
        for r in d["rows"]:
            p = Path(r["run"])
            data.setdefault((p.parent.name, int(p.name.replace("seed", ""))), {})[r["track"]] = r
    common = set.intersection(*(set(v) for v in data.values()))
    tracks = sorted(common)
    print(f"targets common to all {len(data)} runs: {len(tracks)}")
    arms = sorted({k[0] for k in data})
    sets = [("all", tracks)]
    if a.groups:
        any_run = next(iter(data.values()))
        sets += [(g, [t for t in tracks if group(any_run[t]["assay"]) == g])
                 for g in ("access", "narrow", "broad")]
    for m in a.metrics.split(","):
        for gname, ts in sets:
            print(f"\n## {m} [{gname}, {len(ts)} targets]")
            vec = {k: np.array([v[t].get(m, np.nan) for t in ts]) for k, v in data.items()}
            for arm in arms:
                seeds = sorted(s for (x, s) in data if x == arm)
                both = [s for s in seeds if (a.ref, s) in data]
                line = f"{arm:24s} " + " ".join(f"s{s}={np.nanmean(vec[(arm, s)]):.4f}" for s in seeds)
                if arm != a.ref and both:
                    for s in both:
                        d = vec[(arm, s)] - vec[(a.ref, s)]
                        line += f" | d_s{s}={np.nanmean(d):+.4f}({np.nanstd(d, ddof=1) / np.sqrt(len(d)):.4f})"
                    d = (np.mean([vec[(arm, s)] for s in both], 0)
                         - np.mean([vec[(a.ref, s)] for s in both], 0))
                    line += (f" | mean{len(both)} d={np.nanmean(d):+.4f}"
                             f"({np.nanstd(d, ddof=1) / np.sqrt(len(d)):.4f})")
                print(line)


if __name__ == "__main__":
    main()
