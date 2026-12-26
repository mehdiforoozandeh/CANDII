"""t434 latent_loss: read the pilot scores of arms against the plain model (proxy numbers).

    python -m tools.t434.ll_read --out DIR [--ref plain] [--seeds 0,1] ARM [ARM ...]

Reads DIR/ll_<arm>_s<k>.json (tools/t434/iter_pilot.py). Per arm and metric: the mean over the 45
validation targets of the seed mean, and the difference to the reference (seed means, paired over
targets) with its standard error over targets. An arm with a missing seed file uses the seeds that
both the arm and the reference have. Markdown on stdout.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

METRICS = ("nll", "crps", "crps_oracle_scaled", "scale_error", "pearson", "pearson_log1p",
           "spearman", "mse_log1p", "cov90", "cov50", "pit_mean", "nll_b40", "nll_b200")


SUFFIX = ""


def load(out: Path, arm: str, seed: int):
    p = out / f"ll_{arm}_s{seed}{SUFFIX}.json"
    if not p.is_file() or not Path(str(p) + ".done").is_file():
        return None
    return {r["track"]: r for r in json.loads(p.read_text())["rows"]}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--ref", default="plain")
    ap.add_argument("--seeds", default="0,1")
    ap.add_argument("--metrics", default=",".join(METRICS))
    ap.add_argument("--suffix", default="", help="file suffix, e.g. _chr8 or _denoise")
    ap.add_argument("arms", nargs="+", help="<arm>, or <arm>@<ref> for its own reference")
    a = ap.parse_args(argv)
    global SUFFIX
    SUFFIX = a.suffix
    out, seeds, mets = Path(a.out), [int(s) for s in a.seeds.split(",")], a.metrics.split(",")
    ref = {k: load(out, a.ref, k) for k in seeds}
    print("| arm | seeds | " + " | ".join(mets) + " |")
    print("|---|---|" + "---|" * len(mets))
    for arm in [a.ref, *a.arms]:
        label = arm
        if "@" in arm:
            arm, r = arm.split("@", 1)
            ref = {k: load(out, r, k) for k in seeds}
            label = f"{arm} vs {r}"
        mine = {k: load(out, arm, k) for k in seeds}
        ks = [k for k in seeds if mine[k] is not None and ref[k] is not None]
        if not ks:
            print(f"| {arm} | none | " + " | ".join("-" for _ in mets) + " |")
            continue
        tracks = sorted(set.intersection(*[set(mine[k]) & set(ref[k]) for k in ks]))
        cells = []
        for m in mets:
            v = np.mean([[mine[k][t].get(m, np.nan) for t in tracks] for k in ks], axis=0)
            b = np.mean([[ref[k][t].get(m, np.nan) for t in tracks] for k in ks], axis=0)
            d = v - b
            if arm == a.ref:
                per_seed = [float(np.nanmean([mine[k][t].get(m, np.nan) for t in tracks]))
                            for k in ks]
                cells.append(f"{np.nanmean(v):.4f} (seed sd {np.std(per_seed, ddof=1) if len(ks) > 1 else float('nan'):.4f})")
            else:
                se = np.nanstd(d, ddof=1) / np.sqrt(np.isfinite(d).sum())
                cells.append(f"{np.nanmean(v):.4f}; {np.nanmean(d):+.4f} ({se:.4f})")
        print(f"| {label} | {','.join(map(str, ks))} ({len(tracks)} targets) | " + " | ".join(cells) + " |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
