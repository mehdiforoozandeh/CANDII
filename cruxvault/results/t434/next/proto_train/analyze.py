"""t434 next/proto_train: the arm table from the proxy scorer's rows (stdlib).

    python analyze.py <rows dir> [--reference base_ens3] [--baseline base_s0,base_s1,base_s2,base_s3]
        [--out summary.tsv]

<rows dir> holds the per-track files of `tools.t434.single score` (one row per source). Every
measure of a source is a mean over the experiments of a paired value against the reference source
(the 3-seed ensemble of the unchanged model):
  primary   log(mse / mse of the reference)                 (below 0 = better)
  d_r       Pearson r minus the reference's r                (above 0 = better)
  top1      log(mse1obs / reference): squared error on the truth's top 1 % bins
  top20     log(mse20obs / reference): squared error on the truth's top 20 % bins
  bias1     mean of (prediction - truth) on the truth's top 1 % bins, in signal units (no pairing)
  height    log(core height / reference)
`effect` columns are the source's value minus the mean of the baseline single seeds, so 0 is "the
same as an unchanged single model". Classes: narrow histone, broad histone, accessibility.
The noise floor of a column is 2 x the standard deviation of that column over the baseline seeds.
"""
from __future__ import annotations

import argparse
import csv
import math
import statistics
import sys
from pathlib import Path

CLASSES = (("narrow", "narrow_histone"), ("broad", "broad_histone"), ("access", "accessibility"))
MEASURES = ("primary", "d_r", "top1", "top20", "bias1", "height")


def read_rows(d) -> list[dict]:
    rows = []
    for p in sorted(Path(d).glob("*.tsv")):
        with open(p, newline="", encoding="utf-8") as fh:
            rows += [r for r in csv.DictReader(fh, delimiter="\t") if r.get("track")]
    return rows


def paired(tr: dict, ref: dict, tracks: list) -> dict:
    def f(d, t, k):
        return float(d[t][k])
    if not tracks:
        return dict.fromkeys(MEASURES, float("nan"))
    return {
        "primary": statistics.mean(math.log(f(tr, t, "mse") / f(ref, t, "mse")) for t in tracks),
        "d_r": statistics.mean(f(tr, t, "r") - f(ref, t, "r") for t in tracks),
        "top1": statistics.mean(math.log(f(tr, t, "mse1obs") / f(ref, t, "mse1obs")) for t in tracks),
        "top20": statistics.mean(math.log(f(tr, t, "mse20obs") / f(ref, t, "mse20obs")) for t in tracks),
        "bias1": statistics.mean(f(tr, t, "bias1obs") for t in tracks),
        "height": statistics.mean(math.log(f(tr, t, "height") / f(ref, t, "height")) for t in tracks),
    }


def table(rows: list[dict], reference: str, baseline: list[str]) -> tuple[list[dict], dict]:
    by: dict = {}
    for r in rows:
        by.setdefault(r["source"], {})[r["track"]] = r
    ref = by[reference]
    def record(name, tr, tracks):
        common = sorted(set(tr) & set(ref) & set(tracks))
        rec = {"source": name, "n": len(common), **paired(tr, ref, common)}
        for short, cls in CLASSES:
            sub = [t for t in common if tr[t]["assay_class"].startswith(cls)]
            p = paired(tr, ref, sub)
            rec[f"n_{short}"] = len(sub)
            rec[f"primary_{short}"], rec[f"d_r_{short}"] = p["primary"], p["d_r"]
            rec[f"top1_{short}"] = p["top1"]
        return rec

    out = {name: record(name, tr, list(ref)) for name, tr in by.items()}
    keys = [k for k in next(iter(out.values())) if k not in ("source", "n") and not k.startswith("n_")]
    full = [out[b] for b in baseline if b in out]
    floor = {k: 2 * statistics.stdev(b[k] for b in full) if len(full) > 1 else float("nan")
             for k in keys}
    for name, rec in out.items():
        # the baseline seeds on the SAME experiments as the source (a source may be partial)
        base = [record(b, by[b], list(by[name])) for b in baseline if b in by]
        for k in keys:
            if k != "bias1":
                vals = [b[k] for b in base if b[k] == b[k]]
                rec[f"effect_{k}"] = rec[k] - statistics.mean(vals) if vals else float("nan")
    return list(out.values()), floor


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("rows")
    ap.add_argument("--reference", default="base_ens3")
    ap.add_argument("--baseline", default="base_s0,base_s1,base_s2,base_s3")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    recs, floor = table(read_rows(a.rows), a.reference, a.baseline.split(","))
    cols = list(recs[0])
    if a.out:
        with open(a.out, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t")
            w.writeheader()
            for r in recs:
                w.writerow({k: (f"{v:.5f}" if isinstance(v, float) else v) for k, v in r.items()})
            fh.write("# noise floor (2 x SD over the baseline seeds): "
                     + ", ".join(f"{k} {v:.4f}" for k, v in floor.items()) + "\n")
    show = ("effect_primary", "effect_d_r", "effect_top1", "effect_top20", "bias1", "effect_height",
            "effect_primary_narrow", "effect_primary_broad", "effect_primary_access",
            "effect_d_r_narrow", "effect_d_r_broad", "effect_d_r_access")
    print("source".ljust(22) + " n " + " ".join(s.replace("effect_", "")[:12].rjust(12) for s in show))
    for r in sorted(recs, key=lambda r: r["source"]):
        print(r["source"].ljust(22) + f"{r['n']:2d} " + " ".join(f"{r[s]:+12.4f}" for s in show))
    print("floor".ljust(25) + " ".join(
        f"{floor.get(s.replace('effect_', ''), float('nan')):12.4f}" for s in show))
    return 0


if __name__ == "__main__":
    sys.exit(main())
