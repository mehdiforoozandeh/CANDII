"""t434 latent_loss: read evalkit score files of arms against the plain model (pilot numbers).

    python -m tools.t434.ll_kit_read --ek DIR [--ref plain] [--seeds 0,1] [--cond full] ARM ...

Reads DIR/<arm>_s<k>.json (explore/evalkit/score.py). Per arm and measure: the mean over targets of
the seed mean, and the difference to the reference (seed means on the seeds both have, paired over
targets) with its standard error over targets. The mse family is read as ln(value). Markdown.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

MEASURES = ("gwcorr", "gwspear", "mse", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp",
            "nll", "crps", "crps_oracle_scaled", "scale_error")


def load(d: Path, arm: str, seed: int, cond: str):
    p = d / f"{arm}_s{seed}.json"
    if not p.is_file() or not Path(str(p) + ".done").is_file():
        return None
    return {r["track"]: r for r in json.loads(p.read_text())["rows"] if r["cond"] == cond}


def val(r, m):
    v = r.get(m)
    if v is None:
        return np.nan
    return float(np.log(v)) if m.startswith("mse") else float(v)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ek", required=True)
    ap.add_argument("--ref", default="plain")
    ap.add_argument("--seeds", default="0,1")
    ap.add_argument("--ref-seeds", default="", help="seeds of the reference when they differ from "
                    "--seeds; the two seed means are then not paired by seed")
    ap.add_argument("--cond", default="full")
    ap.add_argument("--measures", default=",".join(MEASURES))
    ap.add_argument("arms", nargs="+")
    a = ap.parse_args(argv)
    d, seeds, ms = Path(a.ek), [int(s) for s in a.seeds.split(",")], a.measures.split(",")
    rseeds = [int(s) for s in a.ref_seeds.split(",")] if a.ref_seeds else seeds
    ref = {k: load(d, a.ref, k, a.cond) for k in rseeds}
    names = ["ln " + m if m.startswith("mse") else m for m in ms]
    print(f"Inputs: {a.cond}. Cell: arm mean; difference to {a.ref} (standard error over targets).\n")
    print("| arm | seeds | " + " | ".join(names) + " |")
    print("|---|---|" + "---|" * len(ms))
    for arm in [a.ref, *a.arms]:
        if "@" in arm:                      # "<arm>@<ref>": this arm against its own reference
            arm, r = arm.split("@", 1)
            ref = {k: load(d, r, k, a.cond) for k in rseeds}
            arm_label = f"{arm} vs {r}"
        mine = {k: load(d, arm, k, a.cond) for k in seeds}
        if a.ref_seeds:
            ks = [k for k in seeds if mine[k] is not None]
            rks = [k for k in rseeds if ref[k] is not None]
        else:
            ks = rks = [k for k in seeds if mine[k] is not None and ref[k] is not None]
        if not ks or not rks:
            print(f"| {arm} | none |" + " - |" * len(ms))
            continue
        tr = sorted(set.intersection(*[set(mine[k]) for k in ks], *[set(ref[k]) for k in rks]))
        cells = []
        for m in ms:
            v = np.mean([[val(mine[k][t], m) for t in tr] for k in ks], axis=0)
            b = np.mean([[val(ref[k][t], m) for t in tr] for k in rks], axis=0)
            if arm == a.ref:
                ps = [np.nanmean([val(mine[k][t], m) for t in tr]) for k in ks]
                cells.append(f"{np.nanmean(v):.4f} (seed sd {np.std(ps, ddof=1) if len(ks) > 1 else float('nan'):.4f})")
            else:
                dd = v - b
                cells.append(f"{np.nanmean(v):.4f}; {np.nanmean(dd):+.4f} ({np.nanstd(dd, ddof=1) / np.sqrt(np.isfinite(dd).sum()):.4f})")
        print(f"| {locals().get('arm_label', arm)} | {','.join(map(str, ks))} ({len(tr)}) | " + " | ".join(cells) + " |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
