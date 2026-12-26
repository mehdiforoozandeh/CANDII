"""t434 dna-encoder part 3: does `aug_revcomp` keep every per-position input aligned at the full recipe?

    python -m tools.t434.dna_rc_check --config CFG --tables TABLES --remap /scratch/mforooz=ROOT [--set JSON] [--n 6]

For n seeds, one training window is drawn twice with the same generator: once from the dataset of
the config, once from the same dataset with `aug_revcomp` and the flip probability set to 1. The
two draws use the same random numbers up to the flip, so the second window must be the first one
read on the other strand. Every tensor of the batch is classified:
  flipped      it has an axis of length L (bins) or 25 L (bases) and equals the first window reversed
               on that axis (x_dna: reversed and complemented)
  same         it has no such axis and is equal
  NOT FLIPPED  it has such an axis, equals the first window, and is not its own reverse  -> misaligned
  DIFFERENT    anything else                                                              -> error
Exit code 1 if any key is NOT FLIPPED or DIFFERENT.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import torch

from minicandi import dataset as D


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True); ap.add_argument("--tables", required=True)
    ap.add_argument("--remap", default=""); ap.add_argument("--set", default="{}")
    ap.add_argument("--n", type=int, default=6)
    a = ap.parse_args(argv)
    cfg = json.loads(Path(a.config).read_text())
    if a.remap:
        old, new = a.remap.split("=", 1)
        cfg = {k: (v.replace(old, new) if isinstance(v, str) else v) for k, v in cfg.items()}
    cfg.update(json.loads(a.set))
    L = int(cfg["context_bins"])
    plain = D.OnionDataset(a.tables, "train", {**cfg, "aug_revcomp": False}, 0)
    aug = D.OnionDataset(a.tables, "train", {**cfg, "aug_revcomp": True}, 0)
    D.REVCOMP_PROB = 1.0
    status: dict = {}
    bad = 0
    for seed in range(a.n):
        p = plain.batch(1, np.random.default_rng(100 + seed))
        q = aug.batch(1, np.random.default_rng(100 + seed))
        assert q["meta"][0].get("revcomp") and not p["meta"][0].get("revcomp")
        assert set(p) == set(q), (set(p) ^ set(q))
        for k in sorted(p):
            x, y = p[k], q[k]
            if not torch.is_tensor(x):
                if k != "meta":
                    status.setdefault(k, set()).add("same" if x == y else "DIFFERENT (not a tensor)")
                continue
            axes = [i for i, n in enumerate(x.shape) if i > 0 and n in (L, 25 * L)]
            if not axes:
                s = "same" if torch.equal(x, y) else "DIFFERENT"
            else:
                f = x.flip(axes[0])
                if k == "x_dna":
                    f = torch.where(f < 4, 3 - f, f)
                if torch.equal(y, f):
                    s = "flipped" if not torch.equal(x, f) else "flipped (window is its own reverse)"
                elif torch.equal(y, x):
                    s = "NOT FLIPPED"
                else:
                    s = "DIFFERENT"
            status.setdefault(k, set()).add(f"{s} {tuple(x.shape)}")
    for k in sorted(status):
        line = "; ".join(sorted(status[k]))
        bad += ("NOT FLIPPED" in line) or ("DIFFERENT" in line)
        print(f"{k:16s} {line}")
    print(f"windows {a.n}; keys {len(status)}; misaligned or different keys {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
