#!/usr/bin/env python
"""Synthetic-libraries lead (t434): which input lets the anonymous-target model recognise a
library that it fitted? Forward passes of that model on fitted and left-out training libraries,
same windows, with the INPUT-side covariates changed through the model's own drop path:
  own          as trained (output identity removed)
  in_ids       the six identity covariates of every input track read "unknown"
  in_all       every covariate of every input track neutral
A key shows as a loss on fitted libraries that left-out libraries do not have.

    python input_key.py --calib-code DIR --run R --evalset EV --libs L --tables T --task i
                        --n-tasks k --n-regions 24 --out D --threads T
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


def main() -> int:
    ap = argparse.ArgumentParser()
    for k in ("calib-code", "run", "evalset", "libs", "tables", "out"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--n-tasks", type=int, default=1)
    ap.add_argument("--n-regions", type=int, default=24)
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--batch", type=int, default=8)
    a = ap.parse_args()
    sys.path.insert(0, a.calib_code)
    import calib_head as CH
    import torch
    from minicandi.contract import META_COLUMNS
    fz = CH.Frozen(a.run, a.evalset, a.threads, a.tables)
    model, C = fz.model, fz.C
    cat = tuple(i for i, c in enumerate(META_COLUMNS) if c.endswith("_id"))
    allc = tuple(range(len(META_COLUMNS)))
    base = model.cov_drop["drop"]
    assert base == ((), cat), base
    variants = {"own": ((), cat), "in_ids": (cat, cat), "in_all": (allc, cat)}
    sub = [l for l in CH.read_libs(a.libs) if l["step1"] == "1" and l["role"] in ("fold", "train")]
    regs = CH.eval_regions(fz.ev)
    regs = regs[:: max(1, len(regs) // a.n_regions)][: a.n_regions]
    tiles = [(c, s + k * fz.L) for c, s in regs for k in range(fz.rb // fz.L)
             if s + (k + 1) * fz.L <= fz.ds.n_bins.get(c, 0)]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    G = CH.PIT_GRID
    for task in range(a.task, a.task + a.n_tasks):
        if task >= len(sub) or (out / f"key_{task}.json").exists():
            continue
        lib = sub[task]
        t = C.TRACK_INDEX[lib["assay"]]
        Y, P = [], {v: ([], []) for v in variants}
        for b0 in range(0, len(tiles), a.batch):
            wins = [fz.ds.window(c, s, fz.inputs_of(lib), [lib["target"]], target_file="pr2")
                    for c, s in tiles[b0:b0 + a.batch]]
            Y.append(np.stack([w["y_counts"][:, t].numpy() for w in wins]).astype(np.float64).reshape(-1))
            for v, d in variants.items():
                model.cov_drop = {"drop": d}
                with torch.no_grad():
                    o = model(C.collate(wins))
                P[v][0].append(o["mu"][:, :, t].double().numpy().reshape(-1))
                P[v][1].append(o["n"][:, :, t].double().numpy().reshape(-1))
            model.cov_drop = {"drop": base}
        y = np.concatenate(Y)
        vy = max(float(y.var()), 1e-12)
        rs = np.random.default_rng([438, task])
        si = rs.choice(y.shape[0], min(120000, y.shape[0]), replace=False)
        res = {"target": lib["target"], "assay": lib["assay"], "cell": lib["cell"],
               "role": lib["role"], "group": CH.mark_group(lib["assay"]),
               "n_inputs": len(fz.inputs_of(lib))}
        for v in variants:
            mu, n = np.concatenate(P[v][0]), np.concatenate(P[v][1])
            Fy, Fm = CH.nb_cdf(y[si], n[si], mu[si]), CH.nb_cdf(y[si] - 1.0, n[si], mu[si])
            den = np.maximum(Fy - Fm, 1e-12)
            pit = np.array([np.clip((u - Fm) / den, 0, 1).mean() for u in G])
            res[v] = {"mse_over_var": float(((y - mu) ** 2).mean() / vy),
                      "pearson": float(np.corrcoef(y, mu)[0, 1]),
                      "nll": float(-np.log(np.maximum(Fy - Fm, 1e-300)).mean()),
                      "pit_dev": float(np.mean(np.abs(pit - G)))}
        (out / f"key_{task}.json").write_text(json.dumps(res))
        print(f"[key] {task} {lib['target']} {lib['role']} "
              + " ".join(f"{v} {res[v]['mse_over_var']:.3f}" for v in variants), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
