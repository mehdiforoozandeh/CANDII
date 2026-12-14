"""t434 C11g: eDICE training on one GPU, for the ICC board (plan I9, decision D25).

`run_icc.py train` pins the CPU. This file is its GPU twin and nothing more: the same panel
(`run_icc.py panel` of the CPU run; slurm/t434/rival_gpu.sh symlinks its panel.npy and
panel.json into W, never rebuilds them), the same model, optimiser,
masking rate, sampler and seed, and the same checkpoint format, so `run_icc.py predict` (CPU,
unchanged) reads the result. Before any step it re-runs `run_icc.check_tracks` against the scorer's
rows: every panel column is a training library and none is an item target, so no validation value,
on a scored region or elsewhere, enters training.

    python competitors/edice/icc/gpu.py probe --run RUN --evalset E --work W --steps 300
    python competitors/edice/icc/gpu.py train --run RUN --evalset E --work W --steps S

`probe` trains `--steps` steps from scratch in W (a throwaway dir) and writes W/gpu_probe.json
(s/step, steps per epoch). `train` trains or resumes W/ckpt.pt to S steps. One epoch is one pass
of `TrainSampler` over the panel's bins: ceil(n_bins / batch) steps.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import run_icc as RI                                   # noqa: E402  (sets the repo paths)

PROBE_GPU = "gpu_probe.json"


def steps_per_epoch(n_bins: int, batch: int) -> int:
    return math.ceil(n_bins / batch)


def guard(work, rows, targets) -> dict:
    """The fairness guard of the CPU path, re-run on the panel this job trains on."""
    meta = json.loads((Path(work) / RI.META_FILE).read_text())
    RI.check_tracks([t["mid"] for t in meta["tracks"]], rows, targets)
    return meta


def train_gpu(work, steps, device=None, cfg=None, save_every=5000, log_every=1000) -> dict:
    """`run_icc.train_cmd` on `device` (cuda when there is one). Same checkpoint format."""
    import torch
    from edice_torch.data import TrainSampler
    from edice_torch.train import Config, _to_device, build_model
    cfg = cfg or Config()
    dev = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))
    work = Path(work)
    meta = json.loads((work / RI.META_FILE).read_text())
    vals = np.load(work / RI.PANEL_FILE)
    cids, aids = RI._ids(meta)
    k = RI.n_targets_for(len(cids))
    torch.manual_seed(cfg.seed)
    model = build_model(len(meta["cells"]), len(meta["assays"]), cfg).to(dev)
    opt = torch.optim.Adam(model.parameters(), lr=cfg.lr)
    step = 0
    ck = work / RI.CKPT_FILE
    if ck.is_file():
        st = torch.load(ck, map_location=dev, weights_only=False)
        model.load_state_dict(st["model"])
        opt.load_state_dict(st["opt"])
        step = int(st["step"])
        RI._log(f"train: resumed at step {step}")
    RI._threads()

    def save():
        tmp = work / (RI.CKPT_FILE + ".tmp")
        torch.save({"model": {n: v.cpu() for n, v in model.state_dict().items()},
                    "opt": opt.state_dict(), "step": step, "n_targets": k, "config": vars(cfg),
                    "cells": meta["cells"], "assays": meta["assays"], "device": str(dev)}, tmp)
        os.replace(tmp, ck)

    spe = steps_per_epoch(vals.shape[0], cfg.batch_size)
    t0, s0, tot, cnt = time.time(), step, 0.0, 0
    logf = open(work / "train_log.jsonl", "a")
    while step < steps:
        sampler = TrainSampler(vals, cids, aids, n_targets=k, batch_size=cfg.batch_size,
                               rng=np.random.default_rng([cfg.seed, step]))
        model.train()
        for batch in sampler:
            tensors, truth = _to_device(batch, dev)
            loss = torch.nn.functional.mse_loss(model(*tensors), truth)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
            step += 1
            tot += float(loss)
            cnt += 1
            if step % log_every == 0 or step == steps:
                row = {"step": step, "epoch": round(step / spe, 4), "train_mse": tot / cnt,
                       "s_per_step": round((time.time() - t0) / (step - s0), 5)}
                logf.write(json.dumps(row) + "\n")
                logf.flush()
                RI._log(f"train: step {step}/{steps} (epoch {step / spe:.3f}) mse {tot / cnt:.5f} "
                        f"{row['s_per_step']} s/step")
                tot, cnt = 0.0, 0
            if step % save_every == 0:
                save()
            if step >= steps:
                break
    save()
    logf.close()
    secs = time.time() - t0
    return {"steps_run": step - s0, "step": step, "epochs": round(step / spe, 4),
            "steps_per_epoch": spe, "seconds": round(secs, 1),
            "s_per_step": round(secs / max(step - s0, 1), 5), "device": str(dev),
            "gpu": (torch.cuda.get_device_name(dev) if dev.type == "cuda" else ""),
            "n_targets": k, "n_tracks": int(len(cids)), "batch": cfg.batch_size}


def _rows_targets(run, evalset):
    sc = RI._scorer(run, evalset)
    return sc.ds.rows, RI.pred_targets(sc)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="gpu.py")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("probe", "train"):
        sp = sub.add_parser(name)
        sp.add_argument("--run", required=True)
        sp.add_argument("--evalset", required=True)
        sp.add_argument("--work", required=True)
        sp.add_argument("--steps", type=int, required=True)
    a = ap.parse_args(argv)
    rows, targets = _rows_targets(a.run, a.evalset)
    guard(a.work, rows, targets)
    if a.cmd == "probe":
        if (Path(a.work) / RI.CKPT_FILE).is_file():
            raise SystemExit(f"{a.work}: a probe starts from scratch; remove {RI.CKPT_FILE}")
        doc = train_gpu(a.work, a.steps, log_every=50, save_every=10 ** 9)
        (Path(a.work) / PROBE_GPU).write_text(json.dumps(doc, indent=1) + "\n")
        RI._log("probe: " + json.dumps(doc))
    else:
        RI._log("train: " + json.dumps(train_gpu(a.work, a.steps)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
