"""t434 C12: eDICE on the ICC board (plan I9), CPU only.

eDICE (`competitors/edice/edice_torch`, reused unchanged) is trained on the position panel of the
ICC eval set and predicts one mean count track per item target of the scorer. The prediction files
go to `tools/t434/rival_store.py` (`prepare`), which fits one NB size per assay on the validation
libraries' fit_regions and builds the store the metric phase scores.

    python competitors/edice/icc/run_icc.py panel   --run RUN --evalset E --work W [--workers N]
    python competitors/edice/icc/run_icc.py probe   --run RUN --evalset E --work W --steps 1000
    python competitors/edice/icc/run_icc.py train   --work W --steps S
    python competitors/edice/icc/run_icc.py predict --run RUN --evalset E --work W --out PRED

Panel. Columns: the scorer's training base views (`ds.train_base`, one measurement per
(cell, assay), every row `in_eic == "train"`). Rows: every 25 bp bin of the eval set's scored
`regions`, then of its `fit_regions` (the position panel of the plan's glossary), region by
region. Value: arcsinh(count x REF / depth), depth = 2**log2_depth of the row's C' (the scorer's
`_encoder_depth`, as the position average scales), REF the median depth of the panel's columns.
`build_panel` refuses a column that is not a training library and any column that is an item
target, so no validation value, on a scored region or elsewhere, enters training or the supports.

Training. The paper's model and optimiser (`edice_torch.train.Config` defaults: embed 256, 4
heads, decoder 2 x 2048, Adam 3e-4, batch 256 bins, MSE in arcsinh space). Targets per bin: the
paper's rate, round(N x 120 / 1032) of the N panel columns (the PI's EIC ruling of 2026-08-25).
The length is a step count fitted to the chunk's CPU cap from the probe's measured rate (the
paper's 50 epochs do not fit); final weights, no selection. `W/ckpt.pt` is written every
`--save-every` steps, so a killed job resumes.

Prediction. Supports: every panel column at the bin. Targets: the (cell, assay) of each item
target of the scorer (`rival_store._item_targets`) and each imputation and control job target.
mu = sinh(max(pred, 0)) x depth_target / REF, the target's own C' depth. Written as
`PRED/<target>.npz` (`mu` [regions x bins], `mu_fit` [fit_regions x bins], `assay`), the format
`rival_store` reads.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Callable, Dict, List, Sequence, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
for _p in (REPO, REPO / "tools", HERE.parent):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

ROADMAP_RATE = (120, 1032)          # targets per bin over tracks in the paper (Roadmap)
PANEL_FILE, META_FILE, CKPT_FILE, PROBE_FILE = "panel.npy", "panel.json", "ckpt.pt", "probe.json"


def _log(*m):
    print(time.strftime("%H:%M:%S"), *m, flush=True)


# ------------------------------------------------------------------------------- pure parts

def n_targets_for(n_tracks: int) -> int:
    """The paper's masking rate on a panel of `n_tracks` columns (at least 1, leaves a support)."""
    k = int(round(n_tracks * ROADMAP_RATE[0] / ROADMAP_RATE[1]))
    return max(1, min(k, n_tracks - 1))


def to_x(counts, depth: float, ref: float) -> np.ndarray:
    return np.arcsinh(np.asarray(counts, np.float64) * (ref / depth)).astype(np.float32)


def to_mu(x, depth: float, ref: float) -> np.ndarray:
    return (np.sinh(np.maximum(np.asarray(x, np.float64), 0.0)) * (depth / ref)).astype(np.float32)


def check_tracks(tracks: Sequence[str], rows: Dict[str, dict], targets: Sequence[str]) -> None:
    """The fairness guard: every column a training library, none an item target."""
    bad = sorted(m for m in tracks if rows[m].get("in_eic") != "train")
    if bad:
        raise ValueError(f"panel columns must be training libraries (in_eic == train); not: {bad[:5]}")
    hit = sorted(set(tracks) & set(targets))
    if hit:
        raise ValueError(f"panel columns include item targets: {hit[:5]}")


def build_panel(tracks: Sequence[str], rows: Dict[str, dict], targets: Sequence[str],
                positions: Sequence[Tuple[str, int]], rb: int,
                read: Callable[[str, str, int], np.ndarray], depth: Dict[str, float],
                ref: float, workers: int = 1, log=_log) -> np.ndarray:
    """float32 [len(positions) * rb, len(tracks)]; `read(mid, chrom, start)` -> counts [rb]. Reads
    only the columns in `tracks`, after `check_tracks`."""
    check_tracks(tracks, rows, targets)
    tracks = list(tracks)
    out = np.empty((len(positions) * rb, len(tracks)), np.float32)

    def block(p):
        c, s = positions[p]
        b = np.empty((rb, len(tracks)), np.float32)
        for j, m in enumerate(tracks):
            y = np.asarray(read(m, c, int(s)))
            if y.shape != (rb,):
                raise ValueError(f"{m} {c}:{s}: read {y.shape}, want ({rb},)")
            b[:, j] = to_x(y, depth[m], ref)
        return b

    t0 = time.time()
    if workers <= 1:
        for p in range(len(positions)):
            out[p * rb:(p + 1) * rb] = block(p)
        return out
    global _BLOCK
    _BLOCK = block                      # read by the forked workers
    import multiprocessing as mp
    with mp.get_context("fork").Pool(workers) as pool:
        for k, (p, b) in enumerate(pool.imap_unordered(_block_task, range(len(positions)))):
            out[p * rb:(p + 1) * rb] = b
            if (k + 1) % 16 == 0:
                log(f"panel: {k + 1}/{len(positions)} positions ({time.time() - t0:.0f} s)")
    return out


_BLOCK = None          # the forked workers' block function (set before the pool forks)


def _block_task(p):
    return p, _BLOCK(p)


# ------------------------------------------------------------------------------- scorer side

def _scorer(run, evalset):
    from tools.t434 import rival_store as RS
    return RS._scorers(run, evalset, _log)["model"]


def pred_targets(sc) -> List[str]:
    """Every target a rival store needs a prediction for: the item targets of the request list
    and the imputation and control job targets (rival_store fit-dispersion reads both)."""
    from onion_eval import predict_store as P
    from tools.t434 import rival_store as RS
    imp, _, _, ctl = sc.jobs()
    return sorted(set(RS._item_targets(P.requests(sc))) | {j["target"] for j in imp + ctl})


def _depth(sc, row) -> float:
    return float(2.0 ** float(np.asarray(sc._encoder_depth(row)).reshape(-1)[0]))


def panel_cmd(run, evalset, work, workers=1) -> dict:
    work = Path(work)
    meta_p = work / META_FILE
    if meta_p.is_file() and (work / PANEL_FILE).is_file():
        _log(f"panel: exists in {work}")
        return json.loads(meta_p.read_text())
    from onion_eval import score as S
    sc = _scorer(run, evalset)
    rows = sc.ds.rows
    tracks = [m for _, m in sorted(sc.ds.train_base.items())]
    targets = pred_targets(sc)
    depth = {m: _depth(sc, rows[m]) for m in tracks}
    ref = float(np.median(list(depth.values())))
    positions = [(c, int(s)) for c, s in list(sc.regions) + list(sc.fit_regions)]
    rb = sc.rb
    t0 = time.time()
    vals = build_panel(tracks, rows, targets, positions, rb,
                       lambda m, c, s: sc._ds_read(m, c, s, rb, "counts"), depth, ref,
                       workers=workers)
    secs = time.time() - t0
    work.mkdir(parents=True, exist_ok=True)
    tmp = work / (PANEL_FILE + ".tmp.npy")
    np.save(tmp, vals)
    os.replace(tmp, work / PANEL_FILE)
    cells = sorted({rows[m]["cell"] for m in tracks})
    assays = sorted({rows[m]["assay"] for m in tracks})
    meta = {"run": str(run), "evalset": str(evalset), "evalset_sha256": S.sha256_file(sc.evalset_path),
            "tables_sha256": sc.tables_sha256, "rb": rb, "n_scored": len(sc.regions),
            "positions": [[c, s] for c, s in positions], "ref_depth": ref,
            "tracks": [{"mid": m, "cell": rows[m]["cell"], "assay": rows[m]["assay"],
                        "depth": depth[m]} for m in tracks],
            "cells": cells, "assays": assays, "n_bins": int(vals.shape[0]),
            "panel_seconds": round(secs, 1), "nonfinite": int((~np.isfinite(vals)).sum())}
    meta_p.write_text(json.dumps(meta, indent=1) + "\n")
    _log(f"panel: {vals.shape[0]} bins x {len(tracks)} training columns ({len(cells)} cells, "
         f"{len(assays)} assays), {secs:.0f} s -> {work}")
    return meta


# ------------------------------------------------------------------------------- model side

def _ids(meta) -> Tuple[np.ndarray, np.ndarray]:
    c2i = {c: i for i, c in enumerate(meta["cells"])}
    a2i = {a: i for i, a in enumerate(meta["assays"])}
    return (np.array([c2i[t["cell"]] for t in meta["tracks"]], np.int64),
            np.array([a2i[t["assay"]] for t in meta["tracks"]], np.int64))


def _threads(n=None):
    import torch
    n = int(n or os.environ.get("SLURM_CPUS_PER_TASK") or os.cpu_count() or 1)
    torch.set_num_threads(n)
    return n


def train_cmd(work, steps, cfg=None, save_every=1000, log_every=100) -> dict:
    """Train (or resume) to `steps` optimiser steps. Returns the run's timing."""
    import torch
    from edice_torch.data import TrainSampler
    from edice_torch.train import Config, _to_device, build_model
    cfg = cfg or Config()
    work = Path(work)
    meta = json.loads((work / META_FILE).read_text())
    vals = np.load(work / PANEL_FILE)
    cids, aids = _ids(meta)
    k = n_targets_for(len(cids))
    torch.manual_seed(cfg.seed)
    model = build_model(len(meta["cells"]), len(meta["assays"]), cfg)
    opt = torch.optim.Adam(model.parameters(), lr=cfg.lr)
    step = 0
    ck = work / CKPT_FILE
    if ck.is_file():
        st = torch.load(ck, map_location="cpu", weights_only=False)
        model.load_state_dict(st["model"])
        opt.load_state_dict(st["opt"])
        step = int(st["step"])
        _log(f"train: resumed at step {step}")
    nthr = _threads()
    dev = torch.device("cpu")

    def save():
        tmp = work / (CKPT_FILE + ".tmp")
        torch.save({"model": model.state_dict(), "opt": opt.state_dict(), "step": step,
                    "n_targets": k, "config": vars(cfg), "cells": meta["cells"],
                    "assays": meta["assays"]}, tmp)
        os.replace(tmp, ck)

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
                row = {"step": step, "train_mse": tot / cnt, "s_per_step":
                       round((time.time() - t0) / (step - s0), 4)}
                logf.write(json.dumps(row) + "\n")
                logf.flush()
                _log(f"train: step {step}/{steps} mse {tot / cnt:.5f} "
                     f"{row['s_per_step']} s/step")
                tot, cnt = 0.0, 0
            if step % save_every == 0:
                save()
            if step >= steps:
                break
    save()
    logf.close()
    secs = time.time() - t0
    return {"steps_run": step - s0, "step": step, "seconds": round(secs, 1),
            "s_per_step": round(secs / max(step - s0, 1), 4), "threads": nthr, "n_targets": k,
            "n_tracks": int(len(cids)), "params": int(sum(p.numel() for p in model.parameters()))}


def _load_model(work, cfg=None):
    import torch
    from edice_torch.train import Config, build_model
    st = torch.load(Path(work) / CKPT_FILE, map_location="cpu", weights_only=False)
    cfg = cfg or Config(**{k: v for k, v in st["config"].items() if k in Config.__dataclass_fields__})
    model = build_model(len(st["cells"]), len(st["assays"]), cfg)
    model.load_state_dict(st["model"])
    model.eval()
    return model, st


def target_ids(meta, rows, targets) -> Tuple[np.ndarray, np.ndarray]:
    c2i = {c: i for i, c in enumerate(meta["cells"])}
    a2i = {a: i for i, a in enumerate(meta["assays"])}
    miss = [t for t in targets if rows[t]["cell"] not in c2i or rows[t]["assay"] not in a2i]
    if miss:
        raise ValueError(f"targets whose cell or assay has no training column: {miss[:5]}")
    return (np.array([c2i[rows[t]["cell"]] for t in targets], np.int64),
            np.array([a2i[rows[t]["assay"]] for t in targets], np.int64))


def predict_positions(model, vals, meta, tc, ta, positions_idx, batch=512) -> np.ndarray:
    """arcsinh predictions [len(positions_idx), rb, n targets]; supports = all panel columns."""
    from edice_torch.data import FixedTargetSampler
    from edice_torch.train import predict
    import torch
    cids, aids = _ids(meta)
    rb = meta["rb"]
    out = np.empty((len(positions_idx), rb, len(tc)), np.float32)
    for i, p in enumerate(positions_idx):
        smp = FixedTargetSampler(np.array(vals[p * rb:(p + 1) * rb]), cids, aids, tc, ta,
                                 batch_size=batch)
        out[i] = predict(model, smp, torch.device("cpu"))
    return out


def predict_cmd(run, evalset, work, out, batch=512, sc=None) -> dict:
    work, out = Path(work), Path(out)
    meta = json.loads((work / META_FILE).read_text())
    sc = sc or _scorer(run, evalset)
    from onion_eval import score as S
    if meta["evalset_sha256"] != S.sha256_file(sc.evalset_path):
        raise ValueError("the panel was built on another eval set")
    rows = sc.ds.rows
    targets = pred_targets(sc)
    check_tracks([t["mid"] for t in meta["tracks"]], rows, targets)
    tc, ta = target_ids(meta, rows, targets)
    model, st = _load_model(work)
    _threads()
    vals = np.load(work / PANEL_FILE, mmap_mode="r")
    ns, rb, ref = meta["n_scored"], meta["rb"], meta["ref_depth"]
    npos = len(meta["positions"])
    t0 = time.time()
    x = np.empty((npos, rb, len(targets)), np.float32)
    for p in range(npos):
        x[p] = predict_positions(model, vals, meta, tc, ta, [p], batch)[0]
        if (p + 1) % 16 == 0:
            _log(f"predict: {p + 1}/{npos} positions ({time.time() - t0:.0f} s)")
    out.mkdir(parents=True, exist_ok=True)
    for k, t in enumerate(targets):
        d = _depth(sc, rows[t])
        mu = to_mu(x[:, :, k], d, ref)
        tmp = out / f"{t}.tmp.npz"
        np.savez(tmp, mu=mu[:ns], mu_fit=mu[ns:], assay=np.array(rows[t]["assay"]))
        os.replace(tmp, out / f"{t}.npz")
    doc = {"targets": len(targets), "positions": npos, "seconds": round(time.time() - t0, 1),
           "step": int(st["step"]), "ckpt_n_targets": st["n_targets"], "ref_depth": ref}
    (out / "PRED.json").write_text(json.dumps(doc, indent=1) + "\n")
    _log(f"predict: {len(targets)} targets x {npos} positions -> {out}")
    return doc


def probe_cmd(run, evalset, work, steps, workers=1) -> dict:
    """Panel, `steps` training steps, and one timed position of prediction -> W/probe.json."""
    work = Path(work)
    meta = panel_cmd(run, evalset, work, workers)
    tr = train_cmd(work, steps)
    sc = _scorer(run, evalset)
    targets = pred_targets(sc)
    tc, ta = target_ids(meta, sc.ds.rows, targets)
    model, _ = _load_model(work)
    vals = np.load(work / PANEL_FILE, mmap_mode="r")
    t0 = time.time()
    predict_positions(model, vals, meta, tc, ta, [0])
    sp = time.time() - t0
    doc = {**tr, "panel_seconds": meta["panel_seconds"], "n_bins": meta["n_bins"],
           "n_positions": len(meta["positions"]), "n_pred_targets": len(targets),
           "n_cells": len(meta["cells"]), "n_assays": len(meta["assays"]),
           "predict_s_per_position": round(sp, 1),
           "predict_seconds_projected": round(sp * len(meta["positions"]), 0),
           "nonfinite": meta["nonfinite"], "ref_depth": meta["ref_depth"]}
    (work / PROBE_FILE).write_text(json.dumps(doc, indent=1) + "\n")
    _log("probe: " + json.dumps(doc))
    return doc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_icc.py")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("panel", "probe", "train", "predict"):
        sp = sub.add_parser(name)
        sp.add_argument("--work", required=True)
        if name != "train":
            sp.add_argument("--run", required=True)
            sp.add_argument("--evalset", required=True)
        if name in ("panel", "probe"):
            sp.add_argument("--workers", type=int, default=1)
        if name in ("probe", "train"):
            sp.add_argument("--steps", type=int, required=True)
        if name == "predict":
            sp.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "panel":
        panel_cmd(a.run, a.evalset, a.work, a.workers)
    elif a.cmd == "probe":
        probe_cmd(a.run, a.evalset, a.work, a.steps, a.workers)
    elif a.cmd == "train":
        _log("train: " + json.dumps(train_cmd(a.work, a.steps)))
    else:
        predict_cmd(a.run, a.evalset, a.work, a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
