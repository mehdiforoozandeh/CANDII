#!/usr/bin/env python3
"""t434 C11: Avocado on the ICC board (plan I9). CPU only.

Avocado is a factorisation over (cell, assay, position): it holds genomic factors only at the
positions it was fitted on. So it is trained on the POSITION PANEL, i.e. the eval set's 256 scored
regions plus its 16 `fit_regions`, and it predicts there and nowhere else.

    python competitors/avocado/icc/icc.py panel --run RUN --evalset E --out PANEL
        The training matrix. Columns: the scorer's training base views (`ds.train_base` of the
        identity run, i.e. the tracks the Average is built from), one per (cell, assay); every
        column must be an `in_eic == train` row, else FairnessError. A validation or blind row is
        never read. Values: extension counts at the column's depth, rescaled to one reference depth
        (the median training depth), so one factorisation serves libraries of every depth.
        Rows: the regions packed onto one compact axis by the rule of
        `competitors/avocado/index.py::region_layout` (each region starts a whole number of 5 kbp
        cells from its own first bin; no coarse factor is shared by two regions).
        Writes PANEL/{regions.npy, tracks.csv, regions_layout.csv, regime.json, panel.json}.
    python competitors/avocado/icc/icc.py train --panel PANEL --out CKPT [--epochs N]
        [--max-hours H] [--smoke-steps N] [--log LOG]
        `competitors/avocado/train.py --mode shared --positions` on the panel (the vendored model,
        objective and optimiser, untouched). No checkpoint selection: selection would score
        validation libraries, which the ICC board scores (the last epoch is kept).
    python competitors/avocado/icc/icc.py probe --run RUN --evalset E --panel PANEL --out CKPT
        panel, then train with --smoke-steps (writes no checkpoint; prints steps/s).
    python competitors/avocado/icc/icc.py predict --run RUN --evalset E --panel PANEL --ckpt CKPT
        --out PRED
        For every item target of the scoring (`rival_store._item_targets`), Avocado's forward at
        (target cell, target assay) over the panel (`predict.write_predictions`: sinh, clip at 0),
        rescaled from the reference depth to the target's own C' depth, the rule of the Average
        (`rival_store`, `onion_eval.baselines.PositionAverage`). Writes PRED/<target>.npz with
        `mu` [256 x region_bins], `mu_fit` [16 x region_bins], `assay`: the input of
        `python -m tools.t434.rival_store prepare`.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AVO = HERE.parent
REPO = AVO.parents[1]
for p in (str(AVO / "vendor"), str(AVO), str(REPO / "tools"), str(REPO / "src")):
    if p not in sys.path:
        sys.path.insert(0, p)

from index import FairnessError, read_layout, write_layout, write_tracks   # noqa: E402

G5K_STRIDE = 200            # vendor/avocado.py: the 5 kbp factor grid, in 25 bp bins
TRAIN_SPLIT = "train"
MATRIX_STEM = "regions"     # train.py loads <data-root>/<chrom>.npy; --chrom regions


def _log(*m):
    print(time.strftime("%H:%M:%S"), *m, flush=True)


# ------------------------------------------------------------------------------------ pure parts

def panel_columns(train_base: dict, rows: dict) -> list:
    """[(cell, assay, measurement id)] in (cell, assay) order. Raises FairnessError on any column
    whose row is not a training library: no validation or blind value may enter the matrix."""
    cols, bad = [], []
    for (cell, assay), m in sorted(train_base.items()):
        if rows[m].get("in_eic") != TRAIN_SPLIT:
            bad.append((m, rows[m].get("in_eic")))
        cols.append((str(cell), str(assay), m))
    if bad:
        raise FairnessError(f"training columns that are not {TRAIN_SPLIT} libraries: {bad[:5]}")
    if not cols:
        raise FairnessError("no training columns")
    return cols


def pack(regions: list, rb: int, stride: int = G5K_STRIDE):
    """[(chrom, first_bin, end_bin, slot0)], n_slots: `index.region_layout`'s packing applied to
    the eval set's regions in their own order (scored regions, then fit regions)."""
    spans, slot = [], 0
    for c, a in regions:
        a = int(a)
        b = a + int(rb)
        slot0 = slot + ((a - slot) % stride)
        spans.append((str(c), a, b, int(slot0)))
        slot = -(-(slot0 + (b - a)) // stride) * stride
    n_slots = max(s0 + (b - a) for _, a, b, s0 in spans)
    return spans, int(n_slots)


def build_matrix(cols, spans, n_slots, read, depth_of, ref_depth) -> np.ndarray:
    """[n_slots x n_cols] float32: counts x ref_depth / depth of the column; alignment slots 0.
    `read(mid, chrom, start, n)` -> counts; it is called for the columns' ids only."""
    Y = np.zeros((n_slots, len(cols)), np.float32)
    for j, (_, _, m) in enumerate(cols):
        f = float(ref_depth) / float(depth_of(m))
        for c, a, b, s0 in spans:
            Y[s0:s0 + (b - a), j] = np.asarray(read(m, c, a, b - a), np.float64) * f
    return Y


def split_slots(signal: np.ndarray, spans, n_regions: int, rb: int):
    """A forward over the compact axis -> (mu [n_regions x rb], mu_fit [rest x rb])."""
    blocks = np.stack([signal[s0:s0 + (b - a)] for _, a, b, s0 in spans])
    if blocks.shape[1] != rb:
        raise ValueError(f"span length {blocks.shape[1]} != region_bins {rb}")
    return blocks[:n_regions], blocks[n_regions:]


def to_target_depth(x: np.ndarray, target_depth: float, ref_depth: float) -> np.ndarray:
    return np.asarray(x, np.float64) * (float(target_depth) / float(ref_depth))


# ------------------------------------------------------------------------------------ scorer side

def _scorer(run, evalset):
    from t434 import rival_store as RS
    return RS._scorers(run, evalset, _log)["model"]


def _depth(sc, row) -> float:
    return 2.0 ** float(np.asarray(sc._encoder_depth(row))[0])


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def panel(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc panel")
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    out = Path(a.out)
    if (out / "panel.json").is_file():
        _log(f"panel: skip, {out / 'panel.json'} exists")
        return 0
    out.mkdir(parents=True, exist_ok=True)
    sc = _scorer(a.run, a.evalset)
    rows = sc.ds.rows
    cols = panel_columns(sc.ds.train_base, rows)
    regs = list(sc.regions) + list(sc.fit_regions)
    if sc.fit_on != "fit_regions":
        raise ValueError("the eval set has no fit_regions: the dispersion fit needs them")
    spans, n_slots = pack(regs, sc.rb)
    depth = {m: _depth(sc, rows[m]) for _, _, m in cols}
    ref = float(np.median(list(depth.values())))
    t0 = time.time()
    Y = build_matrix(cols, spans, n_slots, lambda m, c, s, n: sc.ds.read(m, c, int(s), n, "counts"),
                     depth.get, ref)
    _log(f"panel: {n_slots} slots x {len(cols)} columns read in {time.time() - t0:.0f} s")
    cells = sorted({c for c, _, _ in cols})
    assays = sorted({x for _, x, _ in cols})
    regime = {"_comment": "t434 C11: index space of Avocado on the ICC position panel "
                          "(competitors/avocado/icc/icc.py); no eval pairs: a target's cell is a "
                          "training cell by its own id",
              "biosamples": {"train": cells}, "assays": assays, "eval_pairs": []}
    (out / "regime.json").write_text(json.dumps(regime, indent=1) + "\n", encoding="utf-8")
    write_tracks(out / "tracks.csv", [(c, x) for c, x, _ in cols], regime)
    write_layout(out / "regions_layout.csv", spans, n_slots)
    tmp = out / f"{MATRIX_STEM}.tmp.npy"
    np.save(tmp, Y)
    os.replace(tmp, out / f"{MATRIX_STEM}.npy")
    from onion_eval import score as S
    doc = {"run": str(Path(a.run).resolve()), "evalset": str(Path(a.evalset).resolve()),
           "evalset_sha256": S.sha256_file(sc.evalset_path), "tables_sha256": sc.tables_sha256,
           "region_bins": sc.rb, "n_regions": len(sc.regions), "n_fit_regions": len(sc.fit_regions),
           "n_slots": n_slots, "n_trained_slots": int(sum(b - a for _, a, b, _ in spans)),
           "n_columns": len(cols), "n_cells": len(cells), "n_assays": len(assays),
           "split_of_every_column": TRAIN_SPLIT, "ref_depth": ref,
           "value": "extension counts x ref_depth / 2**log2_depth(C') of the column",
           "columns": [[c, x, m, depth[m]] for c, x, m in cols],
           "regions_npy_sha256": _sha256(out / f"{MATRIX_STEM}.npy"),
           "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    (out / "panel.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    _log(f"panel: {out}")
    return 0


def _train_argv(a) -> list:
    p = Path(a.panel)
    argv = ["--regime", str(p / "regime.json"), "--chrom", MATRIX_STEM, "--mode", "shared",
            "--data-root", str(p), "--positions", str(p / "regions_layout.csv"), "--out", a.out,
            "--epochs", str(a.epochs), "--max-hours", str(a.max_hours),
            "--eval-every", str(a.eval_every), "--seed", str(a.seed)]
    if a.log:
        argv += ["--log", a.log]
    if a.smoke_steps:
        argv += ["--smoke-steps", str(a.smoke_steps)]
    return argv


def _train_parser(prog):
    ap = argparse.ArgumentParser(prog=prog)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--epochs", type=int, default=60)
    ap.add_argument("--max-hours", type=float, default=11.0)
    ap.add_argument("--eval-every", type=int, default=500)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--smoke-steps", type=int, default=0)
    ap.add_argument("--log", default=None)
    return ap


def train(argv=None) -> int:
    a = _train_parser("icc train").parse_args(argv)
    import train as AT                     # competitors/avocado/train.py, unchanged
    return AT.main(_train_argv(a))


def probe(argv=None) -> int:
    ap = _train_parser("icc probe")
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    a = ap.parse_args(argv)
    if not a.smoke_steps:
        ap.error("probe needs --smoke-steps")
    panel(["--run", a.run, "--evalset", a.evalset, "--out", a.panel])
    import train as AT
    return AT.main(_train_argv(a))


class _Target:
    """The one attribute `predict.write_predictions` reads of an expected track's first element."""
    def __init__(self, cell):
        self.target_biosample = cell


def predict(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc predict")
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--batch-positions", type=int, default=2048)
    a = ap.parse_args(argv)
    import torch
    from avocado import Avocado
    from index import assay_index, cell_index, load_regime
    from predict import write_predictions                # competitors/avocado/predict.py
    from onion_eval import predict_store as P
    from onion_eval import score as S
    from t434 import rival_store as RS
    pdir, out = Path(a.panel), Path(a.out)
    doc = json.loads((pdir / "panel.json").read_text(encoding="utf-8"))
    sc = _scorer(a.run, a.evalset)
    if doc["evalset_sha256"] != S.sha256_file(sc.evalset_path):
        raise ValueError(f"{pdir}: built on another eval set")
    regime = load_regime(pdir / "regime.json")
    cells, cix = cell_index(regime)
    assays, aix = assay_index(regime)
    spans, n_slots = read_layout(pdir / "regions_layout.csv")
    ck = torch.load(a.ckpt, map_location="cpu", weights_only=False)
    if ck["cells"] != cells or ck["assays"] != assays or int(ck["n_bins"]) != n_slots:
        raise ValueError("checkpoint index space differs from the panel's")
    model = Avocado(len(cells), len(assays), n_slots)
    model.load_state_dict(ck["model"], strict=True)
    jobs = RS._item_targets(P.requests(sc))
    todo, missing = {}, []
    for t in sorted(jobs):
        if (out / f"{t}.npz").is_file():
            continue
        row = sc._row(t)
        if row["cell"] not in cix or row["assay"] not in aix:
            missing.append((t, row["cell"], row["assay"]))
            continue
        todo[t] = (_Target(row["cell"]), row["assay"])
    if missing:
        raise ValueError(f"targets outside Avocado's index space (no training track of the cell "
                         f"or the assay): {missing[:5]}")
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / "_avocado_root"
    t0 = time.time()
    if todo:
        sig = write_predictions(model, expected=todo, cix=cix, aix=aix, chrom=MATRIX_STEM,
                                n_bins=n_slots, root=tmp, device=torch.device("cpu"),
                                batch_positions=a.batch_positions)
        _log(f"predict: {len(todo)} targets x {n_slots} slots in {time.time() - t0:.0f} s")
        for i, t in enumerate(sorted(todo)):
            row = sc._row(t)
            mu, mu_fit = split_slots(sig[i], spans, len(sc.regions), sc.rb)
            dt = _depth(sc, row)
            RS._write_npz(out / f"{t}.npz",
                          mu=to_target_depth(mu, dt, doc["ref_depth"]).astype(np.float32),
                          mu_fit=to_target_depth(mu_fit, dt, doc["ref_depth"]).astype(np.float32),
                          assay=np.array(row["assay"]))
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)
    (out / "PREDICT.json").write_text(json.dumps(
        {"ckpt": str(Path(a.ckpt).resolve()), "ckpt_sha256": _sha256(Path(a.ckpt)),
         "panel": str(pdir.resolve()), "n_targets": len(jobs), "ref_depth": doc["ref_depth"],
         "rule": "sinh(forward) clipped at 0, x depth(C' of the target) / ref_depth",
         "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, indent=1) + "\n",
        encoding="utf-8")
    _log(f"predict: {len(jobs)} targets in {out}")
    return 0


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    cmds = {"panel": panel, "train": train, "probe": probe, "predict": predict}
    if not argv or argv[0] not in cmds:
        print(f"usage: icc.py {{{','.join(cmds)}}} ...", file=sys.stderr)
        return 2
    return cmds[argv[0]](argv[1:])


if __name__ == "__main__":
    sys.exit(main())
