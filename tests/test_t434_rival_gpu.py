"""t434 C11g: Avocado and eDICE on one GPU for the ICC board (decision D25).

Pins: the GPU path trains on the same panels as the CPU paths (C11's avocado panel dir, C12's
eDICE panel files linked, never rebuilt), so no validation value on a scored region enters
training; the eDICE GPU trainer re-runs the CPU fairness guard before any step and refuses a
validation column or an item target; its checkpoint is the CPU format (`run_icc._load_model` and
`predict` read it) and resumes; the launcher asks the one permitted MIG slice."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
for _p in (REPO, REPO / "tools", REPO / "competitors" / "edice", REPO / "competitors" / "edice" / "icc"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import gpu as G  # noqa: E402  competitors/edice/icc/gpu.py
import run_icc as RI  # noqa: E402
from edice_torch.train import Config  # noqa: E402

TINY = Config(embed_dim=8, n_attn_heads=2, intermediate_fc_dim=8, decoder_hidden=16,
              batch_size=32)
LAUNCHER = REPO / "slurm" / "t434" / "rival_gpu.sh"
GRES = "--gres=gpu:nvidia_h100_80gb_hbm3_1g.10gb:1"


def _work(tmp_path, n_bins=200, cols=(("c0", "A"), ("c0", "B"), ("c1", "A"), ("c1", "B"),
                                       ("c2", "A"), ("c2", "B"))):
    w = tmp_path / "w"
    w.mkdir()
    rng = np.random.default_rng(0)
    np.save(w / RI.PANEL_FILE, rng.random((n_bins, len(cols))).astype(np.float32))
    tracks = [{"mid": f"m{i}", "cell": c, "assay": a, "depth": 1.0} for i, (c, a) in enumerate(cols)]
    meta = {"tracks": tracks, "cells": sorted({c for c, _ in cols}),
            "assays": sorted({a for _, a in cols}), "rb": 50, "n_scored": 3, "ref_depth": 1.0,
            "positions": [["chr1", 0]] * (n_bins // 50), "n_bins": n_bins}
    (w / RI.META_FILE).write_text(json.dumps(meta))
    rows = {t["mid"]: {"in_eic": "train", "cell": t["cell"], "assay": t["assay"]} for t in tracks}
    return w, meta, rows


def test_guard_refuses_validation_column_and_target(tmp_path):
    w, meta, rows = _work(tmp_path)
    G.guard(w, rows, ["v0"])                                    # all training columns: passes
    rows["m2"]["in_eic"] = "val"
    with pytest.raises(ValueError, match="training libraries"):
        G.guard(w, rows, ["v0"])
    rows["m2"]["in_eic"] = "train"
    with pytest.raises(ValueError, match="item targets"):
        G.guard(w, rows, ["m3"])


def test_main_guards_before_any_step(tmp_path, monkeypatch):
    w, meta, rows = _work(tmp_path)
    rows["m0"]["in_eic"] = "val"
    monkeypatch.setattr(G, "_rows_targets", lambda run, ev: (rows, []))
    called = []
    monkeypatch.setattr(G, "train_gpu", lambda *a, **k: called.append(1))
    with pytest.raises(ValueError):
        G.main(["train", "--run", "r", "--evalset", "e", "--work", str(w), "--steps", "5"])
    assert not called and not (w / RI.CKPT_FILE).exists()


def test_train_checkpoint_is_cpu_format_and_resumes(tmp_path):
    w, meta, rows = _work(tmp_path)
    spe = G.steps_per_epoch(200, TINY.batch_size)
    assert spe == 7
    d = G.train_gpu(w, 10, device="cpu", cfg=TINY, log_every=5)
    assert d["step"] == 10 and d["steps_per_epoch"] == spe and d["epochs"] == round(10 / spe, 4)
    model, st = RI._load_model(w)                      # the CPU predict path's loader
    assert st["step"] == 10 and st["n_targets"] == RI.n_targets_for(6)
    assert all(v.device.type == "cpu" for v in st["model"].values())
    d2 = G.train_gpu(w, 2 * spe, device="cpu", cfg=TINY, log_every=5)
    assert d2["steps_run"] == 2 * spe - 10 and d2["epochs"] == 2.0
    tc, ta = RI.target_ids(meta, {"t": {"cell": "c1", "assay": "B"}}, ["t"])
    vals = np.load(w / RI.PANEL_FILE)
    out = RI.predict_positions(model, vals, meta, tc, ta, [0], batch=16)
    assert out.shape == (1, 50, 1) and np.isfinite(out).all()


def _dry(*args, ledger=None):
    env = {**os.environ, "DRY_RUN": "1", "T434_C11G_LEDGER_DIR": str(ledger or "/nonexistent")}
    p = subprocess.run(["bash", str(LAUNCHER), *args], capture_output=True, text=True, env=env)
    assert p.returncode == 0, p.stderr
    return p.stderr


def test_launcher_uses_the_cpu_panels_and_the_permitted_slice():
    pa = _dry("probe", "avocado")
    ta = _dry("train", "avocado", "60", "20")
    pe = _dry("probe", "edice")
    te = _dry("train", "edice", "870400", "20")
    for cmd in (pa, ta, pe, te):
        assert GRES in cmd and "--cpus-per-task=1 " in cmd and "h100:1" not in cmd
        assert " panel " not in cmd and "icc.py probe" not in cmd   # no panel is rebuilt
    for cmd in (pa, ta):
        assert "--panel /scratch/mforooz/t434/rivals/avocado/panel " in cmd
    assert "--epochs 60 --max-hours 19.5" in ta
    for cmd, wd in ((pe, "probe"), (te, "work")):
        for f in ("panel.npy", "panel.json"):
            assert (f"ln -sfn /scratch/mforooz/t434/rivals/edice/work/{f} "
                    f"/scratch/mforooz/t434/rivals/gpu/edice/{wd}/{f}") in cmd
        assert "gpu.py" in cmd and "--run " in cmd and "--evalset " in cmd   # the guard runs
    for rv in ("avocado", "edice"):
        pr = _dry("predict", rv, "123")
        assert "--gres=none" in pr and "afterok:123" in pr
        assert f"--out /scratch/mforooz/t434/rivals/gpu/{rv}/pred" in pr
        st = _dry("store", rv)
        assert f"--pred /scratch/mforooz/t434/rivals/gpu/{rv}/pred" in st and "--gres=none" in st
        me = _dry("metrics", rv)
        assert f"ONION_PRED_STORE=/scratch/mforooz/t434/rivals/gpu/{rv}/store" in me
        for c in (pr, st, me):
            assert f"--job-name=t434_gpu_{rv}_" in c
