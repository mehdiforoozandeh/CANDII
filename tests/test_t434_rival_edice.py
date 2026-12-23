"""t434 C12: eDICE on the ICC board (competitors/edice/icc/run_icc.py), on synthetic tables.

Pins: the panel builder reads only training libraries, never an item target, so no validation
value (on a scored region or anywhere) enters training or the supports; the panel is the same with
forked workers; a tiny eDICE trains, resumes, and predicts one file per target in the format
`tools/t434/rival_store.py` reads, and the rival store builds from it; the masking rate is the
PI's 31 of 267; the launcher keeps the t434 cluster rules."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

REPO = Path(__file__).resolve().parents[1]
for _p in (REPO, REPO / "tools", REPO / "competitors" / "edice"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import registry as R  # noqa: E402
from minicandi.dataset import tables_sha256  # noqa: E402
from minicandi.synth import make_synthetic_tables  # noqa: E402
from onion_eval import evalset as E  # noqa: E402
from tools.t434 import rival_store as RS  # noqa: E402
from competitors.edice.icc import run_icc as I  # noqa: E402
from edice_torch.train import Config  # noqa: E402

VAL = ((0, "H3K4me3"), (1, "H3K4me3"), (3, "H3K27ac"), (6, "H3K27me3"), (7, "chipseq-control"))
L, RB = 64, 256
TINY = Config(embed_dim=8, n_attn_heads=2, intermediate_fc_dim=8, decoder_hidden=16,
              batch_size=32)
LAUNCHER = REPO / "slurm" / "t434" / "rival_edice.sh"


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    root = tmp_path_factory.mktemp("edice")
    t = make_synthetic_tables(root, n_cells=8, val_tracks=VAL, blind_tracks=())
    out = root / "eval" / "synth" / "evalset.json"
    ev = E.build(t, out, n_regions=2, n_fit_regions=1, region_bins=RB, seed=0)
    ev["correction_pairs"] = ev["correction_pairs"][:3]
    out.write_text(json.dumps(ev))
    cfg = {**json.loads((REPO / "tools/minicandi/configs/rung1/base.json").read_text()),
           "context_bins": L, "batch_size": 4}
    torch.manual_seed(1)
    m = R.build_model(cfg)
    run = root / "runs" / "rung1" / "seed0"
    run.mkdir(parents=True)
    torch.save({"state_dict": m.state_dict(), "config": cfg, "param_count": m.param_count(),
                "windows_seen": 0, "tables_sha256": tables_sha256(t), "git_sha": "test"},
               run / R.CKPT_NAME)
    return {"root": root, "evalset": out, "run": run}


def _recording_scorer(env, seen):
    sc = RS._scorers(env["run"], env["evalset"], lambda *a: None)["model"]
    raw = sc._ds_read

    def rec(m, *a, **k):
        seen.append(m)
        return raw(m, *a, **k)
    sc._ds_read = rec
    return sc


# ------------------------------------------------------------------------------ fairness

def test_build_panel_reads_no_validation_value():
    rows = {"tr1": {"in_eic": "train"}, "tr2": {"in_eic": "train"}, "va1": {"in_eic": "val"}}
    pos = [("chr1", 0), ("chr2", 10)]
    seen = []

    def read(m, c, s):
        seen.append(m)
        return np.full(4, 1e6 if rows[m]["in_eic"] != "train" else 3, np.int32)
    v = I.build_panel(["tr1", "tr2"], rows, ["va1"], pos, 4, read, {"tr1": 2.0, "tr2": 4.0}, 2.0)
    assert set(seen) == {"tr1", "tr2"}
    assert v.shape == (8, 2)
    np.testing.assert_allclose(v[:, 0], np.arcsinh(3.0), rtol=1e-6)
    np.testing.assert_allclose(v[:, 1], np.arcsinh(1.5), rtol=1e-6)
    with pytest.raises(ValueError, match="training libraries"):
        I.build_panel(["tr1", "va1"], rows, [], pos, 4, read, {}, 1.0)
    rows["tr3"] = {"in_eic": "train"}
    with pytest.raises(ValueError, match="item targets"):
        I.build_panel(["tr1", "tr3"], rows, ["tr3"], pos, 4, read, {}, 1.0)
    with pytest.raises(ValueError, match="training libraries"):
        I.check_tracks(["tr1"], {"tr1": {"in_eic": "blind"}}, [])


def test_panel_on_the_scorer_reads_only_training_base_views(env, tmp_path, monkeypatch):
    seen = []
    sc = _recording_scorer(env, seen)
    monkeypatch.setattr(I, "_scorer", lambda run, ev: sc)
    meta = I.panel_cmd(env["run"], env["evalset"], tmp_path / "w1")
    rows = sc.ds.rows
    cols = [t["mid"] for t in meta["tracks"]]
    assert cols == [m for _, m in sorted(sc.ds.train_base.items())]
    assert {rows[m]["in_eic"] for m in cols} == {"train"}
    assert seen and set(seen) <= set(cols)
    targets = I.pred_targets(sc)
    assert targets and not set(targets) & set(seen)
    assert {rows[t]["in_eic"] for t in targets} == {"val"}
    npos = len(sc.regions) + len(sc.fit_regions)
    assert meta["n_scored"] == len(sc.regions) and meta["n_bins"] == npos * RB
    v1 = np.load(tmp_path / "w1" / I.PANEL_FILE)
    assert v1.shape == (npos * RB, len(cols)) and np.isfinite(v1).all()
    # forked workers give the same panel
    monkeypatch.setattr(I, "_scorer", lambda run, ev: _recording_scorer(env, []))
    I.panel_cmd(env["run"], env["evalset"], tmp_path / "w2", workers=2)
    np.testing.assert_array_equal(np.load(tmp_path / "w2" / I.PANEL_FILE), v1)


# ------------------------------------------------------------------------------ end to end

def test_train_resume_predict_and_store(env, tmp_path):
    w = tmp_path / "w"
    I.panel_cmd(env["run"], env["evalset"], w)
    a = I.train_cmd(w, 3, cfg=TINY, save_every=2, log_every=1)
    assert a["step"] == 3 and a["n_targets"] == I.n_targets_for(a["n_tracks"])
    b = I.train_cmd(w, 5, cfg=TINY, log_every=1)
    assert b["steps_run"] == 2 and b["step"] == 5
    pred = tmp_path / "pred"
    doc = I.predict_cmd(env["run"], env["evalset"], w, pred)
    assert doc["step"] == 5
    sc = I._scorer(env["run"], env["evalset"])
    targets = I.pred_targets(sc)
    for t in targets:
        with np.load(pred / f"{t}.npz") as z:
            assert z["mu"].shape == (len(sc.regions), RB)
            assert z["mu_fit"].shape == (len(sc.fit_regions), RB)
            assert str(z["assay"]) == sc._row(t)["assay"]
            assert np.isfinite(z["mu"]).all() and (z["mu"] >= 0).all()
    disp = tmp_path / "fit.json"
    RS.fit_dispersion_cli(["--pred", str(pred), "--run", str(env["run"]),
                           "--evalset", str(env["evalset"]), "--out", str(disp)])
    RS.build(pred, env["run"], env["evalset"], disp, tmp_path / "store", log=lambda *x: None)
    assert (tmp_path / "store" / "PREDICTED_0of1.json").is_file()


def test_masking_rate_and_transform():
    assert I.n_targets_for(267) == 31          # the PI's 2026-08-25 EIC ruling
    assert I.n_targets_for(1032) == 120
    assert I.n_targets_for(2) == 1
    c = np.array([0, 1, 7, 250], np.float64)
    np.testing.assert_allclose(I.to_mu(I.to_x(c, 4.0e7, 3.0e7), 4.0e7, 3.0e7), c, rtol=1e-5)
    assert (I.to_mu(np.array([-1.0]), 1.0, 1.0) == 0).all()


# ------------------------------------------------------------------------------ launcher

def test_launcher_rules():
    s = LAUNCHER.read_text()
    assert subprocess.run(["bash", "-n", str(LAUNCHER)]).returncode == 0
    for need in ("--gres=none", "--account=def-maxwl", "--export=ALL", "BatchMode=yes",
                 "tools.t434.budget gate --add", "T434C12", "t434_edice_"):
        assert need in s, need
    assert "--gpus" not in s and "gpu:" not in s
    # at most 4000 MB per core in every submission
    cpus, mem = 8, 32000
    assert f"\nCPUS={cpus}\n" in s and f"\nMEM={mem}M\n" in s and mem / cpus <= 4000
