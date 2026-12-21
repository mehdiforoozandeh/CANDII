"""t434 next/single: weight averages along a training run (`tools/minicandi/weight_average.py`
and its hook in `tools/minicandi/train.py`)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest
import torch

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "tools") not in sys.path:
    sys.path.insert(0, str(REPO / "tools"))

from minicandi import registry as R  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.weight_average import WeightAverager  # noqa: E402

SPEC = {"ema": [0.5, 0.9], "ema_start": 0.5, "swa_start": 0.5, "snapshots": [0.5]}
L = 64
SMALL = {**json.loads((REPO / "tools/minicandi/configs/rung1/base.json").read_text()),
         "context_bins": L, "batch_size": 2, "windows_seen": 16, "param_budget": 1.4e5}


@pytest.fixture(scope="module")
def tables(tmp_path_factory) -> Path:
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("wavg"))
    synth.make_evalset(td, n_regions=2, region_bins=4 * L)
    return td


def _model(v: float):
    m = torch.nn.Linear(2, 1)
    m.register_buffer("count", torch.tensor(3))
    with torch.no_grad():
        m.weight.fill_(v)
        m.bias.fill_(v)
    return m


def test_ema_swa_and_snapshot_arithmetic():
    wa = WeightAverager({"ema": [0.5], "ema_start": 0.5, "swa_start": 0.5, "snapshots": [0.75]}, 4)
    due = [wa.update(_model(float(s)), s) for s in (1, 2, 3, 4)]
    assert due == [[], [], ["snap_0.75"], []]
    avg = wa.averaged()
    # EMA starts at step 2 as a copy (2), then 0.5 * 2 + 0.5 * 3 = 2.5, then 0.5 * 2.5 + 0.5 * 4
    assert torch.allclose(avg["ema_0.5"]["weight"], torch.full((1, 2), 3.25, dtype=torch.float64))
    assert torch.allclose(avg["swa"]["bias"], torch.full((1,), 3.0, dtype=torch.float64))
    sd = WeightAverager.merged(_model(9.0), avg["swa"])
    assert sd["weight"].dtype == torch.float32 and float(sd["weight"][0, 0]) == 3.0
    assert int(sd["count"]) == 3                      # a non-float buffer is copied, not averaged


def test_state_round_trip_continues_the_average():
    a = WeightAverager({"ema": [0.9], "ema_start": 0.0, "swa_start": 0.0}, 6)
    b = WeightAverager({"ema": [0.9], "ema_start": 0.0, "swa_start": 0.0}, 6)
    for s in (1, 2, 3):
        a.update(_model(float(s)), s)
        b.update(_model(float(s)), s)
    c = WeightAverager({"ema": [0.9], "ema_start": 0.0, "swa_start": 0.0}, 6)
    c.load(b.state())
    for s in (4, 5, 6):
        a.update(_model(float(s)), s)
        c.update(_model(float(s)), s)
    for name in ("ema_0.9", "swa"):
        assert torch.equal(a.averaged()[name]["weight"], c.averaged()[name]["weight"])


def test_bad_spec_is_refused():
    with pytest.raises(ValueError):
        WeightAverager({"emma": [0.9]}, 10)
    with pytest.raises(ValueError):
        WeightAverager({"ema": [1.0]}, 10)
    with pytest.raises(ValueError):
        WeightAverager({"swa_start": 1.5}, 10)


def test_training_is_unchanged_and_the_averages_load(tables, tmp_path):
    T.train(dict(SMALL), tables, 0, tmp_path / "off")
    T.train(dict(SMALL, weight_average=SPEC), tables, 0, tmp_path / "on")
    off = torch.load(tmp_path / "off" / "ckpt.pt", weights_only=False)["state_dict"]
    on = torch.load(tmp_path / "on" / "ckpt.pt", weights_only=False)["state_dict"]
    assert all(torch.equal(off[k], on[k]) for k in off)        # the averager only reads
    assert not (tmp_path / "off" / "avg").exists()
    names = sorted(p.name for p in (tmp_path / "on" / "avg").iterdir())
    assert names == ["ema_0.5", "ema_0.9", "snap_0.5", "swa"]
    for n in names:
        model, cfg = R.load_run(tmp_path / "on" / "avg" / n)
        assert cfg["weight_average"] == SPEC
        sd = model.state_dict()
        assert all(torch.isfinite(v).all() for v in sd.values() if v.is_floating_point())
    swa = torch.load(tmp_path / "on" / "avg" / "swa" / "ckpt.pt", weights_only=False)["state_dict"]
    assert any(not torch.equal(swa[k], on[k]) for k in on if on[k].is_floating_point())


def test_resume_gives_the_same_averages(tables, tmp_path):
    cfg = dict(SMALL, weight_average=SPEC)
    T.train(dict(cfg), tables, 0, tmp_path / "one")
    T.train(dict(cfg), tables, 0, tmp_path / "two", max_windows=10)
    T.train(dict(cfg), tables, 0, tmp_path / "two")
    for n in ("ema_0.9", "swa", "snap_0.5"):
        a = torch.load(tmp_path / "one" / "avg" / n / "ckpt.pt", weights_only=False)["state_dict"]
        b = torch.load(tmp_path / "two" / "avg" / n / "ckpt.pt", weights_only=False)["state_dict"]
        assert all(torch.equal(a[k], b[k]) for k in a), n


def test_soup_averages_floats_and_refuses_mismatches(tables, tmp_path):
    from minicandi.weight_average import soup
    cfg = dict(SMALL, weight_average={"snapshots": [0.5]})
    T.train(dict(cfg), tables, 0, tmp_path / "base")
    start = tmp_path / "base" / "avg" / "snap_0.5" / "ckpt.pt"
    for s in (10, 11):
        T.train(dict(SMALL, windows_seen=8, init_from=str(start)), tables, s, tmp_path / f"b{s}")
    paths = [tmp_path / f"b{s}" / "ckpt.pt" for s in (10, 11)]
    ck = soup(paths, tmp_path / "soup")
    a, b = (torch.load(p, weights_only=False)["state_dict"] for p in paths)
    assert any(not torch.equal(a[k], b[k]) for k in a)         # the branches diverged
    for k, v in ck["state_dict"].items():
        if v.is_floating_point():
            assert torch.allclose(v, (a[k].double() + b[k].double()).div(2).to(v.dtype))
    model, _ = R.load_run(tmp_path / "soup")
    assert model.param_count() == ck["param_count"] and ck["windows_seen"] == 16
    with pytest.raises(ValueError):
        soup(paths[:1], tmp_path / "one")
    bad = torch.load(paths[1], weights_only=False)
    bad["tables_sha256"] = "x"
    torch.save(bad, tmp_path / "bad.pt")
    with pytest.raises(ValueError):
        soup([paths[0], tmp_path / "bad.pt"], tmp_path / "bad")
