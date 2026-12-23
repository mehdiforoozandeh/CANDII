"""t434 iter: the fill iterator (inference) and the self-conditioning head (tools/minicandi)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

_ROOT = Path(__file__).resolve().parents[1]
for _p in (_ROOT / "tools", _ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import contract as C  # noqa: E402
from minicandi import iterative as IT  # noqa: E402
from minicandi import registry as R  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

L = 64
CFGS = _ROOT / "tools/minicandi/configs/t434"


@pytest.fixture(scope="module")
def tables(tmp_path_factory):
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_iter"))
    (td / "mm_tracks.tsv").write_text("measurement_id\textsize\tremoval_reads\n")
    return td


def _small(name, tables, **kw):
    cfg = json.loads((CFGS / name).read_text())
    cfg.update(context_bins=L, mm_track_table=str(tables / "mm_tracks.tsv"))
    for k in ("average_h5", "nodedup_base_view", "train_on_validation", "final_model",
              "heldout_loss"):
        cfg.pop(k, None)
    cfg.update(kw)
    return cfg


def _batch(tables, cfg):
    b = OnionDataset(tables, "train", cfg, 0).batch(4, np.random.default_rng(0))
    if "avg" not in b:
        b["avg"] = torch.rand(b["x_counts"].shape, generator=torch.Generator().manual_seed(1))
    return b


def _moved(model):
    with torch.no_grad():
        for p in model.parameters():
            p.add_(0.05 * torch.randn(p.shape, generator=torch.Generator().manual_seed(7)))
    return model.eval()


def test_fill_iterator_k1_is_the_plain_forward_and_k_counts_passes(tables):
    cfg = _small("holiday/base_trainonly.json", tables)
    batch = _batch(tables, cfg)
    torch.manual_seed(0)
    m = _moved(R.build_model(cfg))
    typ = IT.typical_cout(tables)
    with torch.no_grad():
        plain = m(batch)
        one = IT.FillIterator(m, IT.parse_spec("k=1"), typ)(batch)
    assert all(torch.equal(plain[k], one[k]) for k in ("mu", "n", "core", "n_core"))
    for text, passes in (("k=2", 2), ("k=4", 4), ("k=3,fill=sample", 3), ("k=4,order=conf", 4),
                         ("k=2,self=1", 2)):
        w = IT.FillIterator(m, IT.parse_spec(text), typ).eval()
        with torch.no_grad():
            o = w(batch)
        assert w.passes == passes and torch.isfinite(o["mu"]).all() and torch.isfinite(o["n"]).all()
        assert float((o["mu"] - plain["mu"]).abs().max()) > 0, text
    assert C.wiring_check(IT.FillIterator(m, IT.parse_spec("k=3"), typ).eval(), batch)["pass"]


def test_fill_iterator_control_call_is_one_plain_pass(tables):
    cfg = _small("holiday/base_trainonly.json", tables)
    batch = _batch(tables, cfg)
    torch.manual_seed(0)
    m = _moved(R.build_model(cfg))
    w = IT.FillIterator(m, IT.parse_spec("k=3,ctl_plain=1"), IT.typical_cout(tables)).eval()
    b2 = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in batch.items()}
    b2["y_avail"][:, C.CONTROL_INDEX] = True
    b2["y_kind"][:, C.CONTROL_INDEX] = C.KIND_IMPUTE
    with torch.no_grad():
        w(batch)
        ctl, plain = w(b2), m(b2)
    assert w.passes == 4 and torch.equal(ctl["mu"], plain["mu"])


def test_spec_refuses_unknown_keys():
    assert IT.parse_spec("")["k"] == 1
    with pytest.raises(ValueError):
        IT.parse_spec("k=2,rounds=3")
    with pytest.raises(ValueError):
        IT.parse_spec("k=2,fill=median")


@pytest.mark.parametrize("name", ["iter/sc_trainonly.json", "iter/scnu_trainonly.json"])
def test_selfcond_one_pass_is_the_plain_head_and_training_moves_the_new_map(tables, name):
    T.check_config_keys(json.loads((CFGS / name).read_text()))
    cfg = _small(name, tables)
    base = _small("holiday/base_trainonly.json", tables)
    batch = _batch(tables, cfg)
    torch.manual_seed(0)
    m = R.build_model(cfg)
    torch.manual_seed(0)
    plain = R.build_model(base)
    own = {k: v for k, v in m.state_dict().items() if not k.startswith("sc_")}
    assert set(own) == set(plain.state_dict())
    assert all(torch.equal(v, plain.state_dict()[k]) for k, v in own.items())
    from minicandi.losses import total_loss
    m.train()
    opt = torch.optim.AdamW(m.parameters(), lr=1e-3)
    for _ in range(6):
        loss = total_loss(m(batch), batch, cfg)[0]
        opt.zero_grad()
        loss.backward()
        opt.step()
        assert torch.isfinite(loss)
    assert int(m.sc_step) == 6 and float(m.sc_in.weight.abs().sum()) > 0
    m.eval()
    plain.load_state_dict({k: v for k, v in m.state_dict().items() if not k.startswith("sc_")})
    plain.eval()
    with torch.no_grad():
        a, b = m(batch), plain(batch)
        m.sc_eval_iters = 4
        c = m(batch)
    assert all(torch.equal(a[k], b[k]) for k in ("mu", "n", "core", "n_core"))
    assert torch.isfinite(c["mu"]).all() and float((c["mu"] - a["mu"]).abs().max()) > 0


@pytest.mark.parametrize("name", ["sc", "scdeep", "sccoarse16", "sccoarse64", "sclat", "scu4b2", "scchain3", "scdial"])
def test_selfcond_resume_is_exact(tables, tmp_path, name):
    cfg = _small(f"iter/{name}_trainonly.json", tables, windows_seen=32, batch_size=4, param_budget=2.5e5,
                 average_input=False)
    straight = T.train(cfg, tables, 3, tmp_path / "a", log_every=1)
    part = T.train(cfg, tables, 3, tmp_path / "b", max_windows=16, log_every=1)
    assert part["steps"] == 4 and not part["done"]
    full = T.train(cfg, tables, 3, tmp_path / "b", log_every=1)
    assert straight["steps"] == 8 and full["steps"] == 8 and full["done"] and full["n_resumes"] == 1
    sa = torch.load(tmp_path / "a" / "ckpt.pt", weights_only=False)["state_dict"]
    sb = torch.load(tmp_path / "b" / "ckpt.pt", weights_only=False)["state_dict"]
    for k in sa:
        assert torch.equal(sa[k], sb[k]), k
    model, _ = R.load_run(tmp_path / "b")
    assert hasattr(model, "sc_in")


def test_load_run_env_hook(tables, tmp_path, monkeypatch):
    cfg = _small("holiday/base_trainonly.json", tables, windows_seen=8, batch_size=4,
                 param_budget=2.5e5, average_input=False)
    T.train(cfg, tables, 0, tmp_path / "r", log_every=1)
    plain, _ = R.load_run(tmp_path / "r")
    assert not isinstance(plain, IT.FillIterator)
    monkeypatch.setenv(IT.ENV, "k=2,fill=mean,ctl_plain=1")
    monkeypatch.setenv(IT.ENV_TABLES, str(tables))
    wrapped, _ = R.load_run(tmp_path / "r")
    assert isinstance(wrapped, IT.FillIterator) and wrapped.spec["k"] == 2
    assert not wrapped.training and wrapped.param_count() == plain.param_count()
    monkeypatch.setenv(IT.ENV, "k=1")
    again, _ = R.load_run(tmp_path / "r")
    assert not isinstance(again, IT.FillIterator)


def test_selfcond_wide_requests_the_other_missing_assays(tables):
    cfg = _small("iter/sc_trainonly.json", tables)
    batch = _batch(tables, cfg)
    torch.manual_seed(0)
    m = _moved(R.build_model(cfg))
    with torch.no_grad():
        a = m(batch)
        m.sc_wide = IT.typical_cout(tables)
        m.sc_eval_iters = 3
        b = m(batch)
    assert torch.isfinite(b["mu"]).all() and float((a["mu"] - b["mu"]).abs().max()) > 0
    assert batch["y_avail"].sum() < (~batch["x_avail"]).sum()      # the caller's batch is untouched


@pytest.mark.parametrize("name", ["scfix", "scdeep", "sccoarse16", "sclat", "scu4", "scu4b2", "scfix4", "scchain3", "scdial"])
def test_draft_arms_train_and_recycle(tables, name):
    cfg = _small(f"iter/{name}_trainonly.json", tables)
    batch = _batch(tables, cfg)
    torch.manual_seed(0)
    m = R.build_model(cfg).train()
    from minicandi.train import step_loss
    parts = {}
    for _ in range(3):
        m.zero_grad(); loss = step_loss(m, batch, cfg, parts); loss.backward()
    assert torch.isfinite(loss)
    assert ("draft" in parts) == (cfg.get("sc_draft_sup", 0) > 0)
    m = _moved(m).train()      # the head starts at zero: move the weights so the trunk matters
    if name == "sclat":
        m.sc_step.fill_(0)
        while m._draw() == 0:
            pass
        m.sc_step -= 1; m.zero_grad(); step_loss(m, batch, cfg).backward()
        assert m.sc_lat.weight.grad is not None and float(m.sc_lat.weight.grad.abs().sum()) > 0
    m.eval()
    with torch.no_grad():
        a = m(batch); m.sc_eval_iters = 2; b = m(batch)
    assert "aux_loss" not in b and torch.isfinite(b["mu"]).all()
    assert float((a["mu"] - b["mu"]).abs().max()) > 0


def test_selfcond_adaptive_stop_and_dial(tables):
    cfg = _small("iter/sc_trainonly.json", tables)
    batch = _batch(tables, cfg)
    torch.manual_seed(0)
    m = _moved(R.build_model(cfg))
    with torch.no_grad():
        m.sc_eval_iters = 4; full = m(batch)
        m.sc_rounds = [0.0, 0]; m.sc_stop_tol = 1e9; early = m(batch)      # stops after round 2
        r_early = m.sc_rounds[0] / m.sc_rounds[1]
        m.sc_eval_iters = 2; m.sc_stop_tol = 0.0; two = m(batch)
        m.sc_eval_iters = 4; m.sc_rounds = [0.0, 0]; m.sc_stop_tol = 1e-12; never = m(batch)
    assert r_early == 2.0 and torch.equal(early["mu"], two["mu"])
    assert m.sc_rounds[0] / m.sc_rounds[1] == 4.0 and torch.equal(never["mu"], full["mu"])
    # the dial model: one pass at zero-initialised sc_in equals the plain model of the same seed
    dcfg = _small("iter/scdial_trainonly.json", tables)
    torch.manual_seed(0); d = R.build_model(dcfg).eval()
    torch.manual_seed(0); p0 = R.build_model(_small("holiday/base_trainonly.json", tables)).eval()
    with torch.no_grad():
        assert torch.equal(d(batch)["mu"], p0(batch)["mu"])
