"""t434 next: the linear cross-assay skip as a rung-4 `model_file` (tools/minicandi/lxs_head.py)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from minicandi import contract as C  # noqa: E402
from minicandi import registry as R  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.components import AVG_TO_REF  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

L = 64
MMF, LXF = "tools/minicandi/mm_head.py", "tools/minicandi/lxs_head.py"


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_lxs"))
    cfg = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
    cfg.update(context_bins=L, param_budget=1.5e5, batch_size=4, count_transform="pearson",
               average_input=True)
    ds = OnionDataset(td, "train", cfg, 0)
    batch = ds.batch(4, np.random.default_rng(0))
    if "avg" not in batch:                       # synthetic tables without an Average file
        batch["avg"] = torch.rand(batch["x_counts"].shape, generator=torch.Generator().manual_seed(1))
    C.validate_batch(batch)
    table = td / "mm_tracks.tsv"
    table.write_text("measurement_id\textsize\tremoval_reads\n")
    cfg["mm_track_table"] = str(table)
    return cfg, batch


def _build(cfg, model_file, **over):
    c = dict(cfg, model_file=model_file, **over)
    torch.manual_seed(0)
    m = R.build_model(c)
    after = torch.rand(1)                        # the next draw of the global stream
    m.transform.set_pearson_stats(torch.linspace(0.5, 2.0, C.A), torch.full((C.A,), 5.0))
    return m.eval(), c, after


def test_keys_are_read_and_the_start_is_the_base_model(setup):
    cfg, batch = setup
    base, _, r0 = _build(cfg, MMF)
    lx, c, r1 = _build(cfg, LXF, lxs_gate=True)
    T.check_config_keys(c)
    assert torch.equal(r0, r1)                   # the global random stream is not moved
    sb, sl = base.state_dict(), lx.state_dict()
    new = set(sl) - set(sb)
    assert new and all(k.startswith("lxs_") for k in new)
    assert all(torch.equal(sb[k], sl[k]) for k in sb)
    with torch.no_grad():
        ob, ol = base(batch), lx(batch)
    for k in ("mu", "n", "core", "n_core"):
        assert torch.equal(ob[k], ol[k]), k


def test_every_new_weight_gets_a_gradient_at_the_start(setup):
    cfg, batch = setup
    lx, _, _ = _build(cfg, LXF)
    lx.train()
    out = lx(batch)
    loss = C.nb_nll(out["n"], out["mu"], batch["y_counts"], C.loss_mask(batch))
    loss.backward()
    for name in ("lxs_w1", "lxs_w2", "lxs_v", "lxs_bias"):
        g = getattr(lx, name).grad
        assert g is not None and torch.isfinite(g).all() and g.abs().sum() > 0, name
    assert all(torch.isfinite(p.grad).all() for p in lx.parameters() if p.grad is not None)


def test_hidden_and_unavailable_counts_never_reach_the_skip(setup):
    cfg, batch = setup
    lx, _, _ = _build(cfg, LXF)
    with torch.no_grad():
        lx.lxs_w1.normal_(0, 0.1, generator=torch.Generator().manual_seed(2))
        lx.lxs_w2.normal_(0, 0.1, generator=torch.Generator().manual_seed(3))
        d0 = lx.lxs_delta(batch)
        seen = batch["x_avail"][:, None, :] & ~batch["x_bin_mask"]
        b2 = dict(batch)
        b2["x_counts"] = torch.where(seen, batch["x_counts"], batch["x_counts"] + 1000)
        d1 = lx.lxs_delta(b2)
        b3 = dict(batch)
        b3["x_counts"] = torch.where(seen, batch["x_counts"] + 50, batch["x_counts"])
        d3 = lx.lxs_delta(b3)
    assert (~seen).any() and seen.any()
    assert torch.equal(d0, d1)                   # hidden and missing counts change nothing
    assert not torch.equal(d0, d3)               # visible counts do


def test_unit_weight_on_the_average_renders_the_average(setup):
    """V1 = 1 and everything else 0: the mean is the Average in the target's count units."""
    cfg, batch = setup
    lx, _, _ = _build(cfg, LXF)
    with torch.no_grad():
        lx.lxs_v[0].fill_(1.0)
        d = lx.lxs_delta(batch)
    lam = lx.transform.lam
    fold = batch["avg"].float().clamp_min(0) * AVG_TO_REF / lam
    ok = (fold > 1.0) & (fold < 2000.0)          # q is clamped to [0, Q_MAX]
    assert ok.any() and torch.allclose((1 + d)[ok], fold[ok], rtol=1e-4)


def test_the_gate_reads_availability_only(setup):
    cfg, batch = setup
    lx, _, _ = _build(cfg, LXF)
    ng, _, _ = _build(cfg, LXF, lxs_gate=False)
    assert not hasattr(ng, "lxs_gate_mlp") and hasattr(lx, "lxs_gate_mlp")
    with torch.no_grad():
        for m in (lx, ng):
            m.lxs_w1.fill_(0.01)
        assert torch.allclose(lx.lxs_delta(batch), ng.lxs_delta(batch))   # gate starts at 1
        lx.lxs_gate_mlp[-1].bias.fill_(0.5)
        assert not torch.allclose(lx.lxs_delta(batch), ng.lxs_delta(batch))
