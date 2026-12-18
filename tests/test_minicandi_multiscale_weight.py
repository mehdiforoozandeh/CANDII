"""The coarse-loss lead keys of `minicandi.losses`: `loss_multiscale_weight` and
`loss_multiscale_detach_n`. Defaults leave the loss bit-identical; the weight scales the
multiscale terms; detaching the size stops every multiscale gradient to n."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
import torch

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from minicandi import losses as LS  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

sys.path.insert(0, str(_ROOT / "tests"))
from test_minicandi_loss_arms import L, _cfg, _leaf, _out  # noqa: E402,F401


@pytest.fixture(scope="module")
def batch(tmp_path_factory) -> dict:
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_msw"))
    synth.make_evalset(td, n_regions=2, region_bins=4 * L)
    return OnionDataset(td, "train", _cfg(1), 0).batch(4, np.random.default_rng(0))


def test_defaults_are_bit_identical(batch):
    out = _out(batch)
    for cfg in ({}, {"loss_multiscale": [4, 16]}):
        want, wp = LS.total_loss(out, batch, cfg)
        got, gp = LS.total_loss(out, batch, {**cfg, "loss_multiscale_weight": 1.0,
                                             "loss_multiscale_detach_n": False})
        assert torch.equal(got, want) and gp == wp


def test_weight_scales_the_terms(batch):
    out = _out(batch, seed=3, dtype=torch.float64)
    base, _ = LS.total_loss(out, batch, {})
    one, p1 = LS.total_loss(out, batch, {"loss_multiscale": [4, 16]})
    w, pw = LS.total_loss(out, batch, {"loss_multiscale": [4, 16], "loss_multiscale_weight": 0.3})
    assert p1 == pw                                   # parts log the unweighted terms
    assert float(w - base) == pytest.approx(0.3 * float(one - base), rel=1e-10)


def test_detach_n_stops_the_size_gradient(batch):
    out = _leaf(_out(batch, seed=5, dtype=torch.float64))
    cfg = {"loss_multiscale": [4, 16], "loss_multiscale_weight": 2.0}
    base, _ = LS.total_loss(out, batch, {})
    gb = torch.autograd.grad(base, [out["n"], out["mu"]])
    det, _ = LS.total_loss(out, batch, {**cfg, "loss_multiscale_detach_n": True})
    gd = torch.autograd.grad(det, [out["n"], out["mu"]])
    assert torch.allclose(gd[0], gb[0], rtol=0, atol=1e-12)     # n: the per-bin term only
    assert not torch.allclose(gd[1], gb[1])                      # mu: the coarse term acts
    full, _ = LS.total_loss(out, batch, cfg)
    gf = torch.autograd.grad(full, [out["n"], out["mu"]])
    assert not torch.allclose(gf[0], gb[0])                      # without detach, n moves too
    assert float(det) == pytest.approx(float(full), rel=1e-12)  # same value either way


def test_bad_values_are_refused(batch):
    out = _out(batch)
    for bad in ({"loss_multiscale_weight": -1}, {"loss_multiscale_weight": True},
                {"loss_multiscale_detach_n": 1}):
        with pytest.raises(ValueError):
            LS.total_loss(out, batch, bad)
