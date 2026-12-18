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


def test_fixed_size_default_is_bit_identical_and_value_unchanged(batch):
    out = _out(batch, seed=7, dtype=torch.float64)
    cfg = {"loss_multiscale": [4, 16], "loss_multiscale_weight": 0.3}
    want, wp = LS.total_loss(out, batch, cfg)
    got, gp = LS.total_loss(out, batch, {**cfg, "loss_multiscale_fixed_size": False})
    assert torch.equal(got, want) and gp == wp
    fx, fp = LS.total_loss(out, batch, {**cfg, "loss_multiscale_fixed_size": True})
    assert float(fx) == pytest.approx(float(want), rel=1e-12) and fp == wp   # same value


def test_fixed_size_gradient_is_flat_inside_a_block(batch):
    """With the fixed size the term sees mu through the block sum only: every bin of a block gets
    the same gradient, so a move of the mean inside a block at a fixed sum changes nothing. The
    moment-matched size (even with n detached) gives a gradient that differs inside a block."""
    k = 4
    out = _leaf(_out(batch, seed=9, dtype=torch.float64))
    mask = LS.C.loss_mask(batch)
    y = batch["y_counts"]

    def spread(**kw):
        t = LS.multiscale_nll(out["n"], out["mu"], y, mask, k, **kw)
        g, gn = torch.autograd.grad(t, [out["mu"], out["n"]], allow_unused=True)
        nb = g.shape[1] // k
        gb = g[:, :nb * k].reshape(g.shape[0], nb, k, g.shape[2])
        return float((gb - gb.mean(2, keepdim=True)).abs().max()), float(g.abs().max()), gn

    s_fixed, top_fixed, gn_fixed = spread(fixed_size=True)
    assert top_fixed > 0 and s_fixed <= 1e-12 * top_fixed
    assert gn_fixed is None or float(gn_fixed.abs().max()) == 0.0      # no gradient to n at all
    s_moment, top_moment, _ = spread()
    assert s_moment > 1e-6 * top_moment
    # a redistribution inside the blocks at fixed sums leaves the fixed-size term unchanged to
    # first order: the directional derivative along any zero-sum direction is zero
    t = LS.multiscale_nll(out["n"], out["mu"], y, mask, k, fixed_size=True)
    g = torch.autograd.grad(t, out["mu"])[0]
    nb = g.shape[1] // k
    d = torch.randn(g.shape[0], nb, k, g.shape[2], dtype=g.dtype,
                    generator=torch.Generator().manual_seed(0))
    d = (d - d.mean(2, keepdim=True)).reshape(g.shape[0], nb * k, g.shape[2])
    assert abs(float((g[:, :nb * k] * d).sum())) <= 1e-10 * float(g.abs().sum())


def test_weight_per_scale(batch):
    out = _out(batch, seed=3, dtype=torch.float64)
    base, _ = LS.total_loss(out, batch, {})
    a, _ = LS.total_loss(out, batch, {"loss_multiscale": [4]})
    b, _ = LS.total_loss(out, batch, {"loss_multiscale": [16]})
    w, _ = LS.total_loss(out, batch, {"loss_multiscale": [4, 16], "loss_multiscale_weight": [0.25, 0.0625]})
    assert float(w - base) == pytest.approx(0.25 * float(a - base) + 0.0625 * float(b - base), rel=1e-10)
    with pytest.raises(ValueError):
        LS.total_loss(out, batch, {"loss_multiscale": [4, 16], "loss_multiscale_weight": [0.25]})


def test_bad_values_are_refused(batch):
    out = _out(batch)
    for bad in ({"loss_multiscale_weight": -1}, {"loss_multiscale_weight": True},
                {"loss_multiscale_detach_n": 1}, {"loss_multiscale_fixed_size": 1}):
        with pytest.raises(ValueError):
            LS.total_loss(out, batch, bad)
