"""t434 cross-cell statistics inputs (`cross_cell_stats`): default off, exact leave-one-out."""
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
from minicandi import cross_stats as XS  # noqa: E402
from minicandi import dataset as D  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.rungs import unet  # noqa: E402

BASE = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
L = 64


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("xstats")
    tables = synth.make_synthetic_tables(tmp)
    avg = D.build_average_h5(tables, tmp / "avg.h5")
    XS.build(avg, tables, tmp / "stats")
    return {"tables": tables, "avg": str(avg), "dir": str(tmp / "stats")}


def _cfg(env, kind=None) -> dict:
    c = dict(BASE, context_bins=L, average_input=True, average_h5=env["avg"])
    if kind:
        c.update(cross_cell_stats=kind, cross_cell_stats_dir=env["dir"])
    return c


def test_loo_quantile_equals_numpy_with_ties():
    rng = np.random.default_rng(0)
    for n in range(1, 14):
        R = rng.integers(0, 4, size=(n, 200)).astype(np.float32) * 0.37     # many ties
        S = np.sort(R, axis=0)
        for q in XS.QS:
            lo = XS.lo_index(q, n)
            v3 = np.stack([S[min(lo + i, n - 1)] for i in range(XS.NQ)], axis=1)
            np.testing.assert_allclose(XS.loo_quantile(v3, None, n, q),
                                       np.quantile(R.astype(np.float64), q, axis=0), atol=1e-6)
            for i in range(n):
                rest = np.delete(R, i, axis=0).astype(np.float64)
                want = np.quantile(rest, q, axis=0) if n > 1 else np.zeros(200)
                np.testing.assert_allclose(XS.loo_quantile(v3, R[i], n, q), want, atol=1e-6)


@pytest.mark.parametrize("kind", XS.KINDS)
def test_window_equals_the_direct_statistic_and_leaves_the_own_cell_out(env, kind):
    ds = D.OnionDataset(env["tables"], "train", _cfg(env, kind))
    cells = sorted({c for c, _ in ds.train_base})
    held = 0
    for cell in cells + ["s0"]:
        for chrom, start in (("chr1", 300), ("chr2", 0), ("chr1", 2048 - L // 2)):
            ce, sp = XS.window(ds, cell, chrom, start, L)
            dc, dsp = XS.direct(ds, cell, chrom, start, L, kind)
            np.testing.assert_allclose(ce, dc, rtol=1e-4, atol=1e-3)
            np.testing.assert_allclose(sp, dsp, rtol=1e-3, atol=2e-2)
            assert (ce >= 0).all() and (sp >= 0).all()
            if kind == "mean_std":
                assert np.array_equal(ce, ds.average(cell, chrom, start, L))
        held += sum(c == cell for c, _ in ds.train_base)
    assert held > 0                                    # the own-cell branch ran
    # the own cell matters: its statistic differs from the statistic of all cells
    cell = cells[0]
    a = XS.window(ds, cell, "chr1", 300, L)
    b = XS.window(ds, "not_a_cell", "chr1", 300, L)
    assert not np.array_equal(a[1], b[1])


def test_absent_key_adds_no_batch_key_and_no_module(env):
    ds = D.OnionDataset(env["tables"], "train", _cfg(env), seed=0)
    b = ds.batch(2, np.random.default_rng(0))
    assert "avg_spread" not in b
    torch.manual_seed(0)
    m = unet.Model(_cfg(env))
    assert m.spread_in is None and not any("spread_in" in k for k in m.state_dict())


@pytest.mark.parametrize("kind", XS.KINDS)
def test_flag_on_starts_as_the_base_model(env, kind):
    torch.manual_seed(0)
    m0 = unet.Model(_cfg(env)).eval()
    after0 = torch.rand(1)
    torch.manual_seed(0)
    m1 = unet.Model(_cfg(env, kind)).eval()
    after1 = torch.rand(1)
    assert torch.equal(after0, after1)                 # the generator is where the base left it
    sd0, sd1 = m0.state_dict(), m1.state_dict()
    assert set(sd1) - set(sd0) == {"spread_in.weight", "spread_in.bias"}
    assert all(torch.equal(sd0[k], sd1[k]) for k in sd0)
    assert m1.param_count() == m0.param_count() + 2 * unet.D_TRACK
    ds0 = D.OnionDataset(env["tables"], "train", _cfg(env), seed=0)
    ds1 = D.OnionDataset(env["tables"], "train", _cfg(env, kind), seed=0)
    b0, b1 = ds0.batch(2, np.random.default_rng(5)), ds1.batch(2, np.random.default_rng(5))
    assert b1["avg_spread"].shape == b1["avg"].shape and b1["avg_spread"].dtype == torch.float32
    C.validate_batch(b1)
    for k in b0:                                       # the same windows, the same other keys
        if k not in ("avg", "meta"):
            assert torch.equal(b0[k], b1[k]), k
    if kind == "mean_std":
        assert torch.equal(b0["avg"], b1["avg"])
        with torch.no_grad():
            o0, o1 = m0(b0), m1(b1)
        assert torch.equal(o0["mu"], o1["mu"]) and torch.equal(o0["n"], o1["n"])
    m1.train()
    out = m1(b1)
    out["mu"].log().mean().backward()
    # zero start, but it learns whenever the Average reader beside it does
    assert (m1.spread_in.weight.grad.abs().sum() > 0) == (m1.avg_in.weight.grad.abs().sum() > 0)
    with torch.no_grad():                              # open the path: the head is no longer 0
        for p in m1.parameters():
            if p.abs().sum() == 0 and p is not m1.spread_in.weight and p is not m1.spread_in.bias:
                p.add_(0.01)
    m1.zero_grad()
    m1(b1)["mu"].log().mean().backward()
    assert m1.avg_in.weight.grad.abs().sum() > 0 and m1.spread_in.weight.grad.abs().sum() > 0


def test_config_guard_and_refusals(env):
    T.check_config_keys(_cfg(env, "mean_std"))
    with pytest.raises(ValueError):
        XS.validate(dict(_cfg(env), cross_cell_stats="mode", cross_cell_stats_dir=env["dir"]))
    with pytest.raises(ValueError):
        XS.validate({"cross_cell_stats": "mean_std", "average_input": True})
