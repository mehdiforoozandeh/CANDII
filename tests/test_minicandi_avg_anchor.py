"""t399 (h99): the rung-4 `avg_anchor` and `avg_dropout` keys.

(a) Off by default: `avg_anchor` false builds the same state_dict and gives the same output as a
    config without the key, and the anchored model has the same parameter names and shapes (it
    builds no module), so the width search picks the same width.
(b) On: at initialisation (zero head, so eta = 0) the NB mean is the anchor exactly,
    mu = s x (Average x 2**24 / 1e6 + 0.1 l_a), s = depth_reads / 2**24, i.e. the Average in the
    target's count units, with slope 1 on the Average.
(c) A track with no Average in the window, and a track dropped by `avg_dropout` in training, fall
    back to the flat rate l_a; in eval mode nothing is dropped.
(d) Bad combinations raise.
"""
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
from minicandi import dataset as D  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi.components import (ANCHOR_FLOOR, AVG_TO_REF, CountTransform,  # noqa: E402
                                  average_anchor)
from minicandi.rungs import unet  # noqa: E402

L = 64
B = 4
BASE = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
REC = {"count_transform": "pearson", "average_input": True}


def _cfg(**kw) -> dict:
    cfg = dict(BASE, context_bins=L, **REC)
    cfg.update(kw)
    return cfg


@pytest.fixture(scope="module")
def batch(tmp_path_factory):
    tables = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_anchor"))
    ds = D.OnionDataset(tables, "train", _cfg(), seed=0)
    b = ds.batch(B, np.random.default_rng(0))
    C.validate_batch(b)
    # a smooth positive Average on every track, so the anchor is defined everywhere
    g = torch.Generator().manual_seed(1)
    b["avg"] = torch.rand(B, L, C.A, generator=g) * 5.0 + 0.01
    return b


def _model(**kw) -> unet.Model:
    torch.manual_seed(0)
    m = unet.Model(_cfg(**kw))
    lam = torch.linspace(0.2, 2.0, C.A)
    m.transform.set_pearson_stats(lam, torch.full((C.A,), 0.3))
    return m


def test_default_off_is_identical(batch):
    a, b = _model(), _model(avg_anchor=False, avg_dropout=0.0)
    sa, sb = a.state_dict(), b.state_dict()
    assert list(sa) == list(sb)
    assert all(torch.equal(sa[k], sb[k]) for k in sa)
    a.eval(), b.eval()
    with torch.no_grad():
        oa, ob = a(batch), b(batch)
    assert torch.equal(oa["mu"], ob["mu"]) and torch.equal(oa["n"], ob["n"])


def test_anchor_builds_no_module():
    a, b = _model(), _model(avg_anchor=True, avg_dropout=0.3)
    assert a.width == b.width
    assert {k: v.shape for k, v in a.state_dict().items()} == \
        {k: v.shape for k, v in b.state_dict().items()}


def test_mu_is_the_anchor_at_init(batch):
    m = _model(avg_anchor=True).eval()
    with torch.no_grad():
        mu = m(batch)["mu"].double()
    s = torch.exp2(batch["c_out"][..., C.LOG2_DEPTH_COL].double() - 24.0)[:, None, :]
    lam = m.transform.lam.double()
    want = s * (batch["avg"].double() * AVG_TO_REF + ANCHOR_FLOOR * lam)
    y = batch["y_avail"].bool()[:, None, :].expand_as(mu)
    assert torch.allclose(mu[y], want[y].clamp(C.MU_MIN, C.MU_MAX), rtol=1e-5)
    # the counts of the Average at the target's depth: depth / 1e6 x Average (+ the floor)
    depth = torch.exp2(batch["c_out"][..., C.LOG2_DEPTH_COL].double())[:, None, :]
    assert torch.allclose(want - s * ANCHOR_FLOOR * lam, depth / 1e6 * batch["avg"].double(),
                          rtol=1e-9)


def test_fallback_and_dropout():
    lam = torch.tensor([0.5, 1.0, 2.0])
    avg = torch.rand(2, 16, 3) + 0.1
    avg[1, :, 2] = 0.0                                   # no other cell holds track 2 in window 1
    rate, anchor = average_anchor(avg, lam)
    assert torch.equal(rate[0], avg[0]) and torch.equal(rate[1, :, :2], avg[1, :, :2])
    assert torch.allclose(rate[1, :, 2], (lam[2] / AVG_TO_REF).expand(16))
    assert torch.allclose(anchor, rate * AVG_TO_REF + ANCHOR_FLOOR * lam)
    torch.manual_seed(0)
    big = torch.rand(512, 4, 3) + 0.1
    r_eval, _ = average_anchor(big, lam, 0.3, training=False)
    assert torch.equal(r_eval, big)
    r_tr, _ = average_anchor(big, lam, 0.3, training=True)
    dropped = (r_tr != big).all(1)                       # [512, 3]: whole window per track
    assert ((r_tr == (lam / AVG_TO_REF)) | (r_tr == big)).all()
    assert 0.25 < dropped.float().mean().item() < 0.35


def test_add_back_default_unchanged():
    t = CountTransform("pearson")
    t.set_pearson_stats(torch.full((C.A,), 0.5), torch.full((C.A,), 0.2))
    eta = torch.randn(2, 8, C.A)
    ld = torch.full((2, C.A), 25.0)
    assert torch.equal(t.add_back(eta, ld), t.add_back(eta, ld, None))


@pytest.mark.parametrize("kw", [
    {"avg_anchor": True, "average_input": False},
    {"avg_anchor": True, "count_transform": "offset"},
    {"avg_anchor": True, "avg_dropout": 1.0},
    {"avg_dropout": 0.3},
])
def test_bad_combinations_raise(kw):
    with pytest.raises(ValueError):
        unet.Model(_cfg(**kw))
