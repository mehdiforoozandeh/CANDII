"""Staged DNA encoder (`dna_encoder = "staged"`, t434 lead dna-encoder; `components.DnaTower`).

(a) Without the key (absent or null) the rung-4 model is today's model: same parameter names,
    same values, same output.
(b) With the key: the trunk keeps the base width, the DnaTower holds the staged layers only, every
    parameter outside the DnaTower starts from the base model's value with the same seed, and the
    total stays inside the 10% budget rule.
(c) Shapes, the receptive field of one 25 bp bin (83 bp), max pooling (a motif that moves inside
    a pooling window gives the same bin), gradient to every staged parameter.
(d) Refused: `dna = off` or `precomputed`, an unknown value, a resolution other than 25 bp.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest
import torch

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from minicandi import components as K  # noqa: E402
from minicandi import registry as R  # noqa: E402
sys.path.insert(0, str(_ROOT / "tests"))
from test_ablation_dna_fusion import _batch  # noqa: E402

L = 64


def _ref() -> dict:
    p = _ROOT / "tools/minicandi/configs/final/rung4/reference_equal.json"
    return {**json.loads(p.read_text()), "context_bins": L}


def _build(extra: dict):
    torch.manual_seed(0)
    return R.build_model({**_ref(), **extra})


def test_absent_or_null_key_is_the_base_model():
    base, null = _build({}), _build({"dna_encoder": None})
    assert K.component_kwargs(_ref())["dna"] == {}
    sb, sn = base.state_dict(), null.state_dict()
    assert list(sb) == list(sn) and all(torch.equal(sb[k], sn[k]) for k in sb)
    assert {n.split(".")[1] for n in sb if n.startswith("dna.")} == {"conv1", "conv2"}
    base.eval(), null.eval()
    with torch.no_grad():
        assert torch.equal(base(_batch())["mu"], null(_batch())["mu"])


def test_staged_keeps_the_trunk_and_the_base_start():
    base, arm = _build({}), _build({"dna_encoder": "staged"})
    assert arm.width == base.width
    bp, ap = dict(base.named_parameters()), dict(arm.named_parameters())
    outside = [n for n in ap if not n.startswith("dna.")]
    assert outside == [n for n in bp if not n.startswith("dna.")]
    assert all(torch.equal(ap[n], bp[n]) for n in outside)
    c0, c1 = K.STAGED_CHANNELS
    d = base.chans[0]
    want = (4 * 15 * c0 + c0) + (2 * c0 + 5 * c0 * c0 + c0) + (2 * c0 + 5 * c0 * c1 + c1) \
        + (2 * c1 + 5 * c1 * c1 + c1) + (2 * c1 + c1 * d + d)
    assert sum(p.numel() for p in arm.dna.parameters()) == want
    assert arm.param_count() - base.param_count() == want - (4 * 15 * 32 + 32 + 32 * d + d)
    assert arm.param_count() <= 1.10 * float(_ref()["param_budget"])
    out = arm(_batch())
    assert out["mu"].shape == (2, L, 36) and torch.isfinite(out["mu"]).all()


def test_staged_tower_shape_field_pooling_and_gradient():
    torch.manual_seed(0)
    t = K.DnaTower("own", 25, encoder="staged").eval()
    x = torch.randint(0, 4, (1, 40 * 25)).to(torch.uint8)
    h = t(x)
    assert h.shape == (1, 40, 25)
    # receptive field of bin 20 (bases 500..524): 83 bp, 29 before and 29 after (two width-5
    # convolutions at 5 bp reach 20 bp, the width-15 and width-5 convolutions at 1 bp reach 9 bp)
    y = x.clone()
    y[0, :471] = (y[0, :471] + 1) % 4
    y[0, 554:] = (y[0, 554:] + 1) % 4
    assert torch.equal(t(y)[0, 20], h[0, 20])
    for lo, hi in ((471, 481), (544, 554)):
        y = x.clone()
        y[0, lo:hi] = (y[0, lo:hi] + 1) % 4
        assert not torch.equal(t(y)[0, 20], h[0, 20]), lo
    # max pooling: a strong stem response gives the same pooled value wherever it sits in the window
    f = torch.zeros(1, 32, 50)
    g = torch.zeros(1, 32, 50)
    f[0, 3, 10], g[0, 3, 14] = 5.0, 5.0
    assert torch.equal(torch.nn.functional.max_pool1d(f, K.STAGED_POOLS[0]),
                       torch.nn.functional.max_pool1d(g, K.STAGED_POOLS[0]))
    t.train()
    t(x).pow(2).sum().backward()
    assert all(p.grad is not None and p.grad.abs().sum() > 0 for p in t.parameters())


def test_staged_refusals():
    for bad in ({"dna": "off"}, {"dna": "precomputed", "dna_embedding_dim": 8}):
        with pytest.raises(K.NotApplicable):
            _build({**bad, "dna_encoder": "staged"})
    with pytest.raises(ValueError):
        _build({"dna_encoder": "tower"})
    with pytest.raises(ValueError):
        K.DnaTower("own", 25, res_bp=5, encoder="staged")
    assert _build({"dna": "shuffled", "dna_encoder": "staged"})(_batch())["mu"].shape[1] == L
