"""Rung 4 search keys `n_attn_layers`, `n_heads`, `conv_kernel` (t434 hyperparameter search):
default-off, and they work. Reference values are those of tests/test_minicandi_tune_rung4.py,
recorded before any tuning key existed."""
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

from minicandi import dataset as D  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi.rungs import unet  # noqa: E402

BASE = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
REF_PARAMS, REF_WIDTH = 993_599, 25
REF_MU_SUM, REF_N_SUM = 997.7176046455279, 18553.313170194626


def _cfg(**kw) -> dict:
    return dict(BASE, context_bins=64, **kw)


@pytest.fixture(scope="module")
def batch(tmp_path_factory):
    tables = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_hpo_keys"))
    return D.OnionDataset(tables, "train", _cfg(), seed=0).batch(4, np.random.default_rng(0))


def _out(cfg: dict, batch):
    torch.manual_seed(0)
    m = unet.Model(cfg)
    with torch.no_grad():
        for p in m.parameters():
            p.add_(0.01 * torch.randn_like(p))
    m.eval()
    with torch.no_grad():
        return m, m(batch)


@pytest.mark.parametrize("extra", [{}, {"n_attn_layers": 2, "n_heads": 4, "conv_kernel": 5}])
def test_default_is_the_pre_change_model(batch, extra):
    m, o = _out(_cfg(**extra), batch)
    assert (m.param_count(), m.width) == (REF_PARAMS, REF_WIDTH)
    assert o["mu"].double().sum().item() == pytest.approx(REF_MU_SUM, rel=1e-6)
    assert o["n"].double().sum().item() == pytest.approx(REF_N_SUM, rel=1e-6)


@pytest.mark.parametrize("extra", [{"n_attn_layers": 1}, {"n_attn_layers": 4}, {"n_heads": 2},
                                   {"conv_kernel": 3}, {"conv_kernel": 9},
                                   {"n_attn_layers": 3, "conv_kernel": 7, "param_budget": 1.4e6}])
def test_keys_build_within_budget(batch, extra):
    m, o = _out(_cfg(**extra), batch)
    budget = float(extra.get("param_budget", 1.0e6))
    assert abs(m.param_count() - budget) <= 0.1 * budget
    assert len(m.attn.layers) == extra.get("n_attn_layers", 2)
    assert m.count_tower.blocks[0].conv.kernel_size == (extra.get("conv_kernel", 5),)
    assert m.dec2[0].conv.kernel_size == (extra.get("conv_kernel", 5),)
    if hasattr(m, "dna_tower"):          # the sequence side is not part of the search
        assert m.dna_tower.blocks[0].conv.kernel_size == (5,)
    assert o["mu"].shape == (4, 64, 36) and torch.isfinite(o["mu"]).all()


@pytest.mark.parametrize("extra", [{"n_attn_layers": 0}, {"n_attn_layers": 5}, {"n_heads": 3}, {"n_heads": 8},
                                   {"conv_kernel": 4}])
def test_bad_values_are_refused(extra):
    with pytest.raises(ValueError):
        unet.Model(_cfg(**extra))
