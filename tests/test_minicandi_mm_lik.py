"""t434 proto_lik: likelihood prototypes on the measurement-model head (tools/minicandi/mm_lik.py)."""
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
from minicandi import losses as LS  # noqa: E402
from minicandi import registry as R  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

L = 64
MM = "tools/minicandi/mm_head.py"
LIK = "tools/minicandi/mm_lik.py"


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_lik"))
    cfg = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
    cfg.update(context_bins=L, param_budget=1.5e5, batch_size=4)
    batch = OnionDataset(td, "train", cfg, 0).batch(4, np.random.default_rng(0))
    C.validate_batch(batch)
    mids = sorted({m for mt in batch["meta"] for m in mt["measurements_out"] if m})
    table = td / "mm_tracks.tsv"
    table.write_text("measurement_id\textsize\tremoval_reads\n"
                     + "".join(f"{m}\t{150 + 10 * (i % 4)}\t{1e7 * (1 + i % 3)}\n"
                               for i, m in enumerate(mids)))
    return dict(cfg, mm_track_table=str(table)), batch


def _build(cfg, **over):
    c = dict(cfg, **over)
    torch.manual_seed(0)
    m = R.build_model(c)
    with torch.no_grad():                      # a zero-init head predicts one n: perturb it
        for p in m.parameters():
            p.add_(0.05 * torch.randn_like(p))
    return m.eval(), c


def test_defaults_equal_the_measurement_model_head(setup):
    cfg, batch = setup
    a, _ = _build(cfg, model_file=MM)
    b, c = _build(cfg, model_file=LIK)
    T.check_config_keys(c)
    assert a.param_count() == b.param_count()
    with torch.no_grad():
        oa, ob = a(batch), b(batch)
    assert "loss_track_w" not in ob
    for k in ("mu", "n", "core", "n_core"):
        assert torch.equal(oa[k], ob[k])


def test_per_read_weight_is_dref_over_d_and_scales_the_loss(setup):
    cfg, batch = setup
    m, c = _build(cfg, model_file=LIK, lik_per_read=True)
    T.check_config_keys(c)
    with torch.no_grad():
        out = m(batch)
    d, _, _ = m.track_params(batch, out["mu"].device)
    w = out["loss_track_w"]
    assert w.shape == d.shape and torch.allclose(w.double(), 150.0 / d)
    assert float(w.min()) < 1.0                                   # the table has d > 150
    mask = C.loss_mask(batch)
    per = LS.nb_nll_per(out["n"], out["mu"], batch["y_counts"])
    want = (per * w[:, None, :])[mask].sum() / mask.sum()
    got, parts = LS.total_loss(out, batch, c)
    assert torch.allclose(got, want.to(got.dtype), rtol=1e-6)
    plain, _ = LS.total_loss({k: v for k, v in out.items() if k != "loss_track_w"}, batch, c)
    assert torch.equal(plain, C.nb_nll(out["n"], out["mu"], batch["y_counts"], mask))
    assert float(got) != float(plain)


def test_structured_size_starts_at_n0_and_never_exceeds_the_assay_size(setup):
    cfg, batch = setup
    torch.manual_seed(0)
    c = dict(cfg, model_file=LIK, lik_size="assay_plus_bin")
    m0 = R.build_model(c).eval()                                   # untouched: z = 0 everywhere
    T.check_config_keys(c)
    with torch.no_grad():
        o0 = m0(batch)
    assert torch.allclose(o0["n_core"], torch.full_like(o0["n_core"], 2.0), rtol=1e-5)
    m, _ = _build(cfg, model_file=LIK, lik_size="assay_plus_bin")
    assert m.param_count() == m0.param_count()
    with torch.no_grad():
        o = m(batch)
    n_a = torch.exp(m.log_n_assay)[None, None, :]
    assert bool((o["n_core"] <= n_a * (1 + 1e-5)).all()) and float(o["n_core"].std()) > 0
    loss, _ = LS.total_loss(m(batch), batch, c)
    loss.backward()
    assert m.log_n_assay.grad is not None and float(m.log_n_assay.grad.abs().sum()) > 0


def test_bad_keys_are_refused(setup):
    cfg, _ = setup
    with pytest.raises(ValueError):
        R.build_model(dict(cfg, model_file=LIK, lik_size="other"))
    with pytest.raises(ValueError):
        R.build_model(dict(cfg, model_file=LIK, lik_size="assay_plus_bin", lik_n_assay0=1.0))
