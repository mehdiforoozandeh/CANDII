"""t408: Max's measurement-model head as a rung-4 `model_file` (tools/minicandi/mm_head.py)."""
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
from minicandi import mm_head as MM  # noqa: E402
from minicandi import registry as R  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

L = 64


def test_kept_share_limits_and_closed_form():
    lam = torch.tensor([1e-9, 0.1, 1.0, 10.0], dtype=torch.float64)
    assert torch.allclose(MM.kept_share(lam), -torch.expm1(-lam) / lam)
    assert abs(float(MM.kept_share(lam[:1])) - 1.0) < 1e-8
    n = torch.full_like(lam, 1e6)                          # a sharp gamma is the point formula
    assert torch.allclose(MM.kept_share(lam, n), MM.kept_share(lam), rtol=1e-4)


@pytest.mark.parametrize("lam_mean,n", [(0.05, 2.0), (1.0, 2.0), (3.0, 0.7), (8.0, 20.0)])
def test_render_nb_moments_match_the_gamma_mixture(lam_mean, n):
    """Mean and moment-matched size equal E[h] and Var[h] of h(g) = A (1 - exp(-lam g)) over
    g ~ Gamma(shape n, mean 1), by sampling (the kept count's conditional mean, Max's head.py)."""
    d, nd = 160.0, 2.0
    mu0 = lam_mean * 2 * d / nd
    t = lambda x: torch.tensor([[[x]]], dtype=torch.float64)  # noqa: E731
    mu, n_r = MM.render_nb(t(mu0), t(n), torch.tensor([[True]]), torch.tensor([[nd]]),
                           torch.tensor([[d]]), "gamma", "moment")
    g = np.random.default_rng(0).gamma(n, 1.0 / n, size=4_000_000)
    h = (2 * d / nd) * (1.0 - np.exp(-lam_mean * g))
    assert abs(float(mu) / h.mean() - 1) < 3e-3
    n_ref = h.mean() ** 2 / h.var()
    assert abs(float(n_r) / min(max(n_ref, MM.N_MIN), MM.N_MAX) - 1) < 2e-2


def test_inactive_tracks_keep_mean_and_size():
    mu0 = torch.rand(2, 5, 3, dtype=torch.float64) * 10 + 0.1
    n = torch.rand(2, 5, 3, dtype=torch.float64) + 0.5
    act = torch.zeros(2, 3, dtype=torch.bool)
    mu, n_r = MM.render_nb(mu0, n, act, torch.ones(2, 3), torch.full((2, 3), 150.0))
    assert torch.equal(mu, mu0) and torch.equal(n_r, n)


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_mm"))
    synth.make_evalset(td, n_regions=2, region_bins=4 * L)
    cfg = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
    cfg.update(context_bins=L, param_budget=1.5e5, batch_size=4)
    batch = OnionDataset(td, "train", cfg, 0).batch(4, np.random.default_rng(0))
    C.validate_batch(batch)
    mids = sorted({m for mt in batch["meta"] for m in mt["measurements_out"] if m})
    table = td / "mm_tracks.tsv"
    table.write_text("measurement_id\textsize\tremoval_reads\n"
                     + "".join(f"{m}\t{150 + 10 * (i % 4)}\t{1e7 * (1 + i % 3)}\n"
                               for i, m in enumerate(mids)))
    return cfg, batch, table


def _build(cfg, **over):
    c = dict(cfg, **over)
    torch.manual_seed(0)
    return R.build_model(c), c


def test_config_keys_are_read_and_the_model_file_builds(setup):
    cfg, batch, table = setup
    m, c = _build(cfg, model_file="tools/minicandi/mm_head.py", mm_track_table=str(table))
    T.check_config_keys(c)
    assert hasattr(m, "mm_table") and type(m).__module__.startswith("minicandi_model_file.mm_head")


def test_same_weights_as_the_plain_unet_and_the_head_only_rescales(setup):
    """Same seed, same parameters as rung 4; with an empty table every target is rendered at d_ref
    with no deduplication, so the output equals the plain U-Net's."""
    cfg, batch, table = setup
    base, _ = _build(cfg)
    empty = table.parent / "mm_empty.tsv"
    empty.write_text("measurement_id\textsize\tremoval_reads\n")
    mm, _ = _build(cfg, model_file="tools/minicandi/mm_head.py", mm_track_table=str(empty))
    sb, sm = base.state_dict(), mm.state_dict()
    assert sb.keys() == sm.keys() and all(torch.equal(sb[k], sm[k]) for k in sb)
    base.eval(); mm.eval()
    with torch.no_grad():
        ob, om = base(batch), mm(batch)
    assert torch.allclose(om["n"], ob["n"].clamp(MM.N_MIN, MM.N_MAX))
    assert torch.allclose(om["mu"], ob["mu"].clamp(MM.MU_MIN, MM.MU_MAX), rtol=1e-6)


def test_table_applies_extsize_and_cap_with_finite_gradients(setup):
    cfg, batch, table = setup
    mm, _ = _build(cfg, model_file="tools/minicandi/mm_head.py", mm_track_table=str(table))
    d, active, nd = mm.track_params(batch, torch.device("cpu"))
    has = torch.tensor([[bool(m) for m in mt["measurements_out"]] for mt in batch["meta"]])
    assert torch.all(d[~has] == 150.0) and torch.all(d[has] >= 150.0)
    assert torch.all(nd[active] > 0)
    out = mm(batch)
    loss = C.nb_nll(out["n"], out["mu"], batch["y_counts"], C.loss_mask(batch))
    assert torch.isfinite(loss)
    loss.backward()
    assert all(torch.isfinite(p.grad).all() for p in mm.parameters() if p.grad is not None)
