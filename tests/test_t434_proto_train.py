"""t434 next/proto_train: the three prototype switches of the rung-4 model and its loss
(`multiscale_input`, `mean_link`, `loss_peak_weight`), the peak-band errors of the proxy scorer and
the arm configs. Every switch at its default leaves the model and the loss as they were."""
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
from minicandi import dataset as D  # noqa: E402
from minicandi import losses as LS  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi.rungs import unet  # noqa: E402
from tools.t434 import single as S  # noqa: E402

L, B = 64, 4
CFG_DIR = _ROOT / "tools/minicandi/configs"
BASE = dict(json.loads((CFG_DIR / "arms/rung4/base.json").read_text()), context_bins=L,
            count_transform="pearson", average_input=True)
PT = CFG_DIR / "t434/proto_train"


@pytest.fixture(scope="module")
def batch(tmp_path_factory):
    tables = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_pt"))
    b = D.OnionDataset(tables, "train", BASE, seed=0).batch(B, np.random.default_rng(0))
    C.validate_batch(b)
    return b


def _model(**keys):
    torch.manual_seed(0)
    m = unet.Model({**BASE, **keys}).eval()
    with torch.no_grad():
        m.nb.lin.weight.normal_(0.0, 0.3, generator=torch.Generator().manual_seed(1))
    return m


def test_defaults_build_the_same_model(batch):
    a, b = _model(), _model(mean_link="native", multiscale_input=[])
    assert list(a.state_dict()) == list(b.state_dict())
    assert torch.equal(a(batch)["mu"], b(batch)["mu"]) and "lam" not in a(batch)


def test_multiscale_input_starts_as_the_base_and_never_reads_a_hidden_bin(batch):
    base, m = _model(), _model(multiscale_input=[4, 16])
    assert set(m.state_dict()) - set(base.state_dict()) == {"ms_in.weight", "ms_in.bias"}
    assert torch.equal(m(batch)["mu"], base(batch)["mu"])          # zero-initialised
    vis = (batch["x_avail"][:, None, :] & ~batch["x_bin_mask"]).bool()
    f0 = m.multiscale_features(batch["x_counts"], vis, batch["c_in"])
    assert f0.shape == (B, L, C.A, 2) and torch.isfinite(f0).all()
    other = dict(batch, x_counts=torch.where(vis, batch["x_counts"], batch["x_counts"] + 77))
    assert torch.equal(m.multiscale_features(other["x_counts"], vis, batch["c_in"]), f0)
    flat = torch.zeros_like(vis)                                   # nothing visible: neutral 0
    assert float(m.multiscale_features(batch["x_counts"], flat, batch["c_in"]).abs().max()) == 0.0
    with torch.no_grad():
        m.ms_in.weight.fill_(0.5)
    assert not torch.equal(m(batch)["mu"], base(batch)["mu"])


def test_input_pyramid_starts_as_the_base_and_reads_block_sums_of_visible_bins(batch):
    base, m = _model(), _model(input_pyramid=True)
    new = set(m.state_dict()) - set(base.state_dict())
    assert new == {f"pyr_in.{i}.{k}" for i in range(4) for k in ("weight", "bias")}
    assert torch.equal(m(batch)["mu"], base(batch)["mu"])
    vis = (batch["x_avail"][:, None, :] & ~batch["x_bin_mask"]).bool()
    f = m.pyramid_features(batch["x_counts"], vis, batch["c_in"], L)
    assert [tuple(x.shape) for x in f] == [(B, C.A, L // 2 ** i) for i in (1, 2, 3, 4)]
    other = torch.where(vis, batch["x_counts"], batch["x_counts"] + 77)
    g = m.pyramid_features(other, vis, batch["c_in"], L)
    assert all(torch.equal(a, b) for a, b in zip(f, g))
    # one fully visible block: the residual of the block sum against 2 x the flat rate
    b_, a_ = [int(x[0]) for x in torch.nonzero(batch["x_avail"])[0:1].T]
    ok = vis[b_, :, a_].reshape(-1, 2).all(1)
    if ok.any():
        j = int(torch.nonzero(ok)[0])
        ysum = float(batch["x_counts"][b_, 2 * j:2 * j + 2, a_].sum())
        mm = 2 * float(2.0 ** (batch["c_in"][b_, a_, 0] - 24)) * float(m.transform.lam[a_])
        want = (ysum - mm) / (mm + mm * mm / float(m.transform.r[a_])) ** 0.5
        assert float(f[0][b_, a_, j]) == pytest.approx(max(-30.0, min(30.0, want)), rel=1e-4)
    with torch.no_grad():
        m.pyr_in[0].weight.fill_(0.3)
    assert not torch.equal(m(batch)["mu"], base(batch)["mu"])


def test_encoder_avg_shortcut_adds_no_parameter(batch):
    base, m = _model(), _model(encoder_avg_shortcut=True)
    assert list(m.state_dict()) == list(base.state_dict())
    assert torch.isfinite(m(batch)["mu"]).all()
    assert not torch.equal(m(batch)["mu"], base(batch)["mu"])
    x = torch.randn(2, m.chans[0], 32)
    _, plain = m.count_tower(x)
    _, short = m.count_tower(x, None, None, True)
    assert plain.shape == short.shape and not torch.equal(plain, short)


def test_log_link_makes_depth_an_exact_multiplier(batch):
    m = _model(mean_link="log", hide_depth_covariate="output")
    deeper = dict(batch)
    c = batch["c_out"].clone()
    c[..., C.LOG2_DEPTH_COL] = torch.where(batch["y_avail"].bool(), c[..., C.LOG2_DEPTH_COL] + 1.0,
                                           c[..., C.LOG2_DEPTH_COL])
    deeper["c_out"] = c
    a, b = m(batch)["mu"].double(), m(deeper)["mu"].double()
    ok = batch["y_avail"].bool()[:, None, :].expand_as(a) & (a > 1e-3) & (b < 1e5)
    assert ok.any() and torch.allclose(b[ok] / a[ok], torch.full_like(a[ok], 2.0), rtol=1e-4)
    native = _model(hide_depth_covariate="output")                 # the pearson add-back is not
    r = native(deeper)["mu"].double()[ok] / native(batch)["mu"].double()[ok]
    assert float((r - 2.0).abs().max()) > 1e-3
    with pytest.raises(ValueError):
        _model(mean_link="exp")


def test_peak_weight_rule():
    lam = torch.tensor([1.0, 2.0])
    avg = torch.tensor([[[0.0, 0.0], [1.0, 1.0], [100.0, 100.0]]]) / LS._AVG_TO_REF
    w = LS.peak_weight(avg, lam, 1.0, 10.0)
    assert w[0, :, 0].tolist() == pytest.approx([1.0, 1.0, 10.0])
    assert w[0, :, 1].tolist() == pytest.approx([1.0, 1.0, 10.0])
    assert LS.peak_weight(avg * 4, lam, 0.5, 10.0)[0, 1].tolist() == pytest.approx([2.0, 2 ** 0.5])


def test_peak_weight_loss_is_a_weighted_mean_and_default_is_unchanged(batch):
    m = _model(loss_peak_weight={"power": 1.0, "cap": 10.0})
    out = m(batch)
    assert torch.equal(out["lam"], m.transform.lam)
    plain, _ = LS.total_loss(out, batch, {})
    assert torch.equal(plain, C.nb_nll(out["n"], out["mu"], batch["y_counts"], C.loss_mask(batch)))
    one, _ = LS.total_loss(out, batch, {"loss_peak_weight": {"power": 0.0, "cap": 10.0}})
    assert float(one) == pytest.approx(float(plain), rel=1e-5)      # all weights 1
    got, parts = LS.total_loss(out, batch, {"loss_peak_weight": {"power": 1.0, "cap": 10.0}})
    mask = C.loss_mask(batch)
    per = LS.nb_nll_per(out["n"], out["mu"], batch["y_counts"])
    w = LS.peak_weight(batch["avg"], out["lam"], 1.0, 10.0).expand_as(mask)
    assert float(got) == pytest.approx(float((per * w)[mask].sum() / w[mask].sum()), rel=1e-5)
    assert parts["main_no_control"] > 0
    with pytest.raises(ValueError):
        LS.total_loss(out, batch, {"loss_peak_weight": {"power": 1.0}})


def test_band_errors():
    y = np.arange(100.0)
    x = y.copy()
    x[80:] += 2.0
    x[99] -= 12.0
    top, top20 = y >= 99, y >= np.quantile(y, 0.8)
    e = S.band_errors(x, y, top, top20)
    assert e["bias1obs"] == pytest.approx(-10.0)
    assert e["mse20obs"] == pytest.approx((19 * 4.0 + 100.0) / 20)
    assert e["bias20obs"] == pytest.approx((19 * 2.0 - 10.0) / 20)
    assert {"mse20obs", "bias1obs", "bias20obs"} <= set(S.COLS)


def test_arm_configs_differ_from_the_pilot_baseline_by_their_own_keys():
    from minicandi.train import check_config_keys
    base = json.loads((CFG_DIR / "t434/next_single/sg_base.json").read_text())
    base.pop("weight_average")
    want = {"pt_a_in": {"multiscale_input"}, "pt_c_depth": {"mean_link", "hide_depth_covariate"},
            "pt_a_loss": {"loss_multiscale", "loss_multiscale_weight", "loss_multiscale_fixed_size"},
            "pt_b_peak": {"loss_peak_weight"}, "pt_c_film": {"film_placement"},
            "pt_a_pyr": {"input_pyramid"}, "pt_a_avgpool": {"encoder_avg_shortcut"}}
    seen = set()
    for p in sorted(PT.glob("*.json")):
        cfg = json.loads(p.read_text())
        LS.check_config(cfg)
        check_config_keys(cfg)
        delta = {k for k in cfg if not k.startswith("_") and base.get(k, object()) != cfg[k]}
        assert not [k for k in base if not k.startswith("_") and k not in cfg], p.name
        if p.stem in want:
            assert delta == want[p.stem], p.name
        seen.add(p.stem)
    assert set(want) <= seen
