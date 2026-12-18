"""t434 lead: reference panel read by attention inside the model (tools/minicandi/xcell_panel.py)."""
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
from minicandi import xcell_panel as XP  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

L = 64


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    root = tmp_path_factory.mktemp("onion_xpanel")
    td = synth.make_synthetic_tables(root)
    synth.make_evalset(td, n_regions=2, region_bins=4 * L)
    cfg = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
    cfg.update(context_bins=L, param_budget=1.5e5, batch_size=4, average_input=True)
    batch = OnionDataset(td, "train", cfg, 0).batch(4, np.random.default_rng(0))
    mids = sorted({m for mt in batch["meta"] for m in mt["measurements_out"] if m})
    mm = td / "mm_tracks.tsv"
    mm.write_text("measurement_id\textsize\tremoval_reads\n"
                  + "".join(f"{m}\t{150 + 10 * (i % 4)}\t{1e7 * (1 + i % 3)}\n"
                            for i, m in enumerate(mids)))
    cfg.update(model_file="tools/minicandi/mm_head.py", mm_track_table=str(mm))
    pcfg = dict(cfg, model_file="tools/minicandi/xcell_panel.py", xcell_panel=True)
    pbatch = OnionDataset(td, "train", pcfg, 0).batch(4, np.random.default_rng(0))
    return td, cfg, pcfg, batch, pbatch


def _build(cfg):
    torch.manual_seed(0)
    return R.build_model(dict(cfg))


def test_absent_key_adds_no_batch_key_and_the_model_is_mm_head_bit_for_bit(setup):
    td, cfg, pcfg, batch, _ = setup
    ds = OnionDataset(td, "train", cfg, 0)
    assert ds.xpanel is None and "x_panel" not in batch
    nokey = {k: v for k, v in pcfg.items() if k != "xcell_panel"}
    T.check_config_keys(pcfg)
    base, m = _build(cfg), _build(nokey)
    sb, sm = base.state_dict(), m.state_dict()
    assert sb.keys() == sm.keys() and all(torch.equal(sb[k], sm[k]) for k in sb)
    assert not m.avg_in._forward_hooks
    base.eval(); m.eval()
    with torch.no_grad():
        ob, om = base(batch), m(batch)
    assert all(torch.equal(ob[k], om[k]) for k in ("mu", "n", "core"))


def test_panel_holds_other_training_cells_only_never_the_own_cell(setup):
    td, _, pcfg, batch, pbatch = setup
    # the panel key leaves every other batch key unchanged
    for k in batch:
        if k != "meta":
            assert torch.equal(batch[k], pbatch[k]), k
    ds = OnionDataset(td, "train", pcfg, 0)
    P = ds.xpanel
    x, m = pbatch["x_panel"], pbatch["x_panel_mask"]
    assert x.shape == (4, L, C.A, P.R) and m.shape == (4, C.A, P.R)
    for b, mt in enumerate(pbatch["meta"]):
        own = P.ci[mt["cell"]]
        assert not m[b, :, own].any() and not x[b, :, :, own].any()
        for (c, a), mid in ds.train_base.items():
            if c == mt["cell"]:
                continue
            t, r = C.TRACK_INDEX[a], P.ci[c]
            assert m[b, t, r]
            want = ds._rate(mid, mt["chrom"], mt["start_bin"], L).astype(np.float32)
            assert np.array_equal(x[b, :, t, r].numpy(), want)
        held = {(C.TRACK_INDEX[a], P.ci[c]) for (c, a) in ds.train_base if c != mt["cell"]}
        assert int(m[b].sum()) == len(held)
    # only training rows are panel members
    assert all(ds.rows[mid]["in_eic"] == "train" for mid in P.mids)


def test_block_reads_equal_direct_reads(setup):
    td, _, pcfg, _, _ = setup
    ds = OnionDataset(td, "val", pcfg, 0)
    P = ds.xpanel
    assert P.block_mode
    chrom = sorted(ds.n_bins)[0]
    for start in (0, 17, 3 * L, max(0, ds.n_bins[chrom] - L // 2)):
        assert np.array_equal(P.rates(chrom, start, L), P._read(chrom, start, L))


def test_panel_model_trains_and_has_no_cell_indexed_parameter(setup):
    _, cfg, pcfg, _, pbatch = setup
    base, m = _build(cfg), _build(pcfg)
    sb, sm = base.state_dict(), m.state_dict()
    assert all(torch.equal(sb[k], sm[k]) for k in sb)          # same draws for the base modules
    extra = sorted(set(sm) - set(sb))
    assert extra and all(k.startswith(("panel_attn.", "panel_in.")) for k in extra)
    R_ = pbatch["x_panel"].shape[-1]
    assert all(R_ not in sm[k].shape for k in extra)
    # the NB head starts at zero, so no gradient reaches the inputs at initialisation, as in the
    # base: perturb the base weights first
    with torch.no_grad():
        gen = torch.Generator().manual_seed(1)
        for k, p in m.named_parameters():
            if not k.startswith("panel_"):
                p.add_(0.05 * torch.randn(p.shape, generator=gen))
    m.train()
    o = m(pbatch)
    loss = C.nb_nll(o["n"], o["mu"], pbatch["y_counts"], C.loss_mask(pbatch))
    loss.backward()
    assert torch.isfinite(loss)
    for k in ("w_local", "w_region", "t_local", "t_region"):
        g = getattr(m.panel_attn, k).grad
        assert g is not None and float(g.abs().sum()) > 0, k
    # empty extra slots (a bigger panel with cells that hold nothing) change nothing:
    # the attention is over cells, so any panel size is served
    m.eval()
    big = dict(pbatch)
    big["x_panel"] = torch.cat([pbatch["x_panel"], torch.rand(4, L, C.A, 3)], -1)
    big["x_panel_mask"] = torch.cat([pbatch["x_panel_mask"],
                                     torch.zeros(4, C.A, 3, dtype=torch.bool)], -1)
    with torch.no_grad():
        o1, o2 = m(pbatch), m(big)
    assert torch.allclose(o1["mu"], o2["mu"], rtol=1e-5, atol=1e-6)


def test_attention_prefers_the_cell_that_matches_the_query():
    torch.manual_seed(0)
    B, L_, A, R_ = 1, 16, 4, 3
    mod = XP.PanelAttention(A, heads=2, readouts=1, pool=1)
    with torch.no_grad():
        mod.t_local.fill_(XP._inv_softplus(20.0))
    u_t = torch.zeros(B, L_, A)
    u_t[..., 1] = torch.linspace(0, 3, L_)
    vis = torch.zeros(B, L_, A, dtype=torch.bool)
    vis[..., 1] = True                                    # track 1 visible, track 0 the target
    rate = torch.zeros(B, L_, A, R_)
    rate[..., 1, 0] = torch.expm1(torch.linspace(0, 3, L_)) / XP.SCALE   # cell 0 matches
    rate[..., 1, 1] = torch.expm1(torch.linspace(3, 0, L_)) / XP.SCALE   # cell 1 does not
    rate[..., 0, 0], rate[..., 0, 1] = 5.0, 0.5
    mask = torch.zeros(B, A, R_, dtype=torch.bool)
    mask[:, :2, :2] = True                                # cell 2 holds nothing
    f = mod(u_t, vis, rate, mask)
    assert f.shape == (B, L_, A, 4)
    mix = torch.expm1(f[0, :, 0, 0])
    assert (mix > 4.0).float().mean() > 0.6               # mostly cell 0's value of track 0
    assert torch.all(f[0, :, 2, -1] == 0) and torch.all(f[0, :, 0, -1] == 1)
