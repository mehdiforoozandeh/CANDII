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
    N = len(P.mids)
    assert x.shape == (4, L, N) and m.shape == (4, N)
    assert torch.equal(pbatch["x_panel_track"][0], torch.from_numpy(P.t_idx))
    assert torch.equal(pbatch["x_panel_cell"][0], torch.from_numpy(P.c_idx))
    where = {(int(t), int(c)): j for j, (t, c) in enumerate(zip(P.t_idx, P.c_idx))}
    for b, mt in enumerate(pbatch["meta"]):
        own = P.ci[mt["cell"]]
        mine = torch.from_numpy(P.c_idx == own)
        assert not m[b, mine].any() and not x[b][:, mine].any()
        n_other = 0
        for (c, a), mid in ds.train_base.items():
            if c == mt["cell"]:
                continue
            j = where[(C.TRACK_INDEX[a], P.ci[c])]
            n_other += 1
            assert m[b, j] and P.mids[j] == mid
            want = ds._rate(mid, mt["chrom"], mt["start_bin"], L).astype(np.float32)
            assert np.array_equal(x[b, :, j].numpy(), want)
        assert int(m[b].sum()) == n_other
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
    assert all(k.split('.')[-1] in ('w_local', 'w_region', 't_local', 't_region', 'weight', 'bias') for k in extra)
    assert sum(sm[k].numel() for k in extra) == 928     # nothing sized by the panel or by a cell type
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
    # extra panel tracks of new cell types that are masked out change nothing: the attention is
    # over cells, so any panel size is served
    m.eval()
    big = dict(pbatch)
    N = pbatch["x_panel"].shape[-1]
    Rn = int(pbatch["x_panel_cell"].max()) + 1
    big["x_panel"] = torch.cat([pbatch["x_panel"], torch.rand(4, L, 3)], -1)
    big["x_panel_mask"] = torch.cat([pbatch["x_panel_mask"], torch.zeros(4, 3, dtype=torch.bool)], -1)
    big["x_panel_track"] = torch.cat([pbatch["x_panel_track"], torch.tensor([[0, 1, 2]] * 4)], -1)
    big["x_panel_cell"] = torch.cat([pbatch["x_panel_cell"], torch.tensor([[Rn, Rn + 1, Rn + 2]] * 4)], -1)
    with torch.no_grad():
        o1, o2 = m(pbatch), m(big)
    assert torch.allclose(o1["mu"], o2["mu"], rtol=1e-5, atol=1e-6)


def _dense_reference(mod, u_t, vis, x_panel, m_panel):
    """The same attention written over the dense [B, L, A, R] table (the first implementation)."""
    import torch.nn.functional as F
    x = x_panel.float().clamp_min(0)
    u_r = torch.log1p(XP.SCALE * x)
    m, v = m_panel.to(x.dtype), vis.to(x.dtype)

    def metric(diff2, shared, w):
        return (torch.einsum("blsr,hs->bhlr", diff2 * shared, w)
                / torch.einsum("blsr,hs->bhlr", shared, w).clamp_min(1e-6))
    vt = XP._pool(v, mod.pool)
    ut = XP._pool(u_t * v, mod.pool) / vt.clamp_min(1e-6)
    ur = XP._pool(u_r, mod.pool)
    sh_l = (vt > 0).to(x.dtype)[..., None] * m[:, None]
    d_loc = metric((ut[..., None] - ur) ** 2, sh_l, F.softplus(mod.w_local))
    sh_r = v[..., None] * m[:, None]
    num, den = ((u_t[..., None] - u_r) ** 2 * sh_r).sum(1), sh_r.sum(1)
    q, wr = (den > 0).to(x.dtype), F.softplus(mod.w_region)
    d_reg = (torch.einsum("bsr,hs->bhr", q * num / den.clamp_min(1.0), wr)
             / torch.einsum("bsr,hs->bhr", q, wr).clamp_min(1e-6))
    hold = m_panel.bool()[:, None]
    feats = []
    for g in range(mod.G):
        tl, tr = F.softplus(mod.t_local[g]), F.softplus(mod.t_region[g])
        dist = torch.einsum("bhlr,ha->blar", d_loc, tl) + torch.einsum("bhr,ha->bar", d_reg, tr)[:, None]
        s = (-dist).masked_fill(~hold, float("-inf"))
        p = torch.nan_to_num(torch.softmax(s, dim=-1), nan=0.0) * hold
        feats += [torch.log1p((p * x).sum(-1)), (p * u_r).sum(-1), (p * dist).sum(-1)]
    anyc = m_panel.bool().any(-1).to(x.dtype)[:, None].expand_as(feats[0])
    return torch.stack(feats + [anyc], dim=-1)


def test_per_track_attention_equals_the_dense_table_form():
    torch.manual_seed(3)
    B, L_, A, R_ = 2, 40, 6, 7
    mod = XP.PanelAttention(A)
    with torch.no_grad():
        for p in mod.parameters():
            p.add_(0.5 * torch.randn_like(p))
    held = torch.rand(A, R_) > 0.55
    held[5] = False                                        # a track no panel cell holds
    t_idx, c_idx = held.nonzero(as_tuple=True)
    N = t_idx.shape[0]
    xs = torch.rand(B, L_, N) * 3
    ms = torch.rand(B, N) > 0.2
    ms[1, c_idx == 2] = False                              # an "own cell" removed in window 1
    xs = xs * ms[:, None]
    xd = torch.zeros(B, L_, A, R_)
    xd[:, :, t_idx, c_idx] = xs
    md = torch.zeros(B, A, R_, dtype=torch.bool)
    md[:, t_idx, c_idx] = ms
    vis = torch.rand(B, L_, A) > 0.4
    u_t = torch.rand(B, L_, A) * 4 * vis
    want = _dense_reference(mod, u_t, vis, xd, md)
    got = mod(u_t, vis, xs, ms, t_idx, c_idx, R_)
    assert torch.allclose(got, want, rtol=1e-4, atol=1e-5), float((got - want).abs().max())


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
    # panel tracks: (track 1, cell 0) matches the query, (track 1, cell 1) does not; both hold track 0
    t_idx, c_idx = torch.tensor([1, 1, 0, 0]), torch.tensor([0, 1, 0, 1])
    rate = torch.zeros(B, L_, 4)
    rate[..., 0] = torch.expm1(torch.linspace(0, 3, L_)) / XP.SCALE
    rate[..., 1] = torch.expm1(torch.linspace(3, 0, L_)) / XP.SCALE
    rate[..., 2], rate[..., 3] = 5.0, 0.5
    mask = torch.ones(B, 4, dtype=torch.bool)
    f = mod(u_t, vis, rate, mask, t_idx, c_idx, R_)
    assert f.shape == (B, L_, A, 4)
    mix = torch.expm1(f[0, :, 0, 0])
    assert (mix > 4.0).float().mean() > 0.6               # mostly cell 0's value of track 0
    assert torch.all(f[0, :, 2, -1] == 0) and torch.all(f[0, :, 0, -1] == 1)
