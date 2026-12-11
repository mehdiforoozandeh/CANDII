"""t409 cross-cell context: default-off, start states, neighbour rules, fairness, init_from."""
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
from minicandi import cross_cell as XC  # noqa: E402
from minicandi import dataset as D  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.rungs import unet  # noqa: E402
from tools.t409 import neighbors as NB  # noqa: E402

BASE = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())


def _cfg(**kw) -> dict:
    return dict(BASE, context_bins=64, average_input=True, **kw)


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("t409")
    tables = synth.make_synthetic_tables(tmp)
    ds0 = D.OnionDataset(tables, "train", {"context_bins": 1})
    chrom = sorted(ds0.n_bins)[0]
    corr = tmp / "corr.tsv"
    NB.write_tsv(corr, ("m1", "m2", "assay", "r"), NB.corr_rows(ds0, chrom))
    return {"tables": tables, "corr": corr, "tmp": tmp, "ds0": ds0}


def _xcfg(env, **kw) -> dict:
    return _cfg(cross_cell="attention", cross_cell_corr=str(env["corr"]), cross_cell_k=3, **kw)


# ------------------------------------------------------------------- default-off
def test_absent_keys_build_nothing_and_add_no_batch_key(env):
    ds = D.OnionDataset(env["tables"], "train", _cfg(), seed=0)
    b = ds.batch(2, np.random.default_rng(0))
    assert "x_cross" not in b and ds.xcell is None
    m = unet.Model(_cfg())
    assert not any(k.startswith("xcell_") for k in m.state_dict())
    assert m.xcell_fusion is None


def test_cross_cell_does_not_change_the_trunk_width(env):
    base = unet.Model(_cfg())
    for fusion in XC.FUSIONS:
        m = unet.Model(_xcfg(env, cross_cell_fusion=fusion))
        assert m.width == base.width
        assert {k: v.shape for k, v in m.state_dict().items() if not k.startswith("xcell_")} \
            == {k: v.shape for k, v in base.state_dict().items()}


# ------------------------------------------------------------------- start states
def test_early_starts_as_the_mean_of_the_valid_cells():
    torch.manual_seed(0)
    B, L, A, K, Dt = 2, 5, 4, 3, 8
    mod = XC.CrossCellEarly(Dt, K)
    h = torch.randn(B, L, A, Dt)
    vis = torch.rand(B, L, A) > 0.3
    x = torch.rand(B, L, A, K) * 5
    mask = torch.rand(B, A, K) > 0.4
    out = mod(h, vis, x, mask)
    w = mask.float()[:, None]
    want = (x * w).sum(-1) / w.sum(-1).clamp_min(1.0)
    assert torch.allclose(out, want, atol=1e-6)


def test_intermediate_starts_as_identity():
    torch.manual_seed(0)
    B, L, A, K, d = 2, 64, 36, 3, 16
    mod = XC.CrossCellMid(d, A, K, 4)
    seq = torch.randn(B, L // 16, d)
    out = mod(seq, torch.rand(B, L, A, K), torch.rand(B, A, K) > 0.5, 16)
    assert torch.equal(out, seq)


def test_intermediate_out_start_is_identity_and_trains_at_once():
    torch.manual_seed(0)
    B, L, A, K, d = 2, 64, 36, 3, 16
    g = XC.CrossCellMid(d, A, K, 4)
    torch.manual_seed(0)
    o = XC.CrossCellMid(d, A, K, 4, start="out")
    seq = torch.randn(B, L // 16, d)
    x, m = torch.rand(B, L, A, K), torch.rand(B, A, K) > 0.2
    assert torch.equal(o(seq, x, m, 16), seq)
    for mod in (g, o):
        mod(seq, x, m, 16).pow(2).sum().backward()
    assert g.q.weight.grad.abs().max() == 0                      # zero gate: branch gets no gradient
    assert o.out.weight.grad.abs().max() > 0                     # zero out: the branch trains
    with pytest.raises(ValueError):
        XC.CrossCellMid(d, A, K, 4, start="half")


def _base_and_x(env, fusion):
    """A base model and a cross-cell model holding the base weights (init_from's load rule)."""
    torch.manual_seed(0)
    base = unet.Model(_cfg())
    torch.manual_seed(1)
    x = unet.Model(_xcfg(env, cross_cell_fusion=fusion))
    missing, unexpected = x.load_state_dict(base.state_dict(), strict=False)
    assert not unexpected and all(k.startswith("xcell_") for k in missing) and missing
    return base.eval(), x.eval()


def test_intermediate_model_equals_the_base_at_the_start(env):
    ds = D.OnionDataset(env["tables"], "train", _xcfg(env, cross_cell_fusion="intermediate"), 0)
    b = ds.batch(2, np.random.default_rng(0))
    base, x = _base_and_x(env, "intermediate")
    with torch.no_grad():
        o0, o1 = base(b), x(b)
    assert torch.equal(o0["mu"], o1["mu"]) and torch.equal(o0["n"], o1["n"])


def test_early_model_equals_the_base_when_the_cells_are_the_average(env):
    ds = D.OnionDataset(env["tables"], "train", _xcfg(env), 0)
    b = ds.batch(2, np.random.default_rng(0))
    b["x_cross"] = b["avg"][..., None].expand(*b["avg"].shape, 3).clone()
    b["x_cross_mask"] = torch.ones(*b["x_avail"].shape, 3, dtype=torch.bool)
    base, x = _base_and_x(env, "early")
    with torch.no_grad():
        o0, o1 = base(b), x(b)
    assert torch.allclose(o0["mu"], o1["mu"], rtol=1e-5, atol=1e-6)


def test_both_fusions_train_one_step(env):
    for fusion in XC.FUSIONS:
        cfg = _xcfg(env, cross_cell_fusion=fusion)
        ds = D.OnionDataset(env["tables"], "train", cfg, 0)
        b = ds.batch(2, np.random.default_rng(0))
        # synthetic cells can share one rate profile; distinct slots give the softmax a gradient
        b["x_cross"] = b["x_cross"] * (1 + torch.rand(b["x_cross"].shape[-1]))
        m = unet.Model(cfg).train()
        with torch.no_grad():   # the base starts with zero output layers: move them off zero
            for n, p in m.named_parameters():
                if not n.startswith("xcell_"):
                    p.add_(0.01 * torch.randn_like(p))
        loss = T.step_loss(m, b)
        loss.backward()
        g = [p.grad for n, p in m.named_parameters() if n.startswith("xcell_")]
        assert any(t is not None and t.abs().sum() > 0 for t in g), fusion


# ------------------------------------------------------------------- data side
def test_batch_keys_scale_and_fairness(env):
    ds = D.OnionDataset(env["tables"], "train", _xcfg(env), 0)
    b = ds.batch(3, np.random.default_rng(0))
    assert b["x_cross"].shape == (*b["x_counts"].shape, 3)
    assert b["x_cross_mask"].shape == (*b["x_avail"].shape, 3)
    assert b["x_cross"].dtype == torch.float32 and b["x_cross_mask"].dtype == torch.bool
    assert (b["x_cross"][~b["x_cross_mask"][:, None].expand_as(b["x_cross"])] == 0).all()
    pool = ds.xcell
    train_ids = set(ds.train_base.values())
    for meta in b["meta"]:
        nb = pool.neighbours(meta["cell"], meta["inputs"])
        for a, mids in nb.items():
            assert len(mids) == len(set(mids)) <= 3
            for m in mids:
                assert m in train_ids                      # only training tracks are read
                assert ds.rows[m]["cell"] != meta["cell"]  # never the window's own cell
                assert ds.rows[m]["assay"] == a
    # the Average's scale: one slot read back by hand
    meta = b["meta"][0]
    nb = pool.neighbours(meta["cell"], meta["inputs"])
    a, mids = next((a, m) for a, m in sorted(nb.items()) if m)
    want = ds._rate(mids[0], meta["chrom"], meta["start_bin"], ds.L)
    assert np.allclose(b["x_cross"][0, :, C.TRACK_INDEX[a], 0].numpy(), want, rtol=1e-6)


class _FakeDs:
    def __init__(self):
        self.rows = {m: {"cell": m.split(".")[0], "assay": m.split(".")[1]}
                     for m in ("c0.A", "c0.B", "c1.A", "c1.B", "c2.A", "c2.B", "c3.B")}
        self.train_base = {(r["cell"], r["assay"]): m for m, r in self.rows.items()}


def _pool(tmp_path, pool="empirical", onto=None):
    corr = tmp_path / "corr.tsv"
    NB.write_tsv(corr, ("m1", "m2", "assay", "r"), [
        {"m1": "c0.A", "m2": "c1.A", "assay": "A", "r": 0.2},
        {"m1": "c0.A", "m2": "c2.A", "assay": "A", "r": 0.9}])
    cfg = {"cross_cell_corr": str(corr), "cross_cell_k": 2, "cross_cell_pool": pool}
    if onto:
        p = tmp_path / "onto.tsv"
        NB.write_tsv(p, ("cell", "other", "score"), onto)
        cfg["cross_cell_ontology"] = str(p)
    return XC.NeighbourPool(_FakeDs(), cfg)


def test_empirical_rank_and_fallback_order(tmp_path):
    nb = _pool(tmp_path).neighbours("c0", ["c0.A"])
    assert nb["A"] == ["c2.A", "c1.A"]                 # higher r first
    assert nb["B"] == ["c2.B", "c1.B"]                 # unscored c3 after the scored cells


def test_ontology_rank_puts_close_cells_first(tmp_path):
    p = _pool(tmp_path, "ontology", [{"cell": "c0", "other": "c3", "score": 0.5},
                                     {"cell": "c0", "other": "c1", "score": 0.5}])
    nb = p.neighbours("c0", ["c0.A"])
    assert nb["B"] == ["c1.B", "c3.B"]                 # close cells, ties by empirical rank
    assert nb["A"] == ["c1.A", "c2.A"]                 # c1 close; c2 fills by empirical rank


def test_bad_settings_refused(tmp_path):
    with pytest.raises(ValueError):
        XC.enabled({"cross_cell": "regression"})
    with pytest.raises(ValueError):
        XC.settings({"cross_cell_fusion": "late"})
    with pytest.raises(ValueError):
        _pool(tmp_path, "ontology")                    # ontology without its table


def test_ontology_pairs():
    cells = [
        {"cell": "a", "term_id": "T1", "organ_slims": "blood;bodily fluid", "system_slims": "",
         "cell_slims": "leukocyte"},
        {"cell": "b", "term_id": "T2", "organ_slims": "blood", "system_slims": "",
         "cell_slims": "cancer cell"},
        {"cell": "c", "term_id": "T3", "organ_slims": "brain", "system_slims": "", "cell_slims": ""},
        {"cell": "d", "term_id": "T3", "organ_slims": "", "system_slims": "", "cell_slims": ""}]
    got = {(r["cell"], r["other"]): float(r["score"]) for r in NB.ontology_pairs(cells)}
    assert got[("a", "b")] == got[("b", "a")] == pytest.approx(1 / 4)
    assert got[("c", "d")] == 1.0                     # same term
    assert ("a", "c") not in got                      # no shared organ slim


# ------------------------------------------------------------------- init_from
def test_init_from_loads_the_base_and_refuses_other_keys(env, tmp_path):
    torch.manual_seed(0)
    base = unet.Model(_cfg())
    ck = {"state_dict": base.state_dict(), "config": _cfg(), "param_count": base.param_count(),
          "windows_seen": 0, "tables_sha256": "x", "git_sha": "x"}
    p = tmp_path / "ckpt.pt"
    torch.save(ck, p)
    x = unet.Model(_xcfg(env, cross_cell_fusion="intermediate"))
    T.init_from_checkpoint(x, p, torch.device("cpu"))
    sd = x.state_dict()
    assert all(torch.equal(sd[k], v) for k, v in base.state_dict().items())
    other = unet.Model(_cfg(n_levels=3))
    with pytest.raises((ValueError, RuntimeError)):
        T.init_from_checkpoint(other, p, torch.device("cpu"))


def test_config_keys_are_known():
    T.check_config_keys(_cfg(cross_cell="attention", cross_cell_fusion="early", cross_cell_k=8,
                             cross_cell_pool="ontology", cross_cell_corr="x",
                             cross_cell_ontology="y", init_from="z",
                             cross_cell_mid_start="out"))
