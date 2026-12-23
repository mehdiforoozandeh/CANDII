"""t434 gz2: the config keys of the second-gazing variants.

`loss_track_scale` (losses.py): absent = today's loss bit for bit; the main term is the weighted
mean; a track with scale 0 gets no gradient. `average_drop_prob` (dataset.py): 0 = today's batches
(no random draw); 1 = every training window's Average is zero and nothing else changes. The gz2
configs load, pass `check_config`, differ from the holiday base only in their named keys, and name
only the complete tables.
"""
from __future__ import annotations

import json
import re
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
from minicandi import losses as LS  # noqa: E402
from minicandi import synth  # noqa: E402

L = 64
CFG = _ROOT / "tools/minicandi/configs/t434"
CORE = ["H3K4me3", "H3K4me1", "H3K27ac", "H3K27me3", "H3K9me3", "H3K36me3", "DNase-seq", "ATAC-seq", C.CONTROL]
EXPECT = {
    "longctx": {"context_bins", "n_levels", "batch_size", "windows_seen"},
    "longctx2048": {"context_bins", "n_levels"},
    "longctx_coarse": {"context_bins", "n_levels", "batch_size", "windows_seen", "multiscale_input",
                       "loss_multiscale", "loss_multiscale_weight", "loss_multiscale_fixed_size"},
    "coreassay": {"loss_track_scale"},
    "blindtask": {"loss_track_scale", "mask_scheme", "mask_profile", "mask_profile_prob"},
    "avgdrop": {"average_drop_prob"},
    "reqdrop": {"covariate_dropout"},
}


@pytest.fixture(scope="module")
def tables(tmp_path_factory) -> Path:
    return synth.make_synthetic_tables(tmp_path_factory.mktemp("gz2"))


@pytest.fixture(scope="module")
def pair(tables):
    """(out, batch): a random NB output with gradients on a real synthetic batch."""
    b = D.OnionDataset(tables, "train", {"context_bins": L}, 0).batch(4, np.random.default_rng(0))
    g = torch.Generator().manual_seed(0)
    shape = b["y_counts"].shape
    mu = (torch.rand(shape, generator=g) * 3 + 0.1).requires_grad_()
    n = (torch.rand(shape, generator=g) * 3 + 0.5).requires_grad_()
    return {"mu": mu, "n": n}, b


def test_track_scale_absent_is_the_default_loss(pair):
    out, b = pair
    a = LS.total_loss(out, b, {})[0]
    c = LS.total_loss(out, b, {"loss_track_scale": None})[0]
    assert torch.equal(a, c)
    one = LS.total_loss(out, b, {"loss_track_scale": {"default": 1.0, "tracks": {}}})[0]
    assert torch.allclose(a, one, rtol=1e-5)


def test_track_scale_is_a_weighted_mean(pair):
    out, b = pair
    cfg = {"loss_track_scale": {"default": 0.1, "tracks": {t: 1.0 for t in CORE}}}
    got = LS.total_loss(out, b, cfg)[0]
    mask = C.loss_mask(b)
    per = LS.nb_nll_per(out["n"], out["mu"], b["y_counts"])
    w = torch.tensor(LS.track_scale(cfg))[None, None, :].expand_as(mask)
    want = (per * w)[mask].sum() / w[mask].sum()
    assert torch.allclose(got, want, rtol=1e-5)
    assert LS.track_scale(cfg)[C.TRACK_INDEX["H3K4me3"]] == 1.0
    assert LS.track_scale(cfg)[C.TRACK_INDEX["H3K9ac"]] == 0.1
    assert LS.track_scale(cfg)[C.CONTROL_INDEX] == 1.0


def test_track_scale_zero_gives_no_gradient(pair):
    out, b = pair
    mask = C.loss_mask(b)
    present = [t for t in range(C.A) if mask[..., t].any()]
    assert len(present) >= 2
    keep = C.TRACKS[present[0]]
    cfg = {"loss_track_scale": {"default": 0.0, "tracks": {keep: 1.0}}}
    loss = LS.total_loss(out, b, cfg)[0]
    (g,) = torch.autograd.grad(loss, out["mu"])
    assert g[..., present[0]].abs().sum() > 0
    others = [t for t in range(C.A) if t != present[0]]
    assert g[..., others].abs().sum() == 0


@pytest.mark.parametrize("bad", [{"default": 0.1}, {"default": -1, "tracks": {}}, {"default": 1, "tracks": {"nope": 1}},
                                 {"default": 0, "tracks": {}}, [1, 2], {"default": 1, "tracks": {"H3K4me3": True}}])
def test_track_scale_refuses(bad):
    with pytest.raises(ValueError):
        LS.check_config({"loss_track_scale": bad})


def _same(a: dict, b: dict, skip=()) -> bool:
    return all(torch.equal(a[k], b[k]) for k in a if torch.is_tensor(a[k]) and k not in skip)


def test_average_drop_default_draws_nothing(tables):
    base = {"context_bins": L, "average_input": True}
    a = D.OnionDataset(tables, "train", base, 0).batch(6, np.random.default_rng(3))
    z = D.OnionDataset(tables, "train", dict(base, average_drop_prob=0.0), 0).batch(6, np.random.default_rng(3))
    assert _same(a, z) and float(a["avg"].abs().sum()) > 0


def test_average_drop_one_hides_only_the_average(tables):
    base = {"context_bins": L, "average_input": True}
    ds = D.OnionDataset(tables, "train", dict(base, average_drop_prob=1.0), 0)
    rng = np.random.default_rng(3)
    plan = ds.plan(rng)
    win = ds.materialize(plan, rng)
    assert float(win["avg"].abs().sum()) == 0 and win["meta"]["average_dropped"]
    ref = D.OnionDataset(tables, "train", base, 0)
    rng = np.random.default_rng(3)
    w0 = ref.materialize(ref.plan(rng), rng)
    assert float(w0["avg"].abs().sum()) > 0
    for k in ("x_counts", "y_counts", "x_avail", "y_avail", "c_in", "c_out"):   # before the dropout draw
        assert torch.equal(win[k], w0[k]) or "revcomp" in win["meta"] or "revcomp" in w0["meta"]


def test_average_drop_rate_and_range(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L, "average_input": True, "average_drop_prob": 0.3}, 0)
    rng = np.random.default_rng(5)
    hit = sum(bool(ds.materialize(ds.plan(rng), rng)["meta"].get("average_dropped")) for _ in range(300))
    assert 60 <= hit <= 120                                  # 0.3 x 300 = 90, sd 7.9
    with pytest.raises(ValueError):
        D.OnionDataset(tables, "train", {"context_bins": L, "average_drop_prob": 1.5}, 0)


@pytest.mark.parametrize("variant", sorted(EXPECT))
@pytest.mark.parametrize("role", ["trainonly", "trainval"])
def test_gz2_configs(variant, role):
    p = CFG / "gz2" / f"{variant}_{role}.json"
    cfg = json.loads(p.read_text())
    base = json.loads((CFG / "holiday" / f"base_{role}.json").read_text())
    LS.check_config(cfg)
    diff = {k for k in set(cfg) | set(base) if not k.startswith("_") and cfg.get(k) != base.get(k)}
    assert diff == EXPECT[variant]
    text = p.read_text()
    assert not re.search(r"t434_rebuild/|eic_v1_[0-6]", text)
    if "context_bins" in diff:                               # same optimizer steps as the base
        assert cfg["windows_seen"] // cfg["batch_size"] in (20000, 10000)
        assert 16384 % cfg["context_bins"] == 0              # board (4) regions tile exactly


def test_longctx_model_fills_a_board4_store(tmp_path):
    """The long-context config (5 levels) through the board (4) prediction store at the relation
    of the full-scale run: 4 windows per region, inference batch 4 (the legacy cut), eval mode."""
    from minicandi import registry as R
    from minicandi.dataset import tables_sha256
    from onion_eval import evalset as E
    from onion_eval import predict_store as P
    from onion_eval import score as S
    val = ((0, "H3K4me3"), (1, "H3K4me3"), (3, "H3K27ac"), (6, "H3K27me3"), (7, "chipseq-control"))
    t = synth.make_synthetic_tables(tmp_path, n_cells=8, val_tracks=val, blind_tracks=())
    out = tmp_path / "eval" / "synth" / "evalset.json"
    ev = E.build(t, out, n_regions=2, n_fit_regions=1, region_bins=256, seed=0)
    ev["correction_pairs"] = ev["correction_pairs"][:2]
    out.write_text(json.dumps(ev))
    table = tmp_path / "mm_tracks.tsv"
    table.write_text("measurement_id\textsize\tremoval_reads\n")
    cfg = json.loads((CFG / "gz2" / "longctx_trainonly.json").read_text())
    assert cfg["n_levels"] == 5 and 16384 // cfg["context_bins"] == cfg["batch_size"] == 4
    for k in ("nodedup_base_view", "average_h5", "heldout_loss"):
        cfg.pop(k)
    cfg.update(context_bins=64, mm_track_table=str(table))
    torch.manual_seed(0)
    m = R.build_model(cfg)
    g = torch.Generator().manual_seed(0)
    with torch.no_grad():
        for p in m.parameters():
            p.add_(0.05 * torch.randn(p.shape, generator=g))
    sc = S.Scorer(out, main="model", model=m.eval(), config=cfg, run_tables_sha256=tables_sha256(t),
                  n_boot=0, guardrail_windows=8, log=lambda *a: None)
    assert sc.tile_bs == 4 and sc.rb // sc.L == 4
    reqs = P.requests(sc)
    P.predict(sc, reqs, tmp_path / "store", sc.tile_bs, guardrail=False)
    st = P.PredictionStore.for_scorer(tmp_path / "store", sc)
    assert st.complete(reqs)
    got = st.read(reqs[0]["key"])
    assert got["mu"].shape == (2, 256) and np.isfinite(got["mu"]).all() and np.isfinite(got["n"]).all()
