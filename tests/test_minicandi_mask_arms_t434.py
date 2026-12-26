"""miniCANDI masking-protocol arms of crux t434 (exploration) on synthetic tables.

Claims: (1) with every arm key absent the training batches equal those of the code before the
arms (compared against the batches of a config that names the keys at their off values, and the
plan digest pinned in test_minicandi_mask_profile.py covers the plans); (2) a binomial split
gives an input and a target that add up to the native counts, at depths that add up to the
native depth, with kind 2; (3) a position mask hides the same bins of every visible track;
(4) co-masking hides the anchor's whole group; (5) class odds raise the masked share of a class.
"""
from __future__ import annotations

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

L = 64


@pytest.fixture(scope="module")
def tables(tmp_path_factory) -> Path:
    return synth.make_synthetic_tables(tmp_path_factory.mktemp("onion"))


def _batches(tables, cfg, n=6, seed=3):
    ds = D.OnionDataset(tables, "train", dict({"context_bins": L}, **cfg), seed=0)
    return [ds.batch(4, np.random.default_rng([seed, k])) for k in range(n)]


def test_absent_keys_leave_batches_unchanged(tables):
    a = _batches(tables, {})
    b = _batches(tables, {"split_prob": 0.0, "position_mask_prob": 0.0, "mask_comask_prob": 0.0,
                          "mask_class_odds": None, "mask_prob_schedule": None})
    for x, y in zip(a, b):
        for k in x:
            if torch.is_tensor(x[k]):
                assert torch.equal(x[k], y[k]), k


def test_split_is_a_partition_of_the_counts(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L, "split_prob": 1.0}, seed=0)
    ref = D.OnionDataset(tables, "train", {"context_bins": L}, seed=0)
    seen = 0
    for k in range(20):
        plan = ds.plan(np.random.default_rng([5, k]))
        win = ds.materialize(plan, np.random.default_rng([6, k]))
        for a, v_in, v_out, kind in plan["entries"]:
            if kind != C.KIND_SAME:
                continue
            t = C.TRACK_INDEX[a]
            q = win["meta"]["split"][a]
            native = ref.read(v_in, plan["chrom"], plan["start_bin"], L)
            if win["meta"].get("revcomp"):
                native = native[::-1]
            assert int(win["y_kind"][t]) == C.KIND_CORRECT
            assert not win["x_bin_mask"][:, t].any()
            assert np.array_equal((win["x_counts"][:, t] + win["y_counts"][:, t]).numpy(), native)
            d_in, d_out = float(win["c_in"][t, 0]), float(win["c_out"][t, 0])
            row = ref.rows[v_in]
            full = float(ref.encoder.c_out(row)[0])
            assert abs(2.0 ** d_in + 2.0 ** d_out - 2.0 ** full) < 1e-3 * 2.0 ** full
            assert abs(2.0 ** (d_in - full) - q) < 1e-3
            seen += 1
    assert seen > 10
    C.validate_batch(C.collate([win]))


def test_position_mask_is_shared_by_every_visible_track(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L, "position_mask_prob": 1.0,
                                           "position_mask_frac": 0.5,
                                           "position_mask_span_bins": 8}, seed=0)
    for k in range(20):
        b = ds.batch(1, np.random.default_rng([8, k]))
        vis = b["x_avail"][0]
        cols = b["x_bin_mask"][0][:, vis]
        if cols.shape[1] == 0:
            continue
        assert cols.any() and (cols == cols[:, :1]).all()
        assert (b["x_counts"][0][:, vis][cols] == 0).all()
        assert not b["x_bin_mask"][0][:, ~vis].any()


def test_comask_hides_the_group_of_the_anchor(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L, "mask_comask_prob": 1.0}, seed=0)
    hit = 0
    for k in range(200):
        plan = ds.plan(np.random.default_rng([9, k]))
        tracks = {e[0] for e in plan["entries"]}
        masked = {e[0] for e in plan["entries"] if e[3] == C.KIND_IMPUTE}
        for g in D.COMASK_GROUPS:
            in_g = tracks & set(g)
            if in_g and in_g <= masked and len(in_g) > 1:
                hit += 1
        assert len(tracks) < 2 or masked != tracks
    assert hit > 20


def test_class_odds_raise_the_masked_share(tables):
    def share(cfg):
        ds = D.OnionDataset(tables, "train", dict({"context_bins": L}, **cfg), seed=0)
        n = m = 0
        for k in range(600):
            for a, v_in, _, _ in ds.plan(np.random.default_rng([11, k]))["entries"]:
                if C.assay_class(a).startswith("accessibility"):
                    n += 1
                    m += v_in is None
        return m / max(n, 1)
    assert share({"mask_class_odds": {"accessibility": 9.0}}) > share({}) + 0.15


def test_schedule_moves_the_mask_rate(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L, "mask_prob_schedule":
                                           [[0.0, 0.05], [0.9, 0.95]]}, seed=0)

    def share():
        e = [x for k in range(300) for x in ds.plan(np.random.default_rng([12, k]))["entries"]]
        return sum(x[3] == C.KIND_IMPUTE for x in e) / len(e)
    ds.progress = 0.0
    lo = share()
    ds.progress = 1.0
    assert share() > lo + 0.4


def test_split_under_halves_keeps_the_stored_halves(tables):
    cfg = {"context_bins": L, "split_prob": 1.0, "train_halves": "pairs"}
    ds = D.OnionDataset(tables, "train", cfg, seed=0)
    seen = 0
    for k in range(20):
        plan = ds.plan(np.random.default_rng([5, k]))
        win = ds.materialize(plan, np.random.default_rng([6, k]))
        for a, v_in, v_out, kind in plan["entries"]:
            if kind != C.KIND_SAME:
                continue
            t = C.TRACK_INDEX[a]
            assert a in win["meta"]["halves_tracks"]
            assert int(win["y_kind"][t]) == C.KIND_CORRECT
            assert not win["x_bin_mask"][:, t].any()
            x, y = ds.read(v_in, plan["chrom"], plan["start_bin"], L, "pr1"), \
                ds.read(v_in, plan["chrom"], plan["start_bin"], L, "pr2")
            if win["meta"].get("revcomp"):
                x, y = x[::-1], y[::-1]
            assert np.array_equal(win["x_counts"][:, t].numpy(), x)
            assert np.array_equal(win["y_counts"][:, t].numpy(), y)
            seen += 1
    assert seen > 10
