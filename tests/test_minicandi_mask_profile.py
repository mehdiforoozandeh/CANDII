"""miniCANDI `mask_scheme: profile` (crux t407, sparse-input dropout) on synthetic tables.

Three claims: (1) the profile draws follow the configured (n_inputs, n_same) distribution among
the cells feasible for the window; (2) the default config gives the plans of the code before the
scheme; (3) the visible inputs are always a subset of the window cell's training tracks.
"""
from __future__ import annotations

import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from minicandi import contract as C  # noqa: E402
from minicandi import dataset as D  # noqa: E402
from minicandi import synth  # noqa: E402

L = 64
ARM_KEYS = {"mask_scheme", "mask_profile", "mask_profile_prob"}
#: retry 1 (foreman, 2026-12-08): the t403-corrected Average, beside tables eic_v1_3_1
AVERAGE_H5 = "/scratch/mforooz/onion/aux/eic_v1_3_1_average.h5"
#: retry 1: heldout_batches reads eic_v1_3's eval set (there is no eval/eic_v1_3_1)
EVALSET = "/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json"
CONFIG = _ROOT / "tools" / "minicandi" / "configs" / "t406" / "combo_w2x_ext_sparse_dropout.json"

#: sha256 of 200 `plan()` outputs (dataset seed 0, generator default_rng(7), config
#: {"context_bins": 64}) computed with tools/minicandi/dataset.py at origin/main 816b2922,
#: BEFORE the profile scheme was added, on synth.make_synthetic_tables(seed 0)
REFERENCE_PLANS = "6302a2f746b353ec13753108f796cfe84fdc71cf4dd4c003d9348c6290874344"

#: the blind input profile (t406 S1 `blind_profile.tsv`): (n_inputs, n_same) -> blind targets
BLIND_JOINT = {(1, 0): 22, (2, 0): 6, (2, 1): 1, (3, 0): 11, (3, 1): 3, (5, 2): 2, (9, 0): 2,
               (9, 4): 2, (12, 0): 2}

#: a 19-track cell: 2 accessibility, 6 narrow, 10 broad, the control. With a narrow anchor (5
#: other narrow, 13 of another class) every (n, k) cell of the blind profile is feasible
BIG_CELL = ("DNase-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K9ac", "H3K4me2", "H2AFZ",
            "H3K18ac", "H3K79me1", "H3K27me3", "H3K36me3", "H3K4me1", "H3K9me3", "H4K20me1",
            "H3K79me2", "H3K9me1", "H3K9me2", "H3F3A", C.CONTROL)
NARROW = tuple(a for a in BIG_CELL if C.assay_class(a) == "narrow_histone")


def _profile_cls(a: str):
    c = C.assay_class(a)
    return "accessibility" if c.startswith("accessibility") else (None if c == "control" else c)


@pytest.fixture(scope="module")
def tables(tmp_path_factory) -> Path:
    return synth.make_synthetic_tables(tmp_path_factory.mktemp("onion"))


def _profile_cfg(prob: float, joint=BLIND_JOINT) -> dict:
    return {"context_bins": L, "mask_scheme": "profile", "mask_profile_prob": prob,
            "mask_profile": [{"n_inputs": n, "n_same": k, "weight": w}
                             for (n, k), w in joint.items()]}


def _plan_digest(ds, draws: int = 200, seed: int = 7) -> str:
    rng = np.random.default_rng(seed)
    h = hashlib.sha256()
    for _ in range(draws):
        h.update(json.dumps(ds.plan(rng), sort_keys=True, default=str).encode())
    return h.hexdigest()


# ------------------------------------------------------------------------- (2) default unchanged


def test_default_config_gives_the_plans_of_the_code_before_the_scheme(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L}, seed=0)
    assert ds.config["mask_scheme"] == "uniform"
    assert "mask_profile" not in ds.config and "mask_profile_prob" not in ds.config
    assert _plan_digest(ds) == REFERENCE_PLANS


def test_explicit_uniform_ignores_profile_keys(tables):
    """The profile keys are read only under mask_scheme profile."""
    base = D.OnionDataset(tables, "train", {"context_bins": L}, seed=0)
    cfg = dict(_profile_cfg(1.0), mask_scheme="uniform")
    assert _plan_digest(D.OnionDataset(tables, "train", cfg, seed=0)) == _plan_digest(base)


def test_bad_profile_configs_raise(tables):
    for bad in ({"mask_profile_prob": 1.5}, {"mask_profile": []},
                {"mask_profile": [{"n_inputs": 1, "n_same": 2, "weight": 1}]},
                {"mask_profile": [{"n_inputs": 0, "n_same": 0, "weight": 1}]},
                {"mask_profile": [{"n_inputs": 1, "n_same": 0, "weight": 0}]}):
        with pytest.raises(ValueError):
            D.OnionDataset(tables, "train", dict(_profile_cfg(0.5), **bad))
    cfg = _profile_cfg(0.5)
    del cfg["mask_profile"]
    with pytest.raises(ValueError):
        D.OnionDataset(tables, "train", cfg)


# ------------------------------------------------------------------- (1) the profile distribution


def _nk(order, masked):
    """(n visible, n visible of the anchor's class); the anchor is the first non-control track."""
    anchor = next(a for a in order if a != C.CONTROL)
    vis = [a for a in order if a not in masked]
    assert anchor in masked
    return len(vis), sum(_profile_cls(a) == _profile_cls(anchor) for a in vis)


def test_profile_draws_match_the_configured_distribution(tables):
    ds = D.OnionDataset(tables, "train", _profile_cfg(1.0), seed=0)
    rng = np.random.default_rng(11)
    total = sum(BLIND_JOINT.values())
    got = Counter()
    draws = 20_000
    for _ in range(draws):
        anchor = NARROW[int(rng.integers(len(NARROW)))]
        rest = [a for a in BIG_CELL if a != anchor]
        order = [anchor] + [rest[i] for i in rng.permutation(len(rest))]
        got[_nk(order, ds._masked_set("c", order, rng))] += 1
    n = sum(got.values())
    assert n == draws
    assert set(got) == set(BLIND_JOINT)
    for cell, w in BLIND_JOINT.items():
        assert abs(got[cell] / n - w / total) < 0.02, (cell, got[cell] / n, w / total)


def test_infeasible_cells_are_dropped_and_weights_renormalised(tables):
    """A 4-track cell (DNase, H3K4me3, H3K27me3, control) with an H3K27me3 anchor: only cells
    with n_same 0 and n <= 3 are feasible: (1,0) 22, (2,0) 6, (3,0) 11 of 39."""
    ds = D.OnionDataset(tables, "train", _profile_cfg(1.0), seed=0)
    rng = np.random.default_rng(3)
    order = ["H3K27me3", "DNase-seq", "H3K4me3", C.CONTROL]
    got = Counter(_nk(order, ds._masked_set("c", order, rng)) for _ in range(20_000))
    assert set(got) == {(1, 0), (2, 0), (3, 0)}
    for cell, w in {(1, 0): 22, (2, 0): 6, (3, 0): 11}.items():
        assert abs(got[cell] / 20_000 - w / 39) < 0.02


def test_kept_inputs_follow_the_blind_pattern_priority(tables):
    """The S1 thinning priority: control first when n >= 2, then DNase-seq, ATAC-seq, H3K4me3,
    H3K27ac among the other class; H3K4me3, H3K27ac first among the same class."""
    cfg = _profile_cfg(1.0, {(1, 0): 1})
    ds = D.OnionDataset(tables, "train", cfg, seed=0)
    rng = np.random.default_rng(0)
    order = ["H3K27me3", C.CONTROL, "H3K4me3", "DNase-seq", "H3K36me3"]
    assert set(order) - ds._masked_set("c", order, rng) == {"DNase-seq"}
    ds = D.OnionDataset(tables, "train", _profile_cfg(1.0, {(3, 0): 1}), seed=0)
    assert set(order) - ds._masked_set("c", order, rng) == {C.CONTROL, "DNase-seq", "H3K4me3"}
    ds = D.OnionDataset(tables, "train", _profile_cfg(1.0, {(2, 1): 1}), seed=0)
    order = ["H3K4me3", "H3K9ac", "H3K27ac", C.CONTROL, "DNase-seq"]
    assert set(order) - ds._masked_set("c", order, rng) == {"H3K27ac", C.CONTROL}


def test_profile_prob_mixes_with_uniform(tables):
    """prob 0.5: about half of the windows of the big cell are a blind (n, k) cell exactly; the
    uniform scheme alone almost never hides all but one track of 16."""
    ds = D.OnionDataset(tables, "train", _profile_cfg(0.5, {(1, 0): 1}), seed=0)
    rng = np.random.default_rng(5)
    order = ["H3K27me3"] + [a for a in BIG_CELL if a != "H3K27me3"]
    one = sum(len(order) - len(ds._masked_set("c", order, rng)) == 1 for _ in range(4000))
    assert abs(one / 4000 - 0.5) < 0.03


# ------------------------------------------------------------- (3) visible inputs are available


@pytest.mark.parametrize("prob", [1.0, 0.5])
def test_visible_inputs_are_a_subset_of_the_cells_tracks(tables, prob):
    ds = D.OnionDataset(tables, "train", _profile_cfg(prob), seed=0)
    held = {c: {a for cc, a in ds.train_tracks if cc == c} for c in ds.train_cells}
    rng = np.random.default_rng(9)
    for _ in range(3000):
        p = ds.plan(rng)
        ins = [e[0] for e in p["entries"] if e[1] is not None]
        assert ins, p                                   # at least one input per window
        assert set(ins) <= held[p["cell"]]
        assert {e[0] for e in p["entries"]} <= held[p["cell"]]
    for _ in range(3000):
        cell = ds.train_cells[int(rng.integers(len(ds.train_cells)))]
        order = [a for a in sorted(held[cell])]
        order = [order[i] for i in rng.permutation(len(order))]
        masked = ds._masked_set(cell, order, rng)
        assert masked <= set(order)
        if prob == 1.0 and len(order) > 1:      # a profile draw always keeps n >= 1 inputs
            assert len(masked) < len(order)     # (uniform relies on plan()'s keep-one rule)


# -------------------------------------------------------------------------------- the arm config


def test_arm_config_differs_from_the_base_in_the_mask_keys_only():
    cfg = json.loads(CONFIG.read_text(encoding="utf-8"))
    base_path = CONFIG.parent.parent / "recipe" / "t401" / "combo_w2x_ext.json"
    if base_path.exists():
        base = json.loads(base_path.read_text(encoding="utf-8"))
        base["average_h5"] = AVERAGE_H5
        base["evalset"] = EVALSET
    else:                                    # the base lives on implementation/t401 (4f69cf35)
        base = {k: v for k, v in cfg.items() if k not in ARM_KEYS and not k.startswith("_")}
        assert len(base) == 24 and base["mask_mode"] == "token"   # the 23 keys of the base + evalset
    changed = {k for k in set(cfg) | set(base) if cfg.get(k) != base.get(k)}
    assert {k for k in changed if not k.startswith("_")} == ARM_KEYS
    assert cfg["mask_scheme"] == "profile" and cfg["mask_profile_prob"] == 0.5
    assert cfg["average_h5"] == AVERAGE_H5 and cfg["evalset"] == EVALSET
    joint = {(e["n_inputs"], e["n_same"]): e["weight"] for e in cfg["mask_profile"]}
    assert joint == BLIND_JOINT and sum(joint.values()) == 51
    from minicandi.train import check_config_keys
    check_config_keys(cfg)
