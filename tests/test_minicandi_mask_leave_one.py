"""miniCANDI `mask_scheme: leave_one` (t434 masking lead) on synthetic tables.

Claims: (1) the default config still gives the plans of the code before the scheme; (2) with
mask_loo_prob 1 every window of a cell with two or more tracks masks exactly one non-control track
and keeps every other track visible; (3) with mask_loo_prob q the leave-one share is about q plus
the uniform scheme's own share; (4) a missing or out-of-range mask_loo_prob raises.
"""
from __future__ import annotations

import hashlib
import json
import sys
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
#: the digest of tests/test_minicandi_mask_profile.py: 200 plans of the code before any scheme
REFERENCE_PLANS = "6302a2f746b353ec13753108f796cfe84fdc71cf4dd4c003d9348c6290874344"
BIG = ("DNase-seq", "H3K4me3", "H3K27ac", "H3K9ac", "H3K4me2", "H2AFZ", "H3K18ac", "H3K79me1",
       "H3K27me3", "H3K36me3", "H3K4me1", "H3K9me3", "H4K20me1", "H3K79me2", "H3K9me1",
       "H3K9me2", "H3F3A", C.CONTROL)


@pytest.fixture(scope="module")
def tables(tmp_path_factory) -> Path:
    return synth.make_synthetic_tables(tmp_path_factory.mktemp("onion"))


def _digest(ds, draws=200, seed=7) -> str:
    rng = np.random.default_rng(seed)
    h = hashlib.sha256()
    for _ in range(draws):
        h.update(json.dumps(ds.plan(rng), sort_keys=True, default=str).encode())
    return h.hexdigest()


def test_default_config_is_unchanged(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L}, seed=0)
    assert ds.config["mask_scheme"] == "uniform"
    assert not hasattr(ds, "mask_loo_prob")
    assert _digest(ds) == REFERENCE_PLANS


def test_uniform_ignores_the_leave_one_key(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L, "mask_loo_prob": 1.0}, seed=0)
    assert _digest(ds) == REFERENCE_PLANS


def test_prob_one_masks_exactly_one_non_control_track(tables):
    ds = D.OnionDataset(tables, "train", {"context_bins": L, "mask_scheme": "leave_one",
                                          "mask_loo_prob": 1.0}, seed=0)
    rng = np.random.default_rng(1)
    hit = set()
    for _ in range(2000):
        order = [BIG[i] for i in rng.permutation(len(BIG))]
        m = ds._masked_set("c", order, rng)
        assert len(m) == 1 and C.CONTROL not in m
        hit |= m
    assert hit == set(BIG) - {C.CONTROL}
    for _ in range(500):                       # whole plans: one imputation entry per window
        p = ds.plan(rng)
        kinds = [e[3] for e in p["entries"]]
        tracks = {a for c, a in ds.train_tracks if c == p["cell"]}
        if len(tracks) > 1 and any(a != C.CONTROL for a in tracks):
            assert kinds.count(C.KIND_IMPUTE) <= 1


def test_mixture_share(tables):
    q = 0.25
    ds = D.OnionDataset(tables, "train", {"context_bins": L, "mask_scheme": "leave_one",
                                          "mask_loo_prob": q}, seed=0)
    rng = np.random.default_rng(2)
    n = 8000
    one = sum(len(ds._masked_set("c", list(BIG), rng)) == 1 for _ in range(n))
    # the uniform scheme alone masks exactly one of 18 tracks in about 0.7% of windows
    assert abs(one / n - (q + (1 - q) * 0.0073)) < 0.02


@pytest.mark.parametrize("bad", [None, -0.1, 1.5])
def test_bad_prob_raises(tables, bad):
    cfg = {"context_bins": L, "mask_scheme": "leave_one"}
    if bad is not None:
        cfg["mask_loo_prob"] = bad
    with pytest.raises(ValueError):
        D.OnionDataset(tables, "train", cfg, seed=0)
