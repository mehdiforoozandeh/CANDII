"""The production converter (tools/epi4d_build/convert.py) reproduces the frozen recipe's strand step and pileup
exactly, and its starts table holds every read once."""
import os
import sys

import numpy as np
import pytest

pytest.importorskip("numba")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools", "epi4d_build"))
import convert as C  # noqa: E402
R = C.R


def _reads(G=200_000, n=3000, seed=1):
    rng = np.random.default_rng(seed)
    x = np.zeros(G, np.int32)
    np.add.at(x, rng.integers(0, G - 300, n), 1)
    np.add.at(x, rng.integers(50_000, 50_400, 400), 1)   # a peak, so the sparse gate matters
    return x


@pytest.mark.parametrize("pe", [False, True])
def test_strand_split_equals_recipe(pe):
    n = _reads(); L, d = 50, 180
    x, pos, plus, cnt = C.strand_split(n, L, d, "chip", pe, {})
    if pe:
        ref = R.extend_bins_pe(n, L, d, seed=19, **R.MATE_DEFAULT)
    else:
        ref = R.extend_bins(n, L, d, "chip", "localp1", seed=19, frag_for_local=d)
    assert np.array_equal(x, ref)
    assert cnt.sum() == n.sum() and (plus <= cnt).all() and (plus >= 0).all()


def test_random_variant_seed_18():
    n = _reads(seed=2)
    x, *_ = C.strand_split(n, 50, 200, "dnase", False, {})
    assert np.array_equal(x, R.extend_bins(n, 50, 200, "dnase", "random", seed=18, frag_for_local=200))


def test_starts_hold_every_read():
    n = _reads(seed=3); L = 36
    _, pos, plus, cnt = C.strand_split(n, L, 170, "chip", True, {})
    s = C.starts_bins(pos, plus, cnt, L, n.size)
    assert s.shape == (n.size // 25, 2)
    assert s.sum() == n.sum()


def test_mask_class():
    assert [C.mask_class(L) for L in (30, 36, 49, 50, 76, 101, 150)] == [36, 36, 36, 50, 75, 100, 100]
