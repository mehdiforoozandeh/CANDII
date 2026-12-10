"""t406 F1: recover the depth N and fragment length d from a simulated MACS2 -log10 p track
(tools/t406/blindtruth.py). The simulation draws tags at a known depth, extends each to d bp, and writes
-log10 P(X > j; lam_bg) rounded to 5 decimals, with one region of raised control lambda."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.t406 import blindtruth as B  # noqa: E402

pytest.importorskip("scipy")

L = 3_000_000


def _track(d, N, seed=0, local=True):
    rng = np.random.default_rng(seed)
    lam = d * N / B.G
    n_tags = rng.poisson(N * L / B.G)
    starts = rng.integers(0, L - d, n_tags)
    diff = np.zeros(L + 1, np.int64)
    np.add.at(diff, starts, 1)
    np.add.at(diff, starts + d, -1)
    j = np.cumsum(diff)[:L]
    lamv = np.full(L, lam)
    if local:
        lamv[1_000_000:1_200_000] = lam * 1.7          # a control-driven stretch, off the floor ladder
    from scipy.special import gammainc
    v = -np.log10(np.maximum(gammainc(j + 1.0, lamv), 1e-300))
    return np.round(v, 5).astype(np.float32), lam


@pytest.mark.parametrize("d,N", [(205, 60e6), (150, 50e6), (180, 30e6)])
def test_recovers_lambda_d_and_depth(d, N):
    v, lam = _track(d, N)
    r = B.analyze_values({"chrS": v})
    assert abs(r["lambda_bg"] / lam - 1) < 2e-3
    assert r["d_step"] == d
    assert abs(math_log2(r["N_step"] / N)) < 0.01
    assert r["d_peak_ratio"] > 5


def math_log2(x):
    return float(np.log2(x))


def test_rung_index_marks_off_ladder():
    v, lam = _track(200, 40e6)
    j = B.rung_index(v, lam)
    assert (j[1_000_000:1_200_000] == -1).mean() > 0.9
    assert (j[:1_000_000] >= 0).mean() > 0.99


def test_lam_from_v0_roundtrip():
    for lam in (1.0, 2.78, 4.55):
        assert abs(B.lam_from_v0(float(B.vj(0, lam))) - lam) < 1e-9
