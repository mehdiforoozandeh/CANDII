"""t406 D5 blind-set diagnosis: the arithmetic helpers (no cluster data)."""
import numpy as np

from tools.t406 import blindset_diag as D


def test_chrom_contrib_sums_to_pearson():
    rng = np.random.default_rng(1)
    x = rng.gamma(1.0, 1.0, 1000)
    y = x + rng.normal(0, 1, 1000)
    parts = D.chrom_contrib(x, y, [300, 200, 500])
    assert len(parts) == 3
    assert abs(sum(parts) - D.pearson(x, y)) < 1e-12


def test_truth_stats_tail_shares():
    y = np.ones(10_000)
    y[:100] = 101.0                      # top 1 % holds 100 * 101 of 100 * 101 + 9900
    s = D.truth_stats(y)
    assert abs(s["top1_share"] - 10100 / (10100 + 9900)) < 1e-12
    assert abs(s["top1_peak"] - 101.0 / y.mean()) < 1e-9
    assert s["max"] == 101.0


def test_oracle_qmap_is_monotone_in_x():
    rng = np.random.default_rng(2)
    x = rng.normal(size=500)
    y = rng.gamma(0.5, 2.0, 500)
    q = D.oracle_qmap(x, y)
    assert np.allclose(np.sort(q), np.sort(y))
    o = np.argsort(x)
    assert np.all(np.diff(q[o]) >= 0)


def test_boot_spearman_deterministic_and_bounded():
    rng = np.random.default_rng(3)
    a = rng.normal(size=40)
    b = a + rng.normal(size=40)
    r1 = D.boot_spearman(a, b, n_boot=500)
    r2 = D.boot_spearman(a, b, n_boot=500)
    assert r1 == r2
    assert r1[1] <= r1[0] <= r1[2]
