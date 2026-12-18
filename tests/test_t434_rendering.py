"""t434 rendering lead: the continuous Poisson tail equals the frozen integer tail at integers,
is increasing between them, and inverts."""
import numpy as np

from candi.store.pval_from_counts import log10_upper_tail
from tools.t434.rendering import invert_cont, neglog10_tail_cont


def test_continuous_tail_matches_integer_tail():
    lam = np.array([0.5, 1.5, 2.0, 5.0, 20.0, 100.0, 1.5, 2.0, 1.0])
    k = np.array([0, 1, 3, 7, 30, 90, 200, 1000, 5000])
    a = log10_upper_tail(k, lam.copy())
    b = neglog10_tail_cont(k.astype(float), lam)
    np.testing.assert_allclose(b, a, rtol=1e-9, atol=1e-9)


def test_continuous_tail_increasing_and_invertible():
    x = np.linspace(0, 6, 61)
    g = neglog10_tail_cont(x, np.full(x.shape, 1.5))
    assert np.all(np.diff(g) > 0)
    lam = np.array([1.5, 2.0, 3.0, 1.0])
    x0 = np.array([0.3, 2.7, 50.2, 800.0])
    np.testing.assert_allclose(invert_cont(neglog10_tail_cont(x0, lam), lam), x0, rtol=1e-6)
