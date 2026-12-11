"""t406 E7: the expected p-value render (tools/t406/expectedp.py)."""
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import nbinom, poisson

from tools.t406 import expectedp as X
from tools.t406 import truthmatched as TM

SRC = Path(__file__).resolve().parents[1] / "tools" / "t406" / "expectedp.py"


def _direct(T, n, lam, kmax=4000):
    """Brute-force E over NB(size n, mean T) of -log10 P(Poisson(lam) > k), k = 0..kmax."""
    k = np.arange(kmax + 1)
    p = n / (n + T)
    pmf = nbinom.pmf(k, n, p)
    from candi.store.pval_from_counts import log10_upper_tail
    s = log10_upper_tail(k, np.full(k.size, float(lam)))
    keep = pmf > 0
    return float(np.sum(pmf[keep] * s[keep]) / np.sum(pmf))


@pytest.mark.parametrize("T,n,lam", [(0.3, 2.4, 0.5), (5.0, 0.1, 1.2), (40.0, 8.0, 3.0), (1.0, 50.0, 2.0),
                                     (12.0, 1.0, 12.0)])
def test_matches_brute_force(T, n, lam):
    got, info = X.expected_score(np.array([T]), np.array([n]), np.array([lam]))
    assert got[0] == pytest.approx(_direct(T, n, lam), rel=1e-5, abs=1e-6)
    assert info["n_clipped"] == 0


def test_degenerate_nb_equals_plugin():
    """A point-mass NB (mean -> 0: all mass at k = 0 = floor(T)) gives E[g] = g(E)."""
    T = np.full(5, 1e-9)
    lam = np.array([0.1, 0.5, 1.0, 3.0, 10.0])
    for n in (0.5, 2.0, 100.0):
        e, _ = X.expected_score(T, np.full(5, n), lam)
        np.testing.assert_allclose(e, X.plugin_score(T, lam), rtol=1e-6, atol=1e-9)


def test_poisson_limit_and_jensen():
    """Large n: the NB is Poisson(T); E[g] >= g(floor(T)) - small (convex score) on typical peaks."""
    T = np.array([10.0, 30.0, 80.0])
    lam = np.array([1.0, 2.0, 3.0])
    e, _ = X.expected_score(T, np.full(3, 1e6), lam)
    for i in range(3):
        k = np.arange(400)
        pm = poisson.pmf(k, T[i])
        sc = -np.log10(np.maximum(poisson.sf(k, lam[i]), 1e-300))
        want = np.sum(np.where(pm > 0, pm * sc, 0.0))
        assert e[i] == pytest.approx(want, rel=1e-4)
    assert np.all(e >= X.plugin_score(T, lam) - 1e-9)


@pytest.mark.parametrize("n", (0.05, 1.0, 10.0))
def test_monotone_in_mu(n):
    T = np.geomspace(1e-4, 300.0, 60)
    lam = np.full(T.size, 1.5)
    e, _ = X.expected_score(T, np.full(T.size, n), lam)
    assert np.all(np.diff(e) >= -1e-9)


def test_tail_bound_and_clip():
    e1, i1 = X.expected_score(np.array([3.0]), np.array([1e-5]), np.array([1.0]))
    assert i1["n_clipped"] == 1 and np.isfinite(e1[0])
    with pytest.raises(ValueError):
        X.expected_score(np.array([0.0]), np.array([1.0]), np.array([1.0]))


def test_calibration_is_uniform_for_true_nb():
    rng = np.random.default_rng(0)
    mu = rng.gamma(1.0, 2.0, 40_000)
    n = rng.uniform(0.3, 5.0, mu.size)
    k = rng.negative_binomial(n, n / (n + mu))
    u = X.randomized_pit(k, mu, n, rng)
    c = X.calib_row(u)
    assert c["cover50"] == pytest.approx(0.5, abs=0.01) and c["cover90"] == pytest.approx(0.9, abs=0.01)
    assert all(abs(c[f"pit{i}"] - 0.1) < 0.01 for i in range(10))


def test_blind_path_reads_no_truth():
    """The blind subcommand reads predictions, the control, the average control and the truth-matched
    entry; only score_entry (the scorer) reads truth, after the track is written."""
    src = SRC.read_text()
    body = src[src.index("def cmd_blind"):src.index("# ---------------------------------------------------------------------------- tables")]
    pre_score = body[:body.index("score_ext")]
    for bad in ("load_truth", "score_cache", "truth_cache", "moesm2/", "MOESM"):
        assert bad not in pre_score
    # the spec is class-level only (truthmatched.spec reads SPEC_FIELDS)
    assert set(TM.SPEC_FIELDS) == {"assay_class", "route", "extsize", "control_extsize"}


def test_render_chrom_with_stub_sfc():
    """render_chrom: lambda from the control (ChIP) or from T (no control); plug-in = floor rule."""
    class S:
        MACS2_GSIZE_HS = 2.7e9

        @staticmethod
        def macs2_lambda(lambda_bg, treat_pileup=None, control_pileup=None, ratio_treat2control=None):
            base = treat_pileup if control_pileup is None else control_pileup * ratio_treat2control
            return np.maximum(np.asarray(base, float).mean(), lambda_bg) * np.ones(len(base))
    rng = np.random.default_rng(1)
    mu = rng.gamma(0.5, 2.0, 500)
    n = rng.uniform(0.5, 4.0, 500)
    sp = {"kT": 1.68, "kC": 1.2, "cov": {"depth_reads": 6e7, "extsize": 210.0,
                                         "control_depth_reads": 6e7, "control_extsize": 150.0}}
    plug, exp, lam, T, _, _ = X.render_chrom(S, mu, n, rng.gamma(1.0, 1.0, 500), sp)
    np.testing.assert_allclose(T, mu * 1.68 + X.EPS)
    np.testing.assert_allclose(plug, -np.log10(poisson.sf(np.floor(T), lam)), rtol=1e-9)
    assert exp.shape == plug.shape and np.all(np.isfinite(exp))
    sp2 = {"kT": 0.97, "kC": 1.0, "cov": {"depth_reads": 1e8, "extsize": 73.0}}
    plug2, _, lam2, _, _, _ = X.render_chrom(S, mu, n, None, sp2)
    assert np.all(lam2 >= 73.0 * 1e8 / 2.7e9 - 1e-12)


def test_verdict_rule():
    def cb(m2, m4):
        return [{"board": "moesm2", "stat": "position_all_published", "tm": 11, "expectedp": m2},
                {"board": "moesm4", "stat": "position_all_published", "tm": 9, "expectedp": m4}]
    assert X.verdict(cb(10, 9)) == "helps"
    assert X.verdict(cb(11, 9)) == "does not help"
    assert X.verdict(cb(10, 10)) == "does not help"
