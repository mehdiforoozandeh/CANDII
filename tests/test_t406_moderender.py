"""t406 E8: the NB-mode render (tools/t406/moderender.py)."""
import numpy as np
import pytest
from scipy.stats import nbinom

from tools.t406 import expectedp as X
from tools.t406 import moderender as M


def test_mode_zero_for_n_le_1():
    mu = np.array([0.0, 3.0, 50.0, 7.0, 2.0])
    n = np.array([0.5, 1.0, 0.0, 1e-6, 0.999])
    assert np.all(M.nb_mode(mu, n) == 0.0)
    assert np.all(M.shrink(n) == 0.0)


def test_mode_large_n_is_mu():
    mu = np.array([0.1, 3.0, 50.0, 400.0])
    np.testing.assert_allclose(M.nb_mode(mu, np.full(4, 1e9)), mu, rtol=1e-8)
    np.testing.assert_allclose(M.nb_mode(mu, np.full(4, 4.0)), 0.75 * mu)


@pytest.mark.parametrize("n", (2, 3, 5, 10, 40))
@pytest.mark.parametrize("mu", (1, 4, 9, 20, 75))
def test_mode_matches_integer_nb_mode(mu, n):
    """For integer n > 1, floor((n - 1) mu / n) is the NB mode (a pmf argmax); the smooth m is within 1."""
    m = float(M.nb_mode(np.array([float(mu)]), np.array([float(n)]))[0])
    want = np.floor((n - 1) * mu / n)
    assert abs(m - want) < 1.0
    k = np.arange(0, 20 * mu + 50)
    pmf = nbinom.pmf(k, n, n / (n + mu))
    assert pmf[int(want)] == pytest.approx(pmf.max(), rel=1e-9)  # ties when (n-1)mu/n is an integer
    assert abs(m - int(np.argmax(pmf))) <= 1.0 + 1e-9


def test_seed_mean_of_modes():
    rng = np.random.default_rng(0)
    mus = [rng.gamma(0.5, 3.0, 200) for _ in range(3)]
    ns = [rng.uniform(0.2, 6.0, 200) for _ in range(3)]
    got = M.seed_mean_mode(mus, ns)
    want = sum(mu * np.maximum(0.0, 1.0 - 1.0 / n) for mu, n in zip(mus, ns)) / 3.0
    np.testing.assert_allclose(got, want, rtol=1e-12)
    # the mean of modes, not the mode of the mean NB: differs when n varies by seed
    assert not np.allclose(got, M.nb_mode(np.mean(mus, 0), np.mean(ns, 0)))
    with pytest.raises(ValueError):
        M.seed_mean_mode([mus[0], mus[1][:10]], [ns[0], ns[1][:10]])


class _S:
    MACS2_GSIZE_HS = 2.7e9

    @staticmethod
    def macs2_lambda(lambda_bg, treat_pileup=None, control_pileup=None, ratio_treat2control=None):
        base = treat_pileup if control_pileup is None else control_pileup * ratio_treat2control
        return np.maximum(np.asarray(base, float).mean(), lambda_bg) * np.ones(len(base))


@pytest.mark.parametrize("chip", (True, False))
def test_render_with_mu_reproduces_plugin(chip):
    """render_point(mu) is bit-identical to expectedp.render_chrom's plug-in (the stored fair track)."""
    rng = np.random.default_rng(1)
    mu = rng.gamma(0.5, 2.0, 400)
    n = rng.uniform(0.5, 4.0, 400)
    if chip:
        sp = {"kT": 1.0, "kC": 1.0, "cov": {"depth_reads": 5e7, "extsize": 210.0,
                                             "control_depth_reads": 5e7, "control_extsize": 150.0}}
        ctl = rng.gamma(1.0, 1.0, 400)
    else:
        sp = {"kT": 1.0, "kC": 1.0, "cov": {"depth_reads": 5e7, "extsize": 150.0}}
        ctl = None
    plug, *_ = X.render_chrom(_S, mu, n, ctl, sp)
    got = M.render_point(_S, mu, ctl, sp)
    assert np.array_equal(got, plug)
    T = mu + X.EPS
    lam = X.lam_of(_S, T, ctl, sp["cov"])
    assert np.array_equal(got, X.plugin_score(T, lam))
    # the mode arm is lower or equal wherever lambda is fixed (ChIP: lambda from the control only)
    if chip:
        assert np.all(M.render_point(_S, M.nb_mode(mu, n), ctl, sp) <= got + 1e-12)


def test_ncheck_peaks_are_top_one_percent():
    y = np.arange(1000, dtype=float)
    n = np.where(y >= 990, 50.0, 0.5)
    mu = np.ones(1000)
    r = M.ncheck_row(n, mu, y)
    assert r["n_peak"] == 10 and r["peak_n_p50"] == 50.0 and r["bg_n_p50"] == 0.5
    assert r["peak_shrink_mean"] == pytest.approx(0.98) and r["bg_shrink_mean"] == 0.0
    assert r["bg_frac_n_le_1"] == 1.0 and r["peak_mode_over_mu"] == pytest.approx(0.98)


def test_gate_with_mode_arm_name():
    eff = []
    for s in ("pefold", "sparse"):
        for meas, v, lo in (("r2_raw", 0.1, 0.02), ("gwcorr", 0.0, -0.003)):
            eff.append({"set": s, "candidate": "mode", "reference": "fair", "measure": meas,
                        "value": v, "boot_lo": lo})
    meds = [{"set": s, "arm": a, "median_mse1obs": v} for s in ("pefold", "sparse")
            for a, v in (("fair", 10.0), ("mode", 9.0))]
    old = X.ARM
    try:
        X.ARM = M.ARM
        assert X.gate(eff, meds)["verdict"] == "pass"
    finally:
        X.ARM = old


def test_blind_path_reads_no_truth():
    src = (M.__file__ and open(M.__file__).read())
    body = src[src.index("def write_mode_h5"):src.index("# ---------------------------------------------------------------------------- tables")]
    for bad in ("load_truth", "score_cache", "truth_cache", "MOESM"):
        assert bad not in body
