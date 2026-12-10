"""tools/t412/libvar.py (plan v6, chunk C16): the draw and the fit, on arrays made here."""
import math

import numpy as np
import pytest

from t412 import libvar as LV


def _acf(y, lag):
    a, b = y[:-lag] - y.mean(), y[lag:] - y.mean()
    return float((a * b).mean() / y.var())


def _corr_len(y, max_lag):
    """First lag (bins) where the autocorrelation drops below 1/e."""
    for L in range(1, max_lag):
        if _acf(y, L) < math.exp(-1):
            return L
    return max_lag


@pytest.mark.parametrize("which", ["field", "peak"])
def test_draw_mean_logsd_and_scale(which):
    n = 4_000_000
    eta = np.ones(n, np.float32)
    valid = np.ones(n, bool)
    sd, scale_bp = 0.4, 20000.0 if which == "field" else 2000.0
    args = (0.0, 1.0, sd, scale_bp) if which == "field" else (sd, scale_bp, 0.0, 1.0)
    m = LV.draw(np.random.default_rng(3), eta, valid, *args)
    assert m.dtype == np.float32 and (m > 0).all()
    assert abs(float(m.mean()) - 1.0) < 1e-5
    lm = np.log(m.astype(np.float64))
    assert abs(lm.std() / sd - 1.0) < 0.15
    ell = _corr_len(lm, int(4 * scale_bp / 25))
    assert abs(ell * 25 / scale_bp - 1.0) < 0.15


def test_draw_zero_sds_return_ones():
    rng = np.random.default_rng(0)
    m = LV.draw(rng, np.random.default_rng(1).gamma(1, 1, 5000), np.ones(5000, bool),
                0.0, 2000.0, 0.0, 30000.0)
    assert m.dtype == np.float32 and (m == 1).all()


def test_draw_deterministic_under_seed_and_mean_over_valid():
    n = 200_000
    eta = np.random.default_rng(1).gamma(0.5, 2.0, n)
    valid = np.random.default_rng(2).random(n) > 0.1
    a = LV.draw(np.random.default_rng(7), eta, valid, 0.3, 3000.0, 0.2, 40000.0)
    b = LV.draw(np.random.default_rng(7), eta, valid, 0.3, 3000.0, 0.2, 40000.0)
    c = LV.draw(np.random.default_rng(8), eta, valid, 0.3, 3000.0, 0.2, 40000.0)
    assert np.array_equal(a, b) and not np.array_equal(a, c)
    assert abs(float(a[valid].astype(np.float64).mean()) - 1.0) < 1e-5


def test_peak_weight_leaves_background_alone():
    n = 400_000
    eta = np.full(n, 0.2)
    for i in range(0, n, 4000):
        eta[i:i + 400] = 50.0
    w = LV.peak_weight(eta, np.ones(n, bool))
    assert w.max() == 1.0 and w[200] == 1.0 and w[2000] < 0.05


def _average(n, rng):
    """A mean-1 Average with a smooth background and peaks."""
    bg = np.exp(0.5 * LV.exp_field(rng, n, 2000))
    pk = np.zeros(n)
    pos = rng.choice(n, n // 2000, replace=False)
    pk[pos] = rng.gamma(2.0, 30.0, pos.size)
    pk = LV.box_mean(pk, 21) * 21
    a = bg + pk
    return a / a.mean()


def _sim_tracks(n_tracks, field_sd, field_scale_bp, seed=0, n=4_000_000, depth=3.0):
    rng = np.random.default_rng(seed)
    A = _average(n, rng)
    valid = np.ones(n, bool)
    valid[1_000_000:1_020_000] = False
    out = []
    for t in range(n_tracks):
        r = np.random.default_rng([seed, t])
        m = LV.draw(r, A, valid, 0.0, 1.0, field_sd, field_scale_bp)
        x = r.poisson(A * m * depth * valid).astype(np.float64)
        p1 = r.binomial(x.astype(np.int64), 0.5).astype(np.float64)
        out.append({"x": x, "A": A, "b": None, "p1": p1, "p2": x - p1, "valid": valid})
    return out


def test_fit_recovers_field_logsd_after_noise_floor():
    sd, scale = 0.3, 30000.0
    fit = LV.fit_tracks(_sim_tracks(4, sd, scale, depth=0.5))
    assert abs(fit["field_logsd"] / sd - 1.0) < 0.20
    assert 1e4 <= fit["field_scale_bp"] <= 1e5
    # the floor is real at this depth: the raw residual SD is above the field SD
    assert fit["noise_floor_logsd_10kb"] > 0
    assert fit["peak_logsd"] < 0.15


def test_fit_on_average_alone_gives_no_field():
    fit = LV.fit_tracks(_sim_tracks(3, 0.0, 30000.0, seed=1, depth=0.5))
    assert fit["field_logsd"] < 0.06


def test_to_priors_keys():
    fit = {"assays": {"H3K4me3": {"peak_logsd": 0.2, "peak_scale_bp": 2000.0,
                                  "field_logsd": 0.3, "field_scale_bp": 30000.0}}}
    p = LV.to_priors(fit)
    assert p["library.var_model"] == "fitted"
    assert p["library.field_scale_bp.H3K4me3"] == 30000.0 and len(p) == 5


def test_block_cov_limits():
    assert abs(LV.block_cov(1e9, 1e4, 0) - 1.0) < 1e-3
    assert abs(LV.block_cov(1e9, 1e4, 1e4) - 1.0) < 1e-3
    assert LV.block_cov(1e3, 1e4, 0) < 0.25


def test_synth_counts_total():
    n = 100_000
    lam = np.random.default_rng(0).gamma(1, 1, n)
    x = LV.synth_counts(np.random.default_rng(1), lam, np.ones(n, bool), 5e5, 8)
    assert abs(x.sum() / 5e5 - 1) < 0.02
