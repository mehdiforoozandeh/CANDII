"""Laptop tests of the library-enrichment transform on small synthetic arrays."""
import math

import numpy as np
import pytest

from t412.covfx import library as L

N = 20000


def _ctx(bg=True, seed=0):
    rng = np.random.default_rng(seed)
    valid = np.ones(N, bool)
    valid[:200] = False
    b = np.exp(rng.normal(0, 0.2, N)).astype(np.float32) if bg else None
    return {"chrom": "chrT", "res": 25, "valid": valid, "gc": np.full(N, 0.42, np.float32),
            "mapcls": np.zeros(N, np.int8), "eta": None, "bg": b}


def _signal(seed=1):
    rng = np.random.default_rng(seed)
    s = np.exp(rng.normal(0, 1.5, N))
    return s / s.mean()


def _rows():
    return ({"measurement_id": "A", "assay": "H3K4me3"}, {"measurement_id": "B", "assay": "H3K4me3"})


def test_contract():
    assert L.NAME == "library"
    assert L.COVARIATES == ("antibody", "donor", "log_enrich")
    assert L.STAGE == "rate"
    p = L.default_params()
    assert all(isinstance(v, float) for v in p.values())
    for k, (lo, hi) in L.PARAM_RANGES.items():
        assert lo < p[k] < hi or p[k] == 0.0
    r = L.random_params(np.random.default_rng(0))
    lo, hi = L.PARAM_RANGES["log_k"]
    assert lo <= r["log_k"] <= hi


def test_identity_same_cov():
    x = np.arange(N, dtype=np.float32)
    a, _ = _rows()
    np.testing.assert_array_equal(L.apply(x, a, a, _ctx()), x)


def test_k_one_is_identity():
    x = (_signal() * 5).astype(np.float32)
    a, b = _rows()
    np.testing.assert_allclose(L.apply(x, a, b, _ctx(), params={**L.default_params(), "log_k": 0.0}),
                               x, rtol=1e-6)


def test_total_kept_and_float32():
    x = (_signal() * 5).astype(np.float32)
    a, b = _rows()
    ctx = _ctx()
    for lk in (-1.0, 0.7):
        y = L.apply(x, a, b, ctx, params={**L.default_params(), "log_k": lk})
        assert y.dtype == np.float32
        v = ctx["valid"]
        assert y[v].sum() == pytest.approx(x[v].sum(), rel=1e-4)
        np.testing.assert_array_equal(y[~v], x[~v])
        assert (y >= 0).all()


def test_mixture_mechanism():
    """a = f S + (1-f) b  ->  b + k (a - b) = k f S + (1 - k f) b (no floor needed for k f < 1)."""
    ctx = _ctx()
    v = ctx["valid"]
    b = np.where(v, ctx["bg"], 0).astype(np.float64)
    b /= b[v].mean()
    s = _signal() * v
    s /= s[v].mean()
    f, k = 0.3, 2.0
    a = f * s + (1 - f) * b
    a_, b_ = _rows()
    y = L.apply(a, a_, b_, ctx, params={**L.default_params(), "log_k": math.log(k)})
    want = k * f * s + (1 - k * f) * b
    np.testing.assert_allclose(y[v], want[v], rtol=1e-4, atol=1e-6)


def test_weaker_shrinks_toward_background_without_control():
    ctx = _ctx(bg=False)
    x = _signal() * 10
    a, b = _rows()
    y = L.apply(x, a, b, ctx, params={**L.default_params(), "log_k": math.log(0.5)})
    v = ctx["valid"]
    assert np.var(y[v]) < np.var(x[v])
    np.testing.assert_allclose(y[v], 0.5 * x[v] + 0.5 * x[v].mean(), rtol=1e-5)


def test_floor_for_strong_k():
    ctx = _ctx(bg=False)
    x = np.zeros(N); x[::10] = 10.0
    a, b = _rows()
    y = L.apply(x, a, b, ctx, params={**L.default_params(), "log_k": math.log(5)})
    assert (y[ctx["valid"]] > 0).all()


def test_latent_log_enrich_overrides_params():
    ctx = _ctx()
    x = _signal() * 5
    a = {"measurement_id": "A", "log_enrich": 0.2}
    b = {"measurement_id": "B", "log_enrich": 0.9}
    y1 = L.apply(x, a, b, ctx, params={**L.default_params(), "log_k": -3.0})
    y2 = L.apply(x, {"measurement_id": "A"}, {"measurement_id": "B"}, ctx,
                 params={**L.default_params(), "log_k": 0.7})
    np.testing.assert_allclose(y1, y2, rtol=1e-5)


def test_draw_deterministic_under_seed():
    ctx = _ctx()
    x = _signal() * 5
    a, b = _rows()
    p = {**L.default_params(), "log_k": 0.4}
    d1 = L.apply(x, a, b, ctx, rng=np.random.default_rng(7), params=p)
    d2 = L.apply(x, a, b, ctx, rng=np.random.default_rng(7), params=p)
    assert np.issubdtype(d1.dtype, np.integer)
    np.testing.assert_array_equal(d1, d2)


@pytest.mark.parametrize("true_lk", [-0.8, 0.0, 0.6])
def test_fit_recovers_k_noise_free(true_lk):
    ctx = _ctx()
    v = ctx["valid"]
    b = np.where(v, ctx["bg"], 0).astype(np.float64)
    s = _signal() * v
    a = 50 * (0.3 * s / s[v].mean() + 0.7 * b / b[v].mean())
    a_, b_ = _rows()
    o = L.apply(a, a_, b_, ctx, params={**L.default_params(), "log_k": true_lk})
    p = L.fit([(a_, b_)], lambda r, c: a if r is a_ else o, lambda r, c: ctx, ("chrT",))
    assert p["log_k"] == pytest.approx(true_lk, abs=0.02)


def test_to_priors_floats():
    pr = L.to_priors(L.default_params())
    assert set(pr) == {"library.enrich_logsd", "view.snr_sd"}
    assert all(isinstance(v, float) for v in pr.values())


def _truth(n, seed=3):
    rng = np.random.default_rng(seed)
    valid = np.ones(n, bool)
    b = np.exp(rng.normal(0, 0.2, n))
    s = np.exp(rng.normal(0, 1.5, n // 40)).repeat(40)[:n]       # 1 kb-scale signal shape
    t = 0.3 * s / s.mean() + 0.7 * b / b.mean()
    ctx = {"chrom": "chrT", "res": 25, "valid": valid, "gc": np.full(n, 0.42, np.float32),
           "mapcls": np.zeros(n, np.int8), "eta": None, "bg": b.astype(np.float32)}
    return t, ctx


@pytest.mark.parametrize("depth_b", [2.0, 1.0])
def test_two_poisson_replicates_of_one_truth_fit_zero(depth_b):
    """Null control: two independent Poisson draws of one truth have true log k = 0. The fit must
    not read the regression to the mean of the noisy source as a shrink."""
    n = 400_000
    t, ctx = _truth(n)
    rng = np.random.default_rng(11)
    a = rng.poisson(2.0 * t).astype(np.float32)
    b = rng.poisson(depth_b * t).astype(np.float32)
    ra, rb = _rows()
    p = L.fit([(ra, rb)], lambda r, c: a if r is ra else b, lambda r, c: ctx, ("chrT",))
    assert abs(p["log_k"]) < 0.1
    # the directional 25 bp fit is the biased estimator the symmetric fit replaces
    assert L.fit_logk([a], [b], [ctx], block=1) < -0.2


def test_random_params_is_replicate_spread():
    rng = np.random.default_rng(0)
    d = np.array([L.random_params(rng)["log_k"] for _ in range(4000)])
    sd = math.sqrt(2) * L.default_params()["view_snr_sd"]
    assert abs(d.mean()) < 0.03
    assert d.std() == pytest.approx(sd, rel=0.06)
