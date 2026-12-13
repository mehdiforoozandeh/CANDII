"""Laptop tests of the depth transform (tools/t412/covfx/depth.py) on small synthetic arrays."""
import numpy as np
import pytest

from t412.covfx import common, depth
from t412.covfx import validate_depth as vd

N = 20000


def _row(mid, reads, **kw):
    return {"measurement_id": mid, "experiment": "E1", "assay": "H3K27ac", "in_eic": "train",
            "depth_reads": str(reads), **kw}


def _ctx():
    return {"chrom": "chr1", "res": 25, "valid": np.ones(N, bool), "gc": np.full(N, 0.4, np.float32),
            "mapcls": np.zeros(N, np.int8), "eta": None, "bg": None}


def _x(seed=0):
    rng = np.random.default_rng(seed)
    return rng.negative_binomial(2, 2 / (2 + 6.0), N).astype(np.float32)


BASE, HALF, EIGHTH = _row("b", 8_000_000), _row("h", 4_000_000), _row("e", 1_000_000)


def test_contract():
    assert depth.NAME == "depth"
    assert depth.STAGE == "units"
    assert "log2_depth" in depth.COVARIATES
    for k, (lo, hi) in depth.PARAM_RANGES.items():
        assert lo < hi
    p = depth.default_params()
    assert all(isinstance(k, str) and isinstance(v, float) for k, v in p.items())
    rp = depth.random_params(np.random.default_rng(0))
    for k, v in rp.items():
        lo, hi = depth.PARAM_RANGES[k]
        assert lo <= v <= hi


def test_identity_same_cov():
    x = _x()
    assert depth.apply(x, BASE, BASE, _ctx()) is x
    assert depth.apply(x, BASE, dict(BASE), _ctx(), rng=np.random.default_rng(1)) is x


def test_expected_value():
    x = _x()
    y = depth.apply(x, BASE, HALF, _ctx())
    assert y.dtype == np.float32
    np.testing.assert_allclose(y, 0.5 * x, rtol=1e-6)


def test_log2_depth_key_preferred():
    a = {"log2_depth": "3.0", "depth_reads": "1"}
    b = {"log2_depth": "1.0", "depth_reads": "1"}
    assert depth.fraction(a, b) == pytest.approx(0.25)


def test_binomial_draw_mean_and_variance():
    x = np.full(200000, 40.0)
    y = depth.apply(x, BASE, EIGHTH, None, rng=np.random.default_rng(3))
    assert y.dtype == np.int64
    assert np.all(y <= x)
    assert y.mean() == pytest.approx(5.0, rel=0.01)
    assert y.var() == pytest.approx(40 * 0.125 * 0.875, rel=0.03)    # binomial, not Poisson


def test_thinning_never_exceeds_parent_and_zero_stays_zero():
    x = _x(5)
    y = depth.apply(x, BASE, HALF, _ctx(), rng=np.random.default_rng(0))
    assert np.all(y <= x)
    assert np.all(y[x == 0] == 0)


def test_nested_thinning_composes():
    """Thinning by 1/2 twice has the distribution of thinning by 1/4 once."""
    x = np.full(200000, 32.0)
    a = depth.apply(depth.apply(x, BASE, HALF, None, rng=np.random.default_rng(1)).astype(float),
                    HALF, _row("q", 2_000_000), None, rng=np.random.default_rng(2))
    b = depth.apply(x, BASE, _row("q", 2_000_000), None, rng=np.random.default_rng(3))
    assert a.mean() == pytest.approx(b.mean(), rel=0.01)
    assert a.var() == pytest.approx(b.var(), rel=0.03)


def test_upsampling_adds_reads():
    x = np.full(100000, 10.0)
    y = depth.apply(x, HALF, BASE, None, rng=np.random.default_rng(0))
    assert np.all(y >= x)
    assert y.mean() == pytest.approx(20.0, rel=0.01)


def test_noninteger_input_poisson():
    x = np.full(100000, 1.5, np.float32)
    y = depth.apply(x, BASE, HALF, None, rng=np.random.default_rng(0))
    assert y.mean() == pytest.approx(0.75, rel=0.02)


def test_random_fraction_overrides():
    x = np.full(1000, 100.0)
    y = depth.apply(x, BASE, HALF, None, params={"fraction": 0.1, "fraction_scale": 1.0})
    np.testing.assert_allclose(y, 10.0)


def test_determinism():
    x = _x()
    a = depth.apply(x, BASE, HALF, _ctx(), rng=np.random.default_rng(7))
    b = depth.apply(x, BASE, HALF, _ctx(), rng=np.random.default_rng(7))
    np.testing.assert_array_equal(a, b)
    d1 = vd.Drawn.apply(x, BASE, HALF, _ctx())
    d2 = vd.Drawn.apply(x, BASE, HALF, _ctx())
    np.testing.assert_array_equal(d1, d2)


def test_bad_depth_raises():
    with pytest.raises(ValueError):
        depth.log2_depth({"depth_reads": "0"})
    with pytest.raises(KeyError):
        depth.log2_depth({})


def test_fit_recovers_exact_thinning():
    rng = np.random.default_rng(0)
    base = _x(11)
    xs = {"b": base}
    xs["h"] = rng.binomial(base.astype(np.int64), 0.5).astype(np.float32)
    p = depth.fit([(BASE, HALF)], lambda r, c: xs[r["measurement_id"]], lambda r, c: _ctx(),
                  ("chr1",))
    assert p["fraction_scale"] == pytest.approx(1.0, abs=0.02)
    assert depth.fit([], None, None, ("chr1",)) == depth.default_params()


def test_to_priors_floats():
    pr = depth.to_priors({"fraction_scale": 1.0})
    assert pr and all(isinstance(k, str) and isinstance(v, float) for k, v in pr.items())
    assert depth.to_priors(None) == depth.to_priors(depth.default_params())


def test_ks_transform_beats_identity_on_synthetic_pair():
    x = _x(4)
    obs = np.random.default_rng(9).binomial(x.astype(np.int64), 0.25)
    ctx = _ctx()
    quarter = _row("q", 2_000_000)
    pred = vd.Drawn.apply(x, BASE, quarter, ctx)
    assert common.m_ks25_raw(pred, obs, ctx, x) < 0.02 < common.m_ks25_raw(x, obs, ctx, x)
