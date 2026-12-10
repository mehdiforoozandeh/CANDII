"""Laptop tests of the read-length transform (synthetic arrays only)."""
import numpy as np
import pytest

from t412.covfx import common as C
from t412.covfx import readlen as R

N = 9 * 400


def _ctx():
    return {"chrom": "chrT", "res": 25, "valid": np.ones(N, bool),
            "gc": np.full(N, 0.4, np.float32), "mapcls": np.repeat(np.arange(9), 400).astype(np.int8),
            "eta": None, "bg": None}


def _row(L, rt="single-ended", exp="E1"):
    return {"read_length": str(L), "run_type": rt, "experiment": exp, "in_eic": "train"}


def _x(seed=0):
    return np.random.default_rng(seed).poisson(5.0, N).astype(np.float32)


def test_contract():
    assert R.NAME == "readlen" and "read_length" in R.COVARIATES and R.STAGE == "rate"
    p = R.default_params()
    assert all(isinstance(v, float) for v in p.values())
    for k, (lo, hi) in R.PARAM_RANGES.items():
        assert k in p and lo < hi
    rp = R.random_params(np.random.default_rng(0))
    assert all(R.PARAM_RANGES[k][0] <= rp[k] <= R.PARAM_RANGES[k][1] for k in R.PARAM_RANGES)
    pri = R.to_priors(p)
    assert set(pri) == {f"map.{r}_beta{s}.{i}" for r in ("se", "pe") for s in ("", "_sd")
                        for i in range(9)}
    assert all(isinstance(v, float) for v in pri.values())


def test_identity_same_cov():
    x = _x()
    assert R.apply(x, _row(76), _row(76), _ctx()) is x
    assert R.apply(x, _row(""), _row(36), _ctx()) is x


def test_se_crop_loses_tail_strata():
    """Fitted single-end betas: a crop to 36 bp keeps the most mappable stratum and loses the
    repeat strata (the mechanism)."""
    p = R.default_params()
    g = R.log_mult(p, "se", 76.0, 36.0)
    assert abs(g[0]) < 0.1
    assert g[3:7].mean() < -0.2
    # paired-end: mate rescue, a much smaller effect than single-end
    gp = R.log_mult(p, "pe", 100.0, 36.0)
    assert np.abs(gp[3:7]).mean() < np.abs(g[3:7]).mean()


def test_expected_and_draw():
    x, ctx = _x(), _ctx()
    p = {k: 0.0 for k in R.default_params()}
    p.update({f"se_beta.{s}": -10.0 * s for s in range(9)})
    y = R.apply(x, _row(76), _row(36), ctx, params=p)
    assert y.dtype == np.float32
    m = np.exp(-10.0 * np.arange(9) * (1 / 36 - 1 / 76))
    np.testing.assert_allclose(y, x * m[ctx["mapcls"]], rtol=1e-5)
    d1 = R.apply(x, _row(76), _row(36), ctx, rng=np.random.default_rng(3), params=p)
    d2 = R.apply(x, _row(76), _row(36), ctx, rng=np.random.default_rng(3), params=p)
    assert np.issubdtype(d1.dtype, np.integer)
    np.testing.assert_array_equal(d1, d2)
    assert (d1 <= x).all()                      # a pure loss thins: no bin above its parent
    # a gain (36 -> 76) adds reads
    up = R.apply(x, _row(36), _row(76), ctx, rng=np.random.default_rng(1), params=p)
    assert up.sum() > x.sum()


def test_fit_recovers_beta():
    ctx = _ctx()
    true = np.array([0.0, -5, -10, -20, -40, -60, -70, -50, -10])
    tracks = {}
    pairs = []
    for i, L in enumerate((76, 50, 41)):
        x = np.random.default_rng(i).poisson(200.0, N).astype(np.float32)
        y = x * np.exp(true * (1 / 36 - 1 / L))[ctx["mapcls"]]
        a, b = {"measurement_id": f"p{i}", **_row(L, exp=f"E{i}")}, \
               {"measurement_id": f"v{i}", **_row(36, exp=f"E{i}")}
        tracks[a["measurement_id"]], tracks[b["measurement_id"]] = x, y
        pairs.append((a, b))
    p = R.fit(pairs, lambda r, c: tracks[r["measurement_id"]], lambda r, c: ctx, ("chrT",))
    got = np.array([p[f"se_beta.{s}"] for s in range(9)])
    np.testing.assert_allclose(got, true, atol=0.5)
    assert p["pe_beta.3"] == R.default_params()["pe_beta.3"]     # no PE pair: default kept


def test_transform_beats_identity_on_metric():
    """obs is built from known betas, independently of apply; the fitted transform must beat
    an identity prediction (a stub returning x would fail)."""
    ctx = _ctx()
    true = np.array([0.0, -2, -15, -40, -55, -70, -65, -55, -50])
    rng = np.random.default_rng(5)
    tracks, pairs = {}, []
    for i in range(3):
        x = rng.poisson(50.0, N).astype(np.float32)
        tracks[f"p{i}"] = x
        tracks[f"v{i}"] = rng.poisson(x * np.exp(true * (1 / 36 - 1 / 76))[ctx["mapcls"]]
                                      ).astype(np.float32)
        pairs.append(({"measurement_id": f"p{i}", **_row(76, exp=f"E{i}")},
                      {"measurement_id": f"v{i}", **_row(36, exp=f"E{i}")}))
    prm = R.fit(pairs[:2], lambda r, c: tracks[r["measurement_id"]], lambda r, c: ctx, ("chrT",))
    a, b = pairs[2]
    x, obs = tracks["p2"], tracks["v2"]
    pred = R.apply(x, a, b, ctx, params=prm)
    assert C.m_lr_rmse(pred, obs, ctx, x) < 0.5 * C.m_lr_rmse(x, obs, ctx, x)


@pytest.mark.parametrize("form", sorted(R.H_FORMS))
def test_forms_zero_at_equal_length(form):
    p = R.random_params(np.random.default_rng(0))
    np.testing.assert_allclose(R.log_mult(p, "se", 50.0, 50.0, form=form), 0.0)
