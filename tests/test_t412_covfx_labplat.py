"""Laptop tests of the lab and platform transform (t412 C6), on small synthetic arrays."""
import math

import numpy as np
import pytest

from t412.covfx import labplat as L

N = 4000


def _ctx(seed=0, bg=True):
    rng = np.random.default_rng(seed)
    gc = rng.uniform(0.25, 0.65, N).astype(np.float32)
    valid = np.ones(N, bool)
    valid[:50] = False
    return {"chrom": "chrT", "res": 25, "valid": valid, "gc": gc,
            "mapcls": np.zeros(N, np.int8), "eta": None,
            "bg": np.ones(N, np.float32) if bg else None}


def _x(seed=1):
    rng = np.random.default_rng(seed)
    return rng.gamma(0.5, 2.0, N).astype(np.float32)


def _row(lab, plat, exp="E1"):
    return {"lab": lab, "platform": plat, "experiment": exp, "assay": "H3K4me3"}


AVG = {"lab": "", "platform": "", "experiment": "AVERAGE:H3K4me3"}


def test_contract_attributes():
    assert L.NAME == "labplat"
    assert set(L.COVARIATES) == {"lab", "platform"}
    assert L.STAGE == "rate"
    for k, (lo, hi) in L.PARAM_RANGES.items():
        assert lo < hi
    assert isinstance(L.default_params(), dict)
    assert all(isinstance(v, float) for v in L.default_params().values())


def test_identity_when_same_setup():
    x, ctx = _x(), _ctx()
    p = {"lab.A.gc_lin": 3.0, "lab.A.gc_quad": -5.0, "use_snr": 1.0, "lab.A.log_snr": 0.5}
    a = _row("A", "P1")
    assert L.apply(x, a, dict(a, experiment="E2"), ctx, params=p) is x


def test_gc_curve_recovered_by_fit():
    ctx = _ctx()
    x = _x()
    c1, c2 = 2.5, -6.0
    z = ctx["gc"].astype(np.float64) - L.GC0
    o = x * np.exp(c1 * z + c2 * z * z)
    f1, f2, lk = L.experiment_fit([x], [o], [ctx], use_snr=False)
    assert abs(f1 - c1) < 0.2 and abs(f2 - c2) < 1.0 and lk == 0.0


def test_apply_imposes_lab_and_platform_difference():
    ctx = _ctx()
    x = _x()
    p = {"lab.A.gc_lin": 1.0, "lab.B.gc_lin": 3.0, "platform.P2.gc_lin": -0.5,
         "lab.A.gc_quad": 0.0, "lab.B.gc_quad": -2.0, "use_snr": 0.0}
    y = L.apply(x, _row("A", "P1"), _row("B", "P2"), ctx, params=p)
    z = ctx["gc"].astype(np.float64) - L.GC0
    want = x * np.exp((3.0 - 0.5 - 1.0) * z - 2.0 * z * z)
    assert y.dtype == np.float32
    np.testing.assert_allclose(y, want, rtol=1e-5)


def test_from_average_uses_target_effects_only():
    ctx = _ctx()
    x = _x()
    p = {"lab.B.gc_lin": 2.0, "use_snr": 0.0}
    y = L.apply(x, AVG, _row("B", "OBI:1"), ctx, params=p)
    z = ctx["gc"].astype(np.float64) - L.GC0
    np.testing.assert_allclose(y, x * np.exp(2.0 * z), rtol=1e-5)


def test_unknown_lab_without_wildcard_is_no_change():
    ctx, x = _ctx(), _x()
    y = L.apply(x, AVG, _row("Nobody", "OBI:9"), ctx, params={"use_snr": 1.0})
    np.testing.assert_allclose(y, x, rtol=1e-6)


def test_snr_step_sharpens_around_background():
    ctx, x = _ctx(), _x()
    p = {"lab.B.log_snr": math.log(2.0), "use_snr": 1.0}
    y = L.apply(x, AVG, _row("B", ""), ctx, params=p).astype(np.float64)
    m = x[ctx["valid"]].mean()
    want = np.maximum(m + 2.0 * (x - m), L.FLOOR * m)
    np.testing.assert_allclose(y, want, rtol=1e-5)
    # use_snr = 0 switches the step off
    y0 = L.apply(x, AVG, _row("B", ""), ctx, params=dict(p, use_snr=0.0))
    np.testing.assert_allclose(y0, x, rtol=1e-6)


def test_snr_recovered_by_fit():
    ctx = _ctx()
    x = _x()
    m = x[ctx["valid"]].mean()
    o = np.maximum(m + 1.5 * (x - m), L.FLOOR * m)
    _, _, lk = L.experiment_fit([x], [o], [ctx], use_snr=True)
    assert abs(lk - math.log(1.5)) < 0.15


def test_rng_draw_is_deterministic_integer():
    ctx, x = _ctx(), _x()
    p = {"lab.B.gc_lin": 2.0}
    a = L.apply(x, AVG, _row("B", "P"), ctx, rng=np.random.default_rng(3), params=p)
    b = L.apply(x, AVG, _row("B", "P"), ctx, rng=np.random.default_rng(3), params=p)
    assert np.issubdtype(a.dtype, np.integer)
    np.testing.assert_array_equal(a, b)


def test_random_params_in_range_and_deterministic():
    p1 = L.random_params(np.random.default_rng(7))
    p2 = L.random_params(np.random.default_rng(7))
    assert p1 == p2
    for k, (lo, hi) in L.PARAM_RANGES.items():
        assert lo <= p1[k] <= hi
    ctx, x = _ctx(), _x()
    y = L.apply(x, AVG, _row("Any", "Any"), ctx, params=p1)
    assert not np.allclose(y, x)


def test_aggregate_min_n_and_backfit():
    rng = np.random.default_rng(0)
    per = []
    truth_lab = {"A": 1.0, "B": -1.0}
    truth_plat = {"P1": 0.5, "P2": -0.5}
    for lab in ("A", "B"):
        for plat in ("P1", "P2"):
            for _ in range(6):
                per.append({"lab": lab, "platform": plat,
                            "gc_lin": truth_lab[lab] + truth_plat[plat] + rng.normal(0, 0.01),
                            "gc_quad": -3.0, "log_snr": 0.1})
    per += [{"lab": "C", "platform": "P1", "gc_lin": 9.0, "gc_quad": 0.0, "log_snr": 0.0}] * 4
    p = L.aggregate(per, use_snr=True)
    assert "lab.C.gc_lin" not in p                     # 4 < MIN_N experiments
    assert abs(p["lab.A.gc_lin"] - p["lab.B.gc_lin"] - 2.0) < 0.05
    assert abs(p["platform.P1.gc_lin"] - p["platform.P2.gc_lin"] - 1.0) < 0.3
    assert p["lab.A.gc_quad"] == pytest.approx(-3.0)


def test_to_priors_keys_and_floats():
    p = {"use_snr": 1.0, "lab.Bing Ren, UCSD.gc_lin": 1.5, "lab.Bing Ren, UCSD.gc_lin_se": 0.2,
         "lab.Bing Ren, UCSD.gc_quad": -3.0, "lab.Bing Ren, UCSD.log_snr": math.log(2.0),
         "lab.Bing Ren, UCSD.log_snr_se": 0.1, "lab.Bing Ren, UCSD.n": 12.0,
         "platform.OBI:0002001.gc_lin": 0.3, "platform.OBI:0002001.gc_lin_se": 0.1,
         "lab.*.gc_lin": 4.0}
    pr = L.to_priors(p)
    assert pr["lab.Bing Ren, UCSD.snr"] == pytest.approx(2.0)
    assert pr["lab.Bing Ren, UCSD.snr_se"] == pytest.approx(0.1)
    assert pr["platform.OBI:0002001.gc_lin"] == 0.3
    assert "lab.*.gc_lin" not in pr and "lab.Bing Ren, UCSD.n" not in pr
    assert all(isinstance(v, float) for v in pr.values())
    assert all(isinstance(v, float) for v in L.to_priors(L.default_params()).values())
