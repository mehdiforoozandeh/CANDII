"""Laptop tests of the runtype transform (t412 covfx C5) on small synthetic arrays."""
import math

import numpy as np
import pytest

import t412.covfx as covfx
from t412.covfx import runtype as R

N = 4000


def _ctx(n=N, seed=0):
    rng = np.random.default_rng(seed)
    return {"chrom": "chr1", "res": 25, "valid": np.ones(n, bool),
            "gc": rng.uniform(0.3, 0.7, n).astype(np.float32),
            "mapcls": rng.integers(0, 9, n).astype(np.int8), "eta": None, "bg": None}


def _row(cls="accessibility_atac", rt="paired-ended", ext=150.0, **kw):
    assay = {"accessibility_atac": "ATAC-seq", "accessibility_dnase": "DNase-seq"}.get(cls, "H3K4me3")
    r = {"measurement_id": f"m{rt}{ext}", "experiment": "E1", "assay": assay, "assay_class": cls,
         "run_type": rt, "read_length": "100", "frag_len": str(ext), "ext_extsize": float(ext),
         "in_eic": "train"}
    r.update(kw)
    return r


def _x(seed=1, n=N):
    rng = np.random.default_rng(seed)
    return rng.gamma(2.0, 5.0, n).astype(np.float32)


def test_contract():
    assert R.NAME == "runtype"
    assert R.COVARIATES == ("run_type", "frag_len", "ext_extsize")
    assert R.STAGE == "kernel"
    assert covfx.stage_of(R, "run_type") == "kernel"
    p = R.default_params()
    assert all(isinstance(k, str) and isinstance(v, float) for k, v in p.items())
    for k, (lo, hi) in R.PARAM_RANGES.items():
        assert k in p and lo < hi
    rp = R.random_params(np.random.default_rng(0))
    for k, (lo, hi) in R.PARAM_RANGES.items():
        assert lo <= rp[k] <= hi


@pytest.mark.parametrize("cls,rt,ext", [("accessibility_atac", "paired-ended", 150.0),
                                        ("accessibility_dnase", "single-ended", 150.0),
                                        ("narrow_histone", "single-ended", 160.0),
                                        ("broad_histone", "paired-ended", 210.0)])
def test_identity_same_covariates(cls, rt, ext):
    x = _x()
    r = _row(cls, rt, ext)
    assert R.apply(x, r, dict(r), _ctx()) is x
    assert R.apply(x, r, dict(r), _ctx(), rng=np.random.default_rng(0)) is x


def test_pe_to_se_accessibility_is_stratum_multiplier_and_round_trips():
    ctx = _ctx()
    x = _x()
    p = R.default_params()
    p["sepe.dnase.log_lines"] = -0.7
    for s in range(1, 9):
        p[f"sepe.dnase.{s}"] = -0.1 * s
    pe = _row("accessibility_dnase", "paired-ended")
    se = _row("accessibility_dnase", "single-ended")
    y = R.apply(x, pe, se, ctx, params=p)
    assert y.dtype == np.float32
    expect = x * np.exp(-0.7 - 0.1 * ctx["mapcls"])
    np.testing.assert_allclose(y, expect, rtol=1e-5)
    back = R.apply(y, se, pe, ctx, params=p)
    np.testing.assert_allclose(back, x, rtol=1e-4)
    # "mixed" counts as paired-end
    assert R.is_paired({"run_type": "mixed"}) and not R.is_paired({"run_type": "single-ended"})


def test_chip_run_type_doubles_lines_without_map_term():
    x = _x()
    se = _row("narrow_histone", "single-ended", 180.0)
    pe = _row("narrow_histone", "paired-ended", 180.0)
    np.testing.assert_allclose(R.apply(x, se, pe, _ctx()), 2 * x, rtol=1e-6)


def test_extension_longer_blurs_and_scales_counts():
    x = np.zeros(N, np.float32)
    x[2000] = 100.0
    a = _row("narrow_histone", "single-ended", 125.0)
    b = _row("narrow_histone", "single-ended", 250.0)
    y = R.apply(x, a, b, _ctx(), params={**R.default_params(), "ext.kernel_scale": 1.0})
    assert math.isclose(float(y.sum()), 200.0, rel_tol=1e-4)     # counts x e_to / e_from
    var = float(((np.arange(N) - 2000) ** 2 * y).sum() / y.sum())
    assert math.isclose(var, (250 ** 2 - 125 ** 2) / 12 / 625, rel_tol=0.02)


def test_extension_shorter_sharpens_and_gain_zero_only_scales():
    x = _x()
    a = _row("narrow_histone", "single-ended", 250.0)
    b = _row("narrow_histone", "single-ended", 125.0)
    p0 = {**R.default_params(), "ext.kernel_scale": 1.0, "ext.sharpen_gain": 0.0}
    np.testing.assert_allclose(R.apply(x, a, b, _ctx(), params=p0), x * 0.5, rtol=1e-5)
    p1 = {**p0, "ext.sharpen_gain": 1.0}
    y = R.apply(x, a, b, _ctx(), params=p1)
    assert (y >= 0).all()
    assert np.var(np.diff(y)) > np.var(np.diff(x * 0.5))       # sharper


def test_accessibility_extension_is_fixed():
    x = _x()
    a = _row("accessibility_atac", "paired-ended", 150.0)
    b = dict(a, frag_len="300", ext_extsize=300.0)
    assert R.apply(x, a, b, _ctx()) is x


def test_draw_is_integer_deterministic_and_unbiased():
    x = _x() * 4
    pe = _row("accessibility_atac", "paired-ended")
    se = _row("accessibility_atac", "single-ended")
    d1 = R.apply(x, pe, se, _ctx(), rng=np.random.default_rng(3))
    d2 = R.apply(x, pe, se, _ctx(), rng=np.random.default_rng(3))
    assert d1.dtype.kind == "i"
    np.testing.assert_array_equal(d1, d2)
    mu = R.apply(x, pe, se, _ctx())
    assert abs(d1[100:-100].sum() / mu[100:-100].sum() - 1) < 0.03


def _pileup(starts, e_bins, n):
    """Coverage of boxes [s, s + e) from start counts (a toy single-strand pileup)."""
    c = np.concatenate([[0], np.cumsum(starts)])
    i = np.arange(n)
    return (c[i + 1] - c[np.clip(i + 1 - e_bins, 0, n)]).astype(np.float64)


def test_fit_recovers_planted_sepe_terms():
    rng = np.random.default_rng(5)
    ctx = _ctx(20000, seed=2)
    planted = np.array([0, 0, -0.1, -0.2, -0.3, -0.5, -0.7, -0.9, -1.2])
    tracks, pairs = {}, []
    for k in range(3):
        lam = rng.gamma(2.0, 30.0, 20000)
        pe = _row("accessibility_dnase", "paired-ended", measurement_id=f"pe{k}", experiment=f"E{k}")
        se = _row("accessibility_dnase", "single-ended", measurement_id=f"se{k}", experiment=f"E{k}")
        tracks[f"pe{k}"] = lam
        tracks[f"se{k}"] = lam * 0.5 * np.exp(planted[ctx["mapcls"]])
        pairs.append((pe, se))
    p = R.fit(pairs, lambda r, c: tracks[r["measurement_id"]], lambda r, c: ctx, ("chr1",))
    got = np.array([0.0] + [p[f"sepe.dnase.{s}"] for s in range(1, 9)])
    np.testing.assert_allclose(got, planted, atol=0.02)
    assert abs(p["sepe.dnase.log_lines"] - math.log(0.5) - np.average(
        planted[ctx["mapcls"]], weights=tracks["pe0"])) < 0.2
    assert p["sepe.atac.1"] == R.default_params()["sepe.atac.1"]      # no atac pair: default


def test_fit_extension_picks_a_blur_for_longer_planted_extension():
    rng = np.random.default_rng(9)
    n = 20000
    ctx = _ctx(n)
    tracks, pairs = {}, []
    for k in range(3):
        starts = rng.poisson(rng.gamma(0.3, 3.0, n))
        a = _row("narrow_histone", "single-ended", 100.0, measurement_id=f"a{k}", experiment=f"E{k}")
        b = _row("narrow_histone", "single-ended", 300.0, measurement_id=f"b{k}", experiment=f"E{k}")
        tracks[f"a{k}"] = _pileup(starts, 4, n)
        tracks[f"b{k}"] = _pileup(starts, 12, n)
        pairs.append((a, b))
    p = R.fit(pairs, lambda r, c: tracks[r["measurement_id"]], lambda r, c: ctx, ("chr1",))
    assert p["ext.kernel_scale"] > 0


def test_to_priors_maps_to_flat_floats_with_synthgen_sign():
    p = R.default_params()
    p["sepe.dnase.8"] = -1.5
    out = R.to_priors(p)
    assert all(isinstance(k, str) and isinstance(v, float) for k, v in out.items())
    assert out["map.sepe.dnase.8"] == 1.5 and out["map.sepe.dnase.0"] == 0.0
    for k in ("ext.empirical", "xcor.err_se_bp", "xcor.err_pe_bp", "frag.sd_bp",
              "ext.narrow_histone.median_bp", "ext.between_lab_logsd"):
        assert k in out
    assert "map.sepe.chip.1" not in out          # histone run type not testable: no key


def test_extension_reads_ext_then_frag_len_then_class_median():
    assert R.extension({"assay_class": "narrow_histone", "ext_extsize": float("nan"),
                        "frag_len": "190"}) == 190.0
    assert R.extension({"assay_class": "broad_histone", "ext_extsize": float("nan"),
                        "frag_len": ""}) == R.default_params()["ext.broad_histone.median_bp"]
    assert R.extension({"assay_class": "accessibility_dnase", "ext_extsize": 300.0}) == 150.0


def test_m_lr_rmse_pseudocount_bias_at_low_rate():
    """At a low rate (0.1 CPM is about 1 count here), the pinned m_lr_rmse penalizes the exact
    expected value against a Poisson draw (Jensen: E log(obs + c) < log(E obs + c)), and a draw
    of the same rate scores near 0. So an expectation-valued transform carries a bias against a
    draw-valued null in low-count strata; at a high rate the bias vanishes."""
    from t412.covfx import common as C
    rng = np.random.default_rng(4)
    n = 100000
    ctx = _ctx(n, seed=6)
    ctx["mapcls"] = np.where(np.arange(n) < n // 2, 0, 1).astype(np.int8)
    total = 1e7                                          # 0.1 CPM = 1 count
    for rate_hi, rate_lo, expect_bias in ((150.0, 50.0, False), (199.0, 1.0, True)):
        lam = np.where(ctx["mapcls"] == 0, rate_hi, rate_lo).astype(np.float64)
        lam = lam * total / lam.sum()
        obs = rng.poisson(lam).astype(float)
        draw = rng.poisson(lam).astype(float)
        m_exp = C.m_lr_rmse(lam, obs, ctx, lam)
        m_draw = C.m_lr_rmse(draw, obs, ctx, lam)
        assert m_draw < 0.01
        if expect_bias:
            assert m_exp > 0.05 and m_exp > 10 * m_draw
        else:
            assert m_exp < 0.01
