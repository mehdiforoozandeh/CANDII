"""Laptop tests of the MAPQ transform (t412 covfx C3) on small synthetic arrays."""
import numpy as np
import pytest

from t412.covfx import common as C
from t412.covfx import mapq as M

N = 2000


def _ctx(seed=0):
    rng = np.random.default_rng(seed)
    valid = np.ones(N, bool)
    valid[:20] = False
    return {"chrom": "chr1", "res": 25, "valid": valid,
            "gc": rng.uniform(0.3, 0.7, N).astype(np.float32),
            "mapcls": rng.integers(0, M.N_MAP, N).astype(np.int8), "eta": None, "bg": None}


def _row(q, cls="narrow_histone", pipe="chip-seq-pipeline2", ver="v2.2.2"):
    return {"mapq_threshold": str(q), "assay_class": cls, "pipeline": pipe,
            "pipeline_version": ver, "ext_extsize": 150.0}


def _params(b, c, cls="narrow_histone"):
    p = M.default_params()
    for s in range(M.N_MAP):
        p[f"{cls}.b.{s}"], p[f"{cls}.c.{s}"], p[f"{cls}.k.{s}"] = b[s], c[s], 1.0
    return p


def test_contract():
    assert M.NAME == "mapq"
    assert M.COVARIATES == ("mapq_threshold", "pipeline", "pipeline_version")
    assert M.STAGE == {"mapq_threshold": "units", "pipeline": "label",
                       "pipeline_version": "label"}
    p = M.default_params()
    assert set(p) == set(M.PARAM_RANGES)
    assert all(isinstance(v, float) for v in p.values())
    for k, v in p.items():
        lo, hi = M.PARAM_RANGES[k]
        assert lo <= v <= hi, k
    r = M.random_params(np.random.default_rng(0))
    assert set(r) == set(M.PARAM_RANGES)
    assert all(M.PARAM_RANGES[k][0] <= v <= M.PARAM_RANGES[k][1] for k, v in r.items())


def test_identity_same_threshold_and_labels():
    x = np.random.default_rng(1).poisson(3, N).astype(np.float32)
    ctx = _ctx()
    assert M.apply(x, _row(30), _row(30), ctx) is x
    # pipeline and pipeline version are labels: the track does not change
    assert M.apply(x, _row(30), _row(30, pipe="native-redacted-bam", ver="bwa-1-1"), ctx) is x
    # any filtered threshold vs another filtered threshold: no data, no change
    assert M.apply(x, _row(30), _row(10), ctx) is x


def test_adds_reads_by_stratum():
    ctx = _ctx()
    x = np.full(N, 2.0, np.float32)
    x[ctx["mapcls"] == 8] = 0.0
    b = [1.0] * 8 + [3.0]
    c = [0.0] * 8 + [0.5]
    y = M.apply(x, _row(30), _row(0), ctx, params=_params(b, c))
    v = ctx["valid"]
    xbar = float(x[v].mean())
    assert y.dtype == np.float32
    s8 = v & (ctx["mapcls"] == 8)
    assert np.allclose(y[s8], 0.5 * xbar, rtol=1e-5)       # zero bins gain the uniform part
    assert np.allclose(y[v & (ctx["mapcls"] < 8)], 2.0)
    assert np.array_equal(y[~v], x[~v])
    assert (y >= x - 1e-6).all()                           # removing the filter only adds reads


def test_round_trip_inverse():
    ctx = _ctx(2)
    x = np.random.default_rng(3).gamma(2.0, 2.0, N).astype(np.float32)
    b = list(np.linspace(1.0, 5.0, M.N_MAP))
    c = list(np.linspace(0.0, 1.0, M.N_MAP))
    p = _params(b, c)
    y = M.apply(x, _row(30), _row(0), ctx, params=p)
    # the reverse uses y's own mean, so compare in the stratum where c = 0 only
    z = M.apply(y, _row(0), _row(30), ctx, params=p)
    s0 = ctx["valid"] & (ctx["mapcls"] == 0)
    assert np.allclose(z[s0], x[s0], rtol=1e-4)
    assert (z <= y + 1e-5).all()


def test_rng_draw_is_integer_and_deterministic():
    ctx = _ctx()
    x = np.random.default_rng(4).poisson(2, N).astype(np.float32)
    p = _params([2.0] * M.N_MAP, [0.3] * M.N_MAP)
    a = M.apply(x, _row(30), _row(0), ctx, rng=np.random.default_rng(5), params=p)
    b = M.apply(x, _row(30), _row(0), ctx, rng=np.random.default_rng(5), params=p)
    assert np.issubdtype(a.dtype, np.integer)
    assert np.array_equal(a, b)
    assert (a >= np.rint(x)).all()
    mean = M.apply(x, _row(30), _row(0), ctx, params=p)
    assert abs(a[ctx["valid"]].mean() - mean[ctx["valid"]].mean()) < 0.1 * mean.mean()
    d = M.apply(a.astype(np.float32), _row(0), _row(30), ctx, rng=np.random.default_rng(6),
                params=p)
    assert (d <= a).all() and (d >= 0).all()


def test_unknown_class_uses_pooled():
    ctx = _ctx()
    x = np.ones(N, np.float32)
    p = _params([2.0] * M.N_MAP, [0.0] * M.N_MAP, cls="all")
    y = M.apply(x, _row(30, cls="not_a_class"), _row(0), ctx, params=p)
    assert np.allclose(y[ctx["valid"]], 2.0)


def test_fit_recovers_parameters():
    rng = np.random.default_rng(9)
    ctx = _ctx(9)
    b = np.linspace(1.0, 4.0, M.N_MAP)
    c = np.linspace(0.0, 2.0, M.N_MAP)
    tracks, pairs = {}, []
    for i in range(4):
        x = rng.gamma(1.5, 4.0, N)
        x[ctx["mapcls"] == 8] *= 0.05
        xbar = x[ctx["valid"]].mean()
        o = b[ctx["mapcls"]] * x + c[ctx["mapcls"]] * xbar
        ra, rb = dict(_row(30), mid=f"a{i}"), dict(_row(0), mid=f"b{i}")
        tracks[f"a{i}"], tracks[f"b{i}"] = x, o
        pairs.append((ra, rb))
    p = M.fit(pairs, lambda r, ch: tracks[r["mid"]], lambda r, ch: ctx, ("chr1",))
    got_b = [p[f"narrow_histone.b.{s}"] for s in range(M.N_MAP)]
    got_c = [p[f"narrow_histone.c.{s}"] for s in range(M.N_MAP)]
    assert np.allclose(got_b, b, atol=1e-6) and np.allclose(got_c, c, atol=1e-6)
    # noise-free: no log bias, so the calibration scale stays 1 where reads are added
    assert all(p[f"narrow_histone.k.{s}"] == pytest.approx(1.0) for s in range(1, M.N_MAP))
    # classes without pairs take the pooled values
    assert p["control.b.5"] == pytest.approx(p["all.b.5"])
    # pair order does not matter
    q = M.fit([(rb, ra) for ra, rb in pairs], lambda r, ch: tracks[r["mid"]],
              lambda r, ch: ctx, ("chr1",))
    assert q == p


def test_to_priors():
    p = {k: (0.0 if ".c." in k else 1.0) for k in M.PARAM_RANGES}
    p["broad_histone.b.4"], p["broad_histone.c.4"], p["broad_histone.r.4"] = 2.0, 1.0, 0.5
    pr = M.to_priors(p)
    assert all(isinstance(k, str) and isinstance(v, float) for k, v in pr.items())
    assert pr["map.base_log.broad_histone.0"] == 0.0
    assert pr["map.base_log.broad_histone.4"] == pytest.approx(-np.log(4.0))
    assert pr["map.base_log.narrow_histone.4"] == pytest.approx(0.0)
    assert pr["map.q0_uniform.broad_histone.4"] == 1.0
    fitted = M.to_priors(M.default_params())
    # the committed fit: kept fraction falls with the map stratum (low mappability)
    lk = [fitted[f"map.base_log.narrow_histone.{s}"] for s in range(M.N_MAP)]
    assert lk[-1] < lk[3] < lk[1] <= 0.0
    for cls in ("narrow_histone", "broad_histone", "control", "accessibility_dnase"):
        for s in range(M.N_MAP):
            assert f"map.base_log.{cls}.{s}" in pr
    # every key reuses a name of synthgen's default priors, or is a new map.q0_* key
    import t412.synthgen as sg
    dp = sg.default_priors()
    assert all(k in dp or k.startswith("map.q0_") for k in pr)


def test_registry_and_stage():
    import t412.covfx as covfx
    assert covfx.get("mapq") is M
    assert covfx.stage_of(M, "pipeline") == "label"
    assert C.PINNED["mapq"]["primary_metric"] == "m_lr_rmse"


def _poisson_pairs(seed, b, c, n_pairs=6, n=40000):
    rng = np.random.default_rng(seed)
    ctx = {"valid": np.ones(n, bool), "mapcls": rng.integers(0, M.N_MAP, n).astype(np.int8)}
    tracks, pairs = {}, []
    for i in range(n_pairs):
        lam = rng.gamma(1.0, 3.0, n)
        x = rng.poisson(lam).astype(np.float64)
        xbar = x.mean()
        s = ctx["mapcls"]
        o = x + rng.poisson((b[s] - 1.0) * x + c[s] * xbar)
        ra, rb = dict(_row(30), mid=f"a{i}"), dict(_row(0), mid=f"b{i}")
        tracks[f"a{i}"], tracks[f"b{i}"] = x, o
        pairs.append((ra, rb))
    return pairs, tracks, ctx


def test_least_squares_unbiased_under_poisson():
    """Added reads drawn as Poisson: the least-squares b, c (drawn path) recover the truth; the
    calibration acts only through k (expected-value path)."""
    b = np.array([1.0, 1.1, 1.2, 1.6, 2.5, 4.0, 5.0, 6.0, 8.0])
    c = np.array([0.0, 0.02, 0.25, 0.6, 0.7, 0.8, 1.2, 1.9, 6.0])
    pairs, tracks, ctx = _poisson_pairs(11, b, c)
    p = M.fit(pairs, lambda r, ch: tracks[r["mid"]], lambda r, ch: ctx, ("chr1",))
    got_b = np.array([p[f"narrow_histone.b.{s}"] for s in range(M.N_MAP)])
    got_c = np.array([p[f"narrow_histone.c.{s}"] for s in range(M.N_MAP)])
    assert np.allclose(got_b, b, rtol=0.05, atol=0.03)
    assert np.allclose(got_c, c, rtol=0.1, atol=0.03)
    # the drawn path with the fitted parameters reproduces the mean of the observed view
    x, o = tracks["a0"], tracks["b0"]
    full = {"valid": ctx["valid"], "mapcls": ctx["mapcls"]}
    d = M.apply(x, _row(30), _row(0), full, rng=np.random.default_rng(3), params=p)
    for s in (0, 4, 8):
        m = ctx["mapcls"] == s
        assert abs(d[m].mean() / o[m].mean() - 1.0) < 0.05
    # the calibration scale exists and is used only on the expected-value path
    k = np.array([p[f"narrow_histone.k.{s}"] for s in range(M.N_MAP)])
    assert ((k > 0) & (k <= 2.25)).all()
    e = M.apply(x, _row(30), _row(0), full, params=p)
    s = ctx["mapcls"].astype(int)
    want = (1 + k[s] * (got_b[s] - 1)) * x + k[s] * got_c[s] * x.mean()
    assert np.allclose(e, want, rtol=1e-5)


def test_priors_from_least_squares():
    p = M.default_params()
    for s in range(M.N_MAP):
        p[f"narrow_histone.k.{s}"] = 0.5
    assert M.to_priors(p) == M.to_priors(M.default_params())
