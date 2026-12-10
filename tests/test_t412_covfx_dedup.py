"""Laptop tests of the dedup transform (t412 covfx C2) on small synthetic arrays."""
import numpy as np
import pytest

from t412.covfx import dedup as D

N = 5000


def _rows(run_type="single-ended", cls="narrow_histone", reads=(1000, 800)):
    off = {"measurement_id": "E.nodedup", "experiment": "E", "assay": "H3K4me3",
           "assay_class": cls, "dedup": "0", "run_type": run_type, "depth_reads": str(reads[0]),
           "ext_extsize": 150.0}
    on = dict(off, measurement_id="E.base", dedup="1", depth_reads=str(reads[1]))
    return off, on


def _ctx():
    v = np.ones(N, bool)
    v[:20] = False
    return {"chrom": "chr1", "res": 25, "valid": v, "gc": np.full(N, 0.4, np.float32),
            "mapcls": np.zeros(N, np.int8), "eta": None, "bg": None}


def _track(seed=0):
    rng = np.random.default_rng(seed)
    lam = rng.gamma(0.5, 4.0, N)
    lam[1000:1010] *= 200.0                         # a strong peak
    return rng.poisson(lam).astype(np.float32)


def test_contract():
    assert D.NAME == "dedup" and "dedup_on" in D.COVARIATES and D.STAGE == "units"
    p = D.default_params()
    assert set(p) == set(D.PARAM_RANGES)
    assert all(isinstance(v, float) for v in p.values())
    rp = D.random_params(np.random.default_rng(0))
    for k, (lo, hi) in D.PARAM_RANGES.items():
        assert lo <= rp[k] <= hi
    for f in ("fit", "apply", "to_priors", "default_params", "random_params"):
        assert callable(getattr(D, f))


def test_identity_when_same():
    off, on = _rows()
    x = _track()
    assert D.apply(x, off, off, _ctx()) is x
    assert D.apply(x, on, on, _ctx(), rng=np.random.default_rng(0)) is x


def test_off_to_on_keeps_target_fraction_and_never_adds():
    off, on = _rows(reads=(1000, 800))
    x, ctx = _track(), _ctx()
    y = D.apply(x, off, on, ctx)
    assert y.dtype == np.float32 and y.shape == x.shape
    assert np.all(y <= x + 1e-4)
    v = ctx["valid"]
    assert abs(y[v].sum() / x[v].sum() - 0.8) < 1e-3


def test_saturation_flattens_single_end_peaks_not_paired_end():
    x, ctx = _track(), _ctx()
    prm = dict(D.default_params(), P=4.0, pe_mult=1000.0, **{"exp.narrow_histone": 0.0})
    se_off, se_on = _rows("single-ended")
    pe_off, pe_on = _rows("paired-ended")
    ys = D.apply(x, se_off, se_on, ctx, params=prm)
    yp = D.apply(x, pe_off, pe_on, ctx, params=prm)
    peak, bg = slice(1000, 1010), slice(2000, 3000)
    share = lambda y: y[peak].sum() / y[bg].sum()
    assert share(ys) < 0.8 * share(x)                 # single-end peak loses its share
    assert abs(share(yp) / share(x) - 1.0) < 0.05     # paired-end: near uniform thinning
    e = D._ext_bins(se_off)
    assert ys.max() <= 2 * e * 4.0 + 1e-3            # the cap 2 e P per bin


def test_no_cap_no_exp_is_uniform_thinning():
    off, on = _rows(reads=(1000, 700))
    x, ctx = _track(), _ctx()
    prm = dict(D.default_params(), P=1e9, **{"exp.narrow_histone": 0.0})
    y = D.apply(x, off, on, ctx, params=prm)
    np.testing.assert_allclose(y, 0.7 * x, rtol=1e-3, atol=1e-4)


def test_fallback_rate_without_depth():
    off, on = _rows()
    off["depth_reads"] = on["depth_reads"] = ""
    prm = dict(D.default_params(), P=1e9, **{"rate.narrow_histone": 0.25, "exp.narrow_histone": 0.0})
    x, ctx = _track(), _ctx()
    y = D.apply(x, off, on, ctx, params=prm)
    assert abs(y[ctx["valid"]].sum() / x[ctx["valid"]].sum() - 0.75) < 1e-3


def test_signal_exp_takes_more_from_strong_bins():
    off, on = _rows(reads=(1000, 800))
    x, ctx = _track(), _ctx()
    p0 = dict(D.default_params(), P=1e9, **{"exp.narrow_histone": 0.0})
    p1 = dict(p0, **{"exp.narrow_histone": 1.0})
    y0, y1 = D.apply(x, off, on, ctx, params=p0), D.apply(x, off, on, ctx, params=p1)
    assert y1[1000:1010].sum() < y0[1000:1010].sum()


def test_rng_draw_deterministic_integer_and_bounded():
    off, on = _rows()
    x, ctx = _track(), _ctx()
    a = D.apply(x, off, on, ctx, rng=np.random.default_rng(3))
    b = D.apply(x, off, on, ctx, rng=np.random.default_rng(3))
    assert np.issubdtype(a.dtype, np.integer)
    np.testing.assert_array_equal(a, b)
    assert np.all(a <= x) and np.all(a >= 0)


def test_on_to_off_adds_reads():
    off, on = _rows(reads=(1000, 800))
    ctx = _ctx()
    y = D.apply(_track(), off, on, ctx)               # a deduplicated track (under the cap)
    x = D.apply(y, on, off, ctx)
    assert np.all(x >= y - 1e-3)
    assert abs(y[ctx["valid"]].sum() / x[ctx["valid"]].sum() - 0.8) < 0.02
    d = D.apply(y, on, off, ctx, rng=np.random.default_rng(1))
    assert np.issubdtype(d.dtype, np.integer) and np.all(d >= np.rint(y))


def test_fast_metric_matches_common():
    pytest.importorskip("h5py")
    from t412.covfx import common as C
    off, on = _rows()
    x, ctx = _track(1), _ctx()
    o = D.apply(x, off, on, ctx, rng=np.random.default_rng(2)).astype(np.float64)
    v = ctx["valid"]
    d = D.prep(x[v], o[v])
    y = D.apply(x, off, on, ctx)
    e, Pe, ex, g = D._setup(off, on, D.default_params())
    fast = D.lr_signal_fast(d[0], d[1], D.curve(d[0], d[1].sum(1), e, Pe, ex, g), d[2], d[3])
    assert abs(fast - C.m_lr_signal(y, o, ctx, x)) < 1e-4


def test_fit_recovers_cap():
    rng = np.random.default_rng(5)
    off, on = _rows(reads=(1000, 1000))
    truth = dict(D.default_params(), P=6.0)
    x = _track(7)
    ctx = _ctx()
    o = D.apply(x, off, on, ctx, params=truth)
    on = dict(on, depth_reads=str(int(1000 * o[ctx["valid"]].sum() / x[ctx["valid"]].sum())))
    tracks = {"E.nodedup": x, "E.base": o}
    prm = D.fit([(off, on)], lambda r, c: tracks[r["measurement_id"]], lambda r, c: ctx,
                ("chr1",))
    assert prm["P"] in (4.0, 6.0, 8.0)
    del rng


def test_to_priors_keys():
    pr = D.to_priors(D.default_params())
    assert set(pr) >= {"dedup.positions_per_bin", "dedup.pe_position_mult"}
    for c in D.CLASSES:
        assert isinstance(pr[f"dup.{c}.rate"], float)
        assert isinstance(pr[f"dup.{c}.signal_exp"], float)
    assert all(isinstance(v, float) for v in pr.values())


@pytest.mark.parametrize("cls,expo,tol", [("accessibility_dnase", 0.0, 0.12),
                                          ("narrow_histone", 0.0, 0.12),
                                          ("accessibility_dnase", None, 0.25),
                                          ("narrow_histone", None, 0.25)])
def test_to_priors_drive_synthgen_like_apply(cls, expo, tol):
    """The to_priors keys, fed to synthgen's ViewSim (nodedup arm + _dedup), give a base track
    whose peak share and global kept fraction match dedup.apply on the nodedup track."""
    pytest.importorskip("h5py")
    from t412 import synthgen as S
    prm = D.default_params()
    if expo is not None:
        prm[f"exp.{cls}"] = expo
    pri = D.to_priors(prm)
    n = 20000
    rng = np.random.default_rng(11)
    lam = rng.gamma(2.0, 1.0, n)
    peaks = np.zeros(n, bool)
    for s in range(500, n - 500, 1000):
        peaks[s:s + 6] = True
    lam[peaks] = 150.0
    vs = S.ViewSim(cls, lam, np.zeros(n), 1e4, False, 150.0, 1.0, 150.0, rng,
                   dup_rate=pri[f"dup.{cls}.rate"], dup_exp=pri[f"dup.{cls}.signal_exp"],
                   dedup_positions=pri["dedup.positions_per_bin"],
                   pe_mult=pri["dedup.pe_position_mult"])
    base, _, _, rb = vs.files(None)
    nod, _, _, rn = vs.files("nodedup")
    base, nod = base.astype(np.float64), nod.astype(np.float64)
    off = {"assay_class": cls, "dedup": "0", "run_type": "single-ended",
           "depth_reads": str(rn), "ext_extsize": 150.0}
    on = dict(off, dedup="1", depth_reads=str(rb))
    ctx = {"valid": np.ones(n, bool)}
    y = D.apply(nod, off, on, ctx, params=prm).astype(np.float64)
    # coverage of peak cores (away from the box edges) as a share of the total
    core = np.zeros(n, bool)
    for s in range(500, n - 500, 1000):
        core[s + 1:s + 5] = True
    share = lambda t: t[core].sum() / t.sum()
    assert share(y) < share(nod)                              # saturation is applied
    # matches synthgen: within 12% for the cap alone (apply caps window-averaged ends, so it
    # under-saturates a 6-bin peak by ~9%); with the fitted signal exponent the weights
    # differ (apply weights by the observed x, synthgen by the true rate), REPORT.md
    assert abs(share(y) / share(base) - 1) < tol
