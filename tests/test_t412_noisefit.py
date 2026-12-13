"""tools/t412/noisefit.py on simulated arrays (plan v6, chunk C14). No cluster file is read."""
import json

import numpy as np
import pytest

from t412 import noisefit as NF
from t412.synthgen import shifted_box


def _nb(rng, mu, phi):
    size = 1.0 / np.asarray(phi, np.float64)
    return rng.negative_binomial(size, size / (size + mu)).astype(np.float64)


def _signal(rng, n, mean=3.0, shape=0.7):
    return rng.gamma(shape, mean / shape, n)


def _fit(stats):
    for i, s in enumerate(stats):
        s.update(exp=f"E{i}")
    out = NF.summarize(stats, [], boot=20, rng=np.random.default_rng(0))
    return out


def test_constant_phi_recovered_across_depths():
    rng = np.random.default_rng(1)
    stats = []
    for _ in range(3):
        mu = _signal(rng, 600_000)
        eta = mu / mu.mean()
        x1, x2 = _nb(rng, mu, 0.3), _nb(rng, 0.6 * mu, 0.3)
        stats.append(NF.pair_stats(x1, x2, np.ones(mu.size, bool), eta))
    out = _fit(stats)
    assert abs(out["a0"] - 0.3) < 0.2 * 0.3
    ok = np.isfinite(out["phi"])
    assert ok.sum() >= 6
    assert np.nanmedian(np.abs(out["phi"][ok] - 0.3)) < 0.05


def test_trend_a0_recovered():
    rng = np.random.default_rng(2)
    a0, a1 = 0.15, 0.4
    stats = []
    for _ in range(3):
        mu = _signal(rng, 800_000, mean=5.0)
        phi = NF.phi_trend(mu, a0, a1)
        x1, x2 = _nb(rng, mu, phi), _nb(rng, mu, phi)
        stats.append(NF.pair_stats(x1, x2, np.ones(mu.size, bool), mu / mu.mean()))
    out = _fit(stats)
    assert abs(out["a0"] - a0) < 0.2 * a0
    assert abs(out["a1"] - a1) < 0.3 * a1


def test_binomial_halves_give_zero_dispersion():
    rng = np.random.default_rng(3)
    mu = _signal(rng, 2_000_000)
    tot = _nb(rng, mu, 0.5).astype(np.int64)
    p1 = rng.binomial(tot, 0.5).astype(np.float64)
    p2 = tot - p1
    st = NF.pair_stats(p1, p2, np.ones(mu.size, bool), mu / mu.mean(), lib=False)
    assert abs(NF.pool_all([st])) < 0.01
    phi = NF.pool([st])
    ok = np.isfinite(phi) & (NF.MU_GRID >= 1.0)     # low-mean strata alone are noisy
    assert ok.sum() >= 4
    assert np.all(np.abs(phi[ok]) < 0.01), phi[ok]


def test_halves_control_inside_pair_stats():
    rng = np.random.default_rng(4)
    mu = _signal(rng, 1_000_000)
    x1 = _nb(rng, mu, 0.3).astype(np.int64)
    h1 = rng.binomial(x1, 0.5)
    st = NF.pair_stats(x1, _nb(rng, mu, 0.3), np.ones(mu.size, bool), mu / mu.mean(),
                       halves=(h1, x1 - h1))
    st["exp"] = "E"
    phi_pr = NF.pool([st], "pr_num", "pr_den", "pr_n")
    phi = NF.pool([st])
    assert np.nanmedian(np.abs(phi_pr)) < 0.01
    assert np.nanmedian(phi) > 0.2


def test_units_size_coverage_dispersion():
    rng = np.random.default_rng(5)
    lam, cover, a0, a1 = 0.5, 8, 0.2, 0.4
    n = 2_000_000
    size = NF.units_size(np.full(n, lam), cover, a0, a1)
    u = rng.negative_binomial(size, size / (size + lam))
    y = shifted_box(u, 0, cover - 1, np.arange(n))[cover:].astype(np.float64)
    m, v = y.mean(), y.var()
    target = float(NF.phi_trend(cover * lam, a0, a1))
    est = (v - m) / m ** 2
    assert abs(m - cover * lam) < 0.02 * cover * lam
    assert abs(est - target) < 0.2 * target


def test_zero_test_flags_zero_inflation_only():
    rng = np.random.default_rng(6)
    levels = np.repeat([0.5, 1.0, 2.0, 4.0, 8.0], 100_000)
    eta = levels / levels.mean()
    valid = np.ones(levels.size, bool)

    def stats(zi):
        x1, x2 = _nb(rng, levels, 0.3), _nb(rng, levels, 0.3)
        if zi:
            x1[rng.random(levels.size) < zi] = 0
            x2[rng.random(levels.size) < zi] = 0
        return NF.pair_stats(x1, x2, valid, eta, lib=False)
    plain, infl = stats(0.0), stats(0.10)
    zp = NF.zero_test(plain["zn"], plain["zobs"], plain["zexp"])
    zi = NF.zero_test(infl["zn"], infl["zobs"], infl["zexp"])
    assert zp["verdict"] == "nb" and zp["max_abs_diff"] < 0.02
    assert zi["verdict"] == "zinb" and zi["zi"] > 0.03


def test_fit_trend_nonnegative():
    mu = np.logspace(-1, 2, 12)
    a0, a1 = NF.fit_trend(mu, 0.2 + 0.5 / mu)
    assert a0 == pytest.approx(0.2, rel=1e-6) and a1 == pytest.approx(0.5, rel=1e-6)
    a0, a1 = NF.fit_trend(mu, 0.3 - 0.05 / mu)
    assert a0 >= 0 and a1 >= 0


def test_local_mean_excludes_centre_and_invalid():
    x = np.zeros(200)
    x[100] = 1000.0                       # the centre does not enter its own local mean
    x[85] = 24.0                          # 15 bins away: inside the window, outside the gap
    v = np.ones(200, bool)
    lm = NF.local_mean(x, v)
    assert lm[100] == pytest.approx(1.0)
    assert np.isnan(lm[5]) and np.isnan(lm[195])
    v[110] = False
    assert np.isnan(NF.local_mean(x, v)[100])


def test_count_model_reference_and_check():
    rng = np.random.default_rng(7)
    n = 120_000
    valid = np.ones(n, bool)
    base = np.repeat(_signal(rng, n // 40, mean=2.0), 40)

    def track(phi, depth):
        return _nb(rng, base * depth, phi)
    curves, split, cls_of = [], {}, {"A": "cls"}
    for i in range(30):
        c = NF.track_curve(track(0.3, rng.uniform(0.7, 1.4)), valid)
        c.update(mid=f"r{i}", assay="A")
        split[f"r{i}"] = "train" if i < 20 else "val"
        curves.append(c)
    ref = NF.reference_from_curves(curves, split, cls_of)
    assert ref["assays"]["A"]["source"] == "assay"
    assert ref["calibration"]["n_heldout_real"] == 10
    assert ref["calibration"]["status"] in ("calibrated", "too strict", "too lax")
    ref = json.loads(json.dumps(NF._clean(ref)))
    same = []
    for i in range(6):
        c = NF.track_curve(track(0.3, 1.0), valid)
        c.update(mid=f"s{i}", assay="A")
        same.append(c)
    off = []
    for i in range(6):
        c = NF.track_curve(track(3.0, 1.0), valid)
        c.update(mid=f"o{i}", assay="A")
        off.append(c)
    assert NF.check_from_curves(same, ref, cls_of)["A"]["status"] == "pass"
    assert NF.check_from_curves(off, ref, cls_of)["A"]["status"] == "fail"


def test_cal_status_band():
    assert NF.cal_status(0.9) == "calibrated"
    assert NF.cal_status(0.5) == "too strict"
    assert NF.cal_status(0.99) == "too lax"


def test_to_priors_keys():
    fit = {"assays": {"H3K4me3": {"a0": 0.1, "a1": 0.2, "zi": 0.0},
                      "DNase-seq": {"a0": 0.3, "a1": 0.0, "zi": 0.05}}}
    P = NF.to_priors(fit)
    assert P["noise.model"] == "trend"
    assert P["noise.a0.H3K4me3"] == 0.1 and P["noise.zi.DNase-seq"] == 0.05
    assert set(P) == {"noise.model"} | {f"noise.{k}.{a}" for k in ("a0", "a1", "zi")
                                         for a in fit["assays"]}


def test_svg_and_json_clean():
    k = NF.K
    e = {"source": "assay", "mu_obs": list(NF.MU_GRID), "phi": [0.2] * k, "phi_lo": [0.1] * k,
         "phi_hi": [0.3] * k, "phi_pr_control": [None] * k, "a0": 0.2, "a1": 0.0}
    s = NF.svg_phi({"mu_grid": list(NF.MU_GRID), "assays": {"H3K4me3": e}})
    assert s.startswith("<svg") and "H3K4me3" in s
    assert NF._clean({"a": np.array([1.0, np.nan])}) == {"a": [1.0, None]}


def test_calibration_and_check_share_the_scoring_path(monkeypatch):
    rng = np.random.default_rng(8)
    n = 80_000
    valid = np.ones(n, bool)
    base = np.repeat(_signal(rng, n // 40, mean=2.0), 40)
    curves, split, cls_of = [], {}, {"A": "cls"}
    for i in range(24):
        c = NF.track_curve(_nb(rng, base, 0.3 if i < 20 else 1.5), valid)
        c.update(mid=f"r{i}", assay="A")
        split[f"r{i}"] = "train" if i < 20 else "val"
        curves.append(c)
    calls = []
    real = NF.assay_event

    def spy(cs, r):
        calls.append(len(cs))
        return real(cs, r)
    monkeypatch.setattr(NF, "assay_event", spy)
    ref = NF.reference_from_curves(curves, split, cls_of)
    n_cal = len(calls)
    assert n_cal >= 2                         # the exact event and the resampled subsets
    val = [c for c in curves if split[c["mid"]] == "val"]
    chk = NF.check_from_curves(val, ref, cls_of)
    assert len(calls) == n_cal + 1 and calls[-1] == 4
    cal = ref["calibration"]
    assert cal["exact"]["n_events"] == 1
    # the exact event over the 4 val tracks is the check of the same 4 tracks
    assert cal["exact"]["events"]["A"]["pass"] == (chk["A"]["status"] == "pass")
    assert cal["exact"]["events"]["A"]["frac_grid_in"] == chk["A"]["frac_grid_in"]
    assert cal["resampled"]["assays"]["A"]["n_subsets"] == 6 and cal["method"] == "resampled"
