"""Tests of tools/t412/nuisance.py (t412 chunk C17): bound, the shrunken group-effect SD, to_priors."""
import math

import numpy as np
import pytest

from t412 import nuisance as N


def test_bound_clips_and_is_identity_without_key():
    P = {"nuisance.lab.gc_lin.lo": -1.0, "nuisance.lab.gc_lin.hi": 2.0}
    assert N.bound(5.0, "lab.gc_lin", P) == 2.0
    assert N.bound(-3.0, "lab.gc_lin", P) == -1.0
    assert N.bound(0.5, "lab.gc_lin", P) == 0.5
    assert N.bound(123.4, "lab.snr", P) == 123.4          # no key -> value
    assert N.bound(7.0, "lab.snr", {}) == 7.0
    assert N.bound(7.0, "lab.snr", {"nuisance.lab.snr.lo": "", "nuisance.lab.snr.hi": ""}) == 7.0
    assert N.bound(7.0, "lab.snr", {"nuisance.lab.snr.hi": 3.0}) == 3.0


def _simulate(rng, n_groups=40, per_group=25, tau=0.4, sigma=0.5, n_assays=4):
    rows = []
    g_eff = rng.normal(0, tau, n_groups)
    a_eff = rng.normal(0, 2.0, n_assays)
    for g in range(n_groups):
        for _ in range(per_group):
            a = int(rng.integers(n_assays))
            rows.append({"assay": f"A{a}", "lab": f"L{g}", "platform": f"P{g % 5}",
                         "log2_depth": rng.normal(), "read_length_per10": 0.0,
                         "paired_end": 0.0,
                         "gc_slope": a_eff[a] + g_eff[g] + rng.normal(0, sigma)})
    return rows, g_eff


def test_shrunken_sd_recovers_known_sd():
    rng = np.random.default_rng(7)
    for _ in range(3):
        rows, g_eff = _simulate(rng)
        y, F, blocks, _ = N.design(rows, "gc_slope")
        _, us, tau2, _ = N.mixed_fit(y, F, [blocks["lab"][0]])
        ent = N.summarize(us[0], blocks["lab"][2], "add")
        true_sd = float(np.std(g_eff, ddof=1))
        assert abs(ent["sd"] - true_sd) <= 0.25 * true_sd
        assert abs(math.sqrt(tau2[0]) - 0.4) <= 0.25 * 0.4
        assert ent["n_groups"] == 40 and ent["lo"] < ent["center"] < ent["hi"]


def test_no_group_effect_gives_small_sd_and_floor():
    rng = np.random.default_rng(3)
    rows, _ = _simulate(rng, tau=0.0)
    ent, det = N.fit_param(rows, "lab.gc_lin", v4_sd=1.5, n_perm=20)
    assert ent["sd"] < 0.1                       # sigma / sqrt(25) = 0.1 is the raw-mean SD
    assert det["sd_null_q95"] is not None


def test_too_few_groups_falls_back_to_v4():
    ent = N.summarize([0.1, -0.2], [10, 10], "log", v4_sd=0.3)
    assert ent["n_groups"] == 0 and ent["sd"] == 0.3
    assert ent["lo"] == pytest.approx(-N.Z95 * 0.3) and ent["hi"] == pytest.approx(N.Z95 * 0.3)


def test_to_priors_returns_floats_under_pinned_keys():
    fit = {"params": {
        "lab.snr": {"scale": "log", "center": 0.0, "sd": 0.2, "lo": -0.3, "hi": 0.4,
                    "n_groups": 5, "n_tracks": 100},
        "lab.gc_lin": {"scale": "add", "center": 0.0, "sd": 1.0, "lo": -1.5, "hi": 1.6,
                       "n_groups": 5, "n_tracks": 100},
        "lab.frag_shift_bp": {"scale": "add", "center": 0.0, "sd": 20.0, "lo": -30.0,
                              "hi": 35.0, "n_groups": 5, "n_tracks": 80},
        "platform.gc_lin": {"scale": "add", "center": 0.0, "sd": 0.3, "lo": -0.5, "hi": 0.4,
                            "n_groups": 4, "n_tracks": 90},
        "platform.nb_size_mult": {"scale": "log", "center": 0.0, "sd": 0.2, "lo": -0.33,
                                  "hi": 0.33, "n_groups": 0, "n_tracks": 0}}}
    pr = N.to_priors(fit)
    want = {f"nuisance.{p}.{s}" for p in N.PARAMS for s in ("lo", "hi")} | {
        "lab.snr_sd", "lab.gc_lin_sd", "lab.frag_sd_bp", "platform.gc_lin_sd",
        "platform.nb_size_mult_sd"}
    assert set(pr) == want
    assert all(type(v) is float for v in pr.values())
    assert pr["nuisance.lab.snr.lo"] == pytest.approx(math.exp(-0.3))   # multiplier scale
    assert pr["nuisance.lab.gc_lin.hi"] == 1.6
    assert pr["lab.frag_sd_bp"] == 20.0
    assert N.bound(10.0, "lab.snr", pr) == pytest.approx(math.exp(0.4))


def test_track_stats_recovers_gc_slope():
    rng = np.random.default_rng(1)
    n = 200_000
    gcx = {"c": rng.uniform(-0.15, 0.25, n)}
    valid = {"c": np.ones(n, bool)}
    lam = 5.0 * np.exp(2.0 * gcx["c"])
    arrs = {"c": rng.poisson(lam).astype(float)}
    s = N.track_stats(arrs, valid, gcx, ext=1000.0)
    assert s["gc_slope"] == pytest.approx(2.0, abs=0.15)
    assert s["ext_bp"] == 500.0                    # clipped
    assert math.isfinite(s["log_top1"])


def test_v4_sds_reads_priors():
    v4 = N.v4_sds()
    assert set(v4) == set(N.PARAMS)
    assert all(v > 0 for v in v4.values())


def test_single_group_assay_rows_are_not_informative():
    rows = [{"assay": "ATAC"}, {"assay": "ATAC"}, {"assay": "H3"}, {"assay": "H3"}]
    Z, names, _ = N._onehot(["S", "S", "R", "B"])
    nt = dict(zip(names, N.informative_tracks(rows, Z)))
    assert nt == {"B": 1.0, "R": 1.0, "S": 0.0}
