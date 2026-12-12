"""t406 E4: the pure parts of tools/t406/iso.py (isotonic height calibration)."""
import numpy as np
import pytest

from tools.t406 import iso as I


def _brute_iso(y):
    """Exact isotonic LS for small n: min over non-decreasing fits by the max-min formula."""
    n = len(y)
    return np.array([max(min(np.mean(y[i:j + 1]) for j in range(k, n)) for i in range(k + 1))
                     for k in range(n)])


def test_pav_toy_case():
    x = np.arange(6.0)
    y = np.array([1.0, 3.0, 2.0, 4.0, 3.5, 5.0])
    kx, ky = I.pav(x, y)
    fit = I.iso_apply((kx, ky), x)
    assert fit == pytest.approx([1.0, 2.5, 2.5, 3.75, 3.75, 5.0])
    assert np.sum((fit - y) ** 2) == pytest.approx(0.625)


def test_pav_matches_brute_force_and_is_monotone():
    rng = np.random.default_rng(3)
    for _ in range(20):
        x = rng.permutation(12).astype(float)
        y = rng.normal(size=12) + 0.2 * x
        fit = I.iso_apply(I.pav(x, y), x)
        o = np.argsort(x)
        assert fit[o] == pytest.approx(_brute_iso(y[o]), abs=1e-12)
        assert np.all(np.diff(fit[o]) >= -1e-12)
    # monotone on new points too, clipped outside the range, ties pooled
    xs = np.linspace(-5, 20, 500)
    g = I.iso_apply(I.pav(x, y), xs)
    assert np.all(np.diff(g) >= -1e-12)
    kx, ky = I.pav([1.0, 1.0, 2.0], [0.0, 2.0, 0.5])
    assert I.iso_apply((kx, ky), [1.0, 2.0]) == pytest.approx([2.5 / 3, 2.5 / 3])   # tie mean 1 (w 2) pooled with 0.5


def test_subsample_fixed_seed():
    a, b = I.subsample_idx(10_000, 100), I.subsample_idx(10_000, 100)
    assert np.array_equal(a, b) and a.size == 100 and np.all(np.diff(a) > 0)
    assert np.array_equal(I.subsample_idx(50, 100), np.arange(50))


def test_fold_targets_excluded_from_fits():
    rng = np.random.default_rng(0)
    meta = {"T1": {"assay": "H3K4me3", "assay_class": "narrow_histone"},
            "T2": {"assay": "H3K27ac", "assay_class": "narrow_histone"},
            "C25M21": {"assay": "H3K4me2", "assay_class": "narrow_histone"},
            "T4": {"assay": "H3K27me3", "assay_class": "broad_histone"}}
    samples = {t: (rng.normal(size=50), rng.normal(size=50)) for t in meta}
    samples["C25M21"] = (np.zeros(50), np.full(50, 1e6))      # would dominate any fit it entered
    f = I.fit_groups(samples, meta, exclude={"C25M21"})
    assert f["sharp active"]["tracks"] == ["T1", "T2"]
    assert f["sharp active"]["n_bins"] == 100
    assert "C25M21" not in sum((v["tracks"] for v in f.values()), [])
    assert np.max(f["sharp active"]["knots"][1]) < 1e3
    assert f["repressive"]["tracks"] == ["T4"]
    assert set(I.fit_groups(samples, meta, exclude={"T4"}, groups={"sharp active"})) == {"sharp active"}


def test_gate_rule():
    eff = [{"set": "pefold", "candidate": I.ARM, "reference": "fair", "measure": "r2_raw", "n": 14,
            "value": 0.5, "boot_lo": 0.1, "boot_hi": 0.9},
           {"set": "pefold", "candidate": I.ARM, "reference": "fair", "measure": "gwcorr", "n": 14,
            "value": 0.0, "boot_lo": -0.004, "boot_hi": 0.01}]
    meds = [{"set": "pefold", "arm": "fair", "median_mse1obs": 10.0},
            {"set": "pefold", "arm": I.ARM, "median_mse1obs": 9.0}]
    assert I.gate(eff, meds)["verdict"] == "pass"
    meds[1]["median_mse1obs"] = 10.5
    assert I.gate(eff, meds)["verdict"] == "fail"
