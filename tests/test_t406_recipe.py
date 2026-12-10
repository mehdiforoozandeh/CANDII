"""t406 E2: the pure parts of tools/t406/recipe.py (Max's recipe port)."""
import math

import numpy as np
import pytest

from tools.t406 import recipe as R
from tools.t406.common import paired_bootstrap


def _grid(track, assay, cls, r_by_ceiling, rendering="requested"):
    return [{"set": "sparse", "track": track, "assay": assay, "assay_class": cls,
             "rendering": rendering, "ceiling": R._g(c), "r": r, "s": 1.0, "offset": 0.0, "var_y": 1.0}
            for c, r in r_by_ceiling.items()]


def test_shrink_analytic_equals_direct():
    rng = np.random.default_rng(1)
    y = rng.gamma(0.5, 2.0, 20000)
    x = 0.6 * y + rng.gamma(0.5, 1.5, 20000) + 0.3
    m = R.moments(x, y)
    for b in (1.0, 0.7, 0.35):
        xs = m["mean_x"] + b * (x - m["mean_x"])
        d = R.moments(xs, y)
        a = R.shrunk(m, b)
        assert a["r2_raw"] == pytest.approx(d["r2_raw"], rel=1e-9, abs=1e-12)
        assert a["mse"] == pytest.approx(d["mse"], rel=1e-9)
        assert d["r"] == pytest.approx(m["r"], abs=1e-12)          # the shrink keeps gwcorr
        # decomposition r^2 - (s - r)^2 - offset
        assert a["r2_raw"] == pytest.approx(a["attainable"] - a["lost_height"] - a["offset"], abs=1e-12)


def test_fit_ceilings_rule():
    ce = {c: 0.5 for c in R.CEILS}
    rows = []
    # assay A: best at 40 (0.70); 80 within 0.005 (0.698); the rest lower -> largest within tol = 80
    curve = {c: 0.5 for c in R.CEILS}
    curve.update({40.0: 0.70, 80.0: 0.698, 160.0: 0.69})
    rows += _grid("T1", "A", "narrow_histone", curve) + _grid("T2", "A", "narrow_histone", curve)
    # assay B: flat -> no cap (inf is the largest within tol)
    rows += _grid("T3", "B", "broad_histone", ce) + _grid("T4", "B", "broad_histone", ce)
    # assay C: one fit target -> no cap
    rows += _grid("T5", "C", "broad_histone", curve)
    rows += _grid("T1", "A", "narrow_histone", {math.inf: 0.1}, rendering="fair")   # ignored
    f = R.fit_ceilings(rows)
    assert f["A"]["ceiling"] == 80.0 and f["A"]["best_ceiling"] == 40.0 and f["A"]["n"] == 2
    assert math.isinf(f["B"]["ceiling"])
    assert math.isinf(f["C"]["ceiling"]) and f["C"]["n"] == 1


def test_fit_rho_groups_and_clip():
    rows = (_grid("T1", "H3K4me3", "narrow_histone", {math.inf: 0.8})
            + _grid("T2", "DNase-seq", "accessibility_dnase", {math.inf: 0.6})
            + _grid("T3", "H3K27me3", "broad_histone", {math.inf: -0.2})
            + _grid("T4", "H2AFZ", "narrow_histone", {math.inf: 0.4})
            + _grid("T5", "H3K4me3", "narrow_histone", {40.0: 0.99}))            # capped: ignored
    rho = R.fit_rho(rows)
    assert rho["sharp active"]["rho"] == pytest.approx(0.6) and rho["sharp active"]["n"] == 2
    assert rho["accessibility"]["rho"] == pytest.approx(0.7)                  # DNase + H3K4me3
    assert rho["repressive"]["rho"] == 0.0                                    # max(r, 0)
    assert R.mark_group("H2AFZ", "narrow_histone") == "sharp active"
    assert R.mark_group("H3K9me3", "broad_histone") == "repressive"
    assert R.mark_group("H2BK5ac", "broad_histone") == "broad active"


def test_requested_cov_changes_only_processing():
    fair = [{"track": "C1M01", "route": "chip", "depth_reads": "50000000", "read_length": "36",
             "frag_len": "150", "extsize": "150", "control_extsize": "154", "measurement_id": "m1",
             "control_depth_reads": "50000000", "control": "/p/control/C1M01.h5", "frag_len_source": "x"},
            {"track": "C1M02", "route": "dnase", "depth_reads": "50000000", "read_length": "36",
             "frag_len": "150", "extsize": "150", "control_extsize": "", "measurement_id": "m2",
             "control_depth_reads": "", "control": "none", "frag_len_source": "x"}]
    meas = {"m1": {"depth_reads": "22286014", "read_length": "76"},
            "m2": {"depth_reads": "43584083", "read_length": "36"}}
    ext = {"m1": {"extsize": "190"}, "m2": {"extsize": "999"}}
    q = R.requested_cov(fair, meas, ext)
    assert q[0]["depth_reads"] == "22286014" and q[0]["read_length"] == "76"
    assert q[0]["extsize"] == q[0]["frag_len"] == "190"
    assert q[0]["control"] == fair[0]["control"] and q[0]["control_depth_reads"] == "50000000"
    assert q[0]["control_extsize"] == "154"
    assert q[1]["extsize"] == "150" and q[1]["depth_reads"] == "43584083"   # DNase d stays fixed


def test_boot_mean_uses_paired_bootstrap_draws():
    d = np.random.default_rng(3).normal(0.02, 0.05, 14)
    v, lo, hi = R.boot_mean(d)
    rng = np.random.default_rng(0)
    idx = rng.integers(0, 14, size=(10_000, 14))
    assert v == pytest.approx(d.mean())
    assert lo == pytest.approx(np.percentile(d[idx].mean(axis=1), 2.5))
    assert hi == pytest.approx(np.percentile(d[idx].mean(axis=1), 97.5))
    assert paired_bootstrap(d)[0] == pytest.approx(np.median(d))


def _arm_grid():
    g = []
    for i, (t, a, cls) in enumerate((("C1M22", "H3K4me3", "narrow_histone"),
                                    ("C2M17", "H3K27me3", "broad_histone"))):
        for rend, c, r, s in (("fair", math.inf, 0.5, 1.5), ("requested", math.inf, 0.55, 2.0),
                              ("requested", 5.0, 0.60, 1.2)):
            g.append({"set": "pefold", "track": t, "assay": a, "assay_class": cls, "rendering": rend,
                      "ceiling": R._g(c), "r": r, "s": s, "offset": 0.01, "var_y": 2.0})
    return g


def test_arm_rows_apply_fits():
    ce = {"H3K27me3": {"ceiling": 5.0}, "H3K4me3": {"ceiling": math.inf}}
    rho = {"sharp active": {"rho": 0.7}, "repressive": {"rho": 0.4}}
    pt = R.arm_rows(_arm_grid(), ce, rho, "pefold", {})
    k = {(r["track"], r["arm"]): r for r in pt}
    assert len(pt) == 8
    rec = k[("C2M17", "recipe")]
    assert rec["ceiling"] == 5.0 and rec["slope"] == 0.4 and rec["r"] == 0.60
    assert rec["r2_raw"] == pytest.approx(2 * 0.4 * 0.6 * 1.2 - 0.16 * 1.44 - 0.01)
    assert k[("C1M22", "recipe")]["r"] == 0.55 and k[("C1M22", "recipe")]["slope"] == 0.7
    assert k[("C1M22", "requested")]["r2_raw"] == pytest.approx(2 * .55 * 2 - 4 - .01)


def test_gate():
    def e(meas, lo):
        return {"set": "pefold", "candidate": "recipe", "reference": "fair", "group_kind": "all",
                "measure": meas, "boot_lo": lo}
    assert R.gate([e("r2_raw", 0.01), e("gwcorr", -0.005)])["verdict"] == "pass"
    assert R.gate([e("r2_raw", -0.01), e("gwcorr", 0.0)])["verdict"] == "fail"
    assert R.gate([e("r2_raw", 0.01), e("gwcorr", -0.0051)])["verdict"] == "fail"


def test_scaled_h5_gives_k_times_mu_plus_eps(tmp_path):
    h5py = pytest.importorskip("h5py")
    src = tmp_path / "a.h5"
    mu = np.array([0.0, 1.5, 300.0, 60000.0], np.float16)
    with h5py.File(src, "w") as f:
        f.create_group("mu").create_dataset("chr21", data=mu)
    n = R._scaled_h5(src, tmp_path / "b.h5", 1000.0, ["chr21"], 4.0)
    with h5py.File(tmp_path / "b.h5", "r") as f:
        got = f["mu"]["chr21"][:].astype(np.float64) + R.EPS       # the frozen convert adds EPS
    want = 4.0 * (np.minimum(mu.astype(np.float64), 1000.0) + R.EPS)
    assert n == 1
    assert np.allclose(got, want, rtol=1e-6, atol=1e-6)
    assert np.isfinite(got).all()                                  # no float16 overflow at 4 x 60000


def test_k_arm_rows_only_broad():
    g = _arm_grid()
    g += [dict(r, rendering=R.K_REND, r=0.62, s=3.0) for r in g if r["rendering"] == "requested"]
    ce = {"H3K27me3": {"ceiling": 5.0}, "H3K4me3": {"ceiling": math.inf}}
    rho = {"sharp active": {"rho": 0.7}, "repressive": {"rho": 0.4}}
    pt = R.arm_rows(g, ce, rho, "pefold", {})
    k = {r["track"]: r for r in R.k_arm_rows(g, ce, {"repressive": {"rho": 0.2}}, pt)}
    rec = {r["track"]: r for r in pt if r["arm"] == "recipe"}
    assert k["C1M22"]["r2_raw"] == rec["C1M22"]["r2_raw"]           # narrow: unchanged
    assert k["C2M17"]["slope"] == 0.2 and k["C2M17"]["r"] == 0.62 and k["C2M17"]["ceiling"] == 5.0
    assert k["C2M17"]["arm"] == R.K_ARM
