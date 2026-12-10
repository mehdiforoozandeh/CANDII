"""t406 F3 conversion ladder: the pure pieces of tools/t406/pconv.py."""
import math

import numpy as np
import pytest

from tools.t406 import pconv as P

OWN = {"depth_reads": 22e6, "extsize": 190.0, "control_depth_reads": 33e6, "control_extsize": 180.0}
FAIR = {"depth_reads": 50e6, "extsize": 150.0, "control_depth_reads": 50e6, "control_extsize": 154.0}


def test_acc_matches_direct_measures_over_chunks():
    rng = np.random.default_rng(0)
    y = rng.gamma(0.5, 2.0, 10_000)
    x = 0.6 * y + rng.normal(0, 0.5, y.size)
    thr = P.top1_threshold(np.sort(y))
    acc = P.Acc()
    for lo in range(0, y.size, 3_333):
        sl = slice(lo, lo + 3_333)
        acc.add(x[sl], y[sl], y[sl] >= thr)
    r = acc.result()
    d = y - x
    top = y >= thr
    assert r["gwcorr"] == pytest.approx(np.corrcoef(x, y)[0, 1], abs=1e-12)
    assert r["mse"] == pytest.approx(np.mean(d * d), rel=1e-12)
    assert r["nmse"] == pytest.approx(np.mean(d * d) / np.var(y), rel=1e-10)
    assert r["mse1obs"] == pytest.approx(np.mean(d[top] ** 2), rel=1e-12)
    assert r["top1_ratio"] == pytest.approx(x[top].mean() / y[top].mean(), rel=1e-12)
    assert r["s"] == pytest.approx(x.std() / y.std(), rel=1e-10)


def test_top1_threshold_selects_one_percent():
    v = np.arange(1000, dtype=float)
    assert P.top1_threshold(v) == 990.0
    assert (v >= P.top1_threshold(v)).sum() == 10


def test_pair_acc():
    rng = np.random.default_rng(1)
    a, b = rng.random(500), rng.random(500)
    q = P.PairAcc()
    q.add(a[:200], b[:200])
    q.add(a[200:], b[200:])
    assert q.r() == pytest.approx(np.corrcoef(a, b)[0, 1], abs=1e-12)
    assert q.mean_ratio() == pytest.approx(a.sum() / b.sum())


def test_running_mean_full_window_divisor():
    x = np.arange(10, dtype=float)
    m = P.running_mean(x, 4)
    naive = np.array([x[max(0, i - 2):max(0, i + 2)].sum() / 4 for i in range(10)])
    assert np.allclose(m, naive)
    assert np.allclose(P.running_mean(np.ones(50), 5)[5:-5], 1.0)


def test_norm_control_depth_and_extension():
    v = P.norm_control(np.array([10.0]), depth=25e6, ext=300.0)
    assert v[0] == pytest.approx(10.0 * 2.0 * 0.5)


def test_variant_specs_rungs_follow_their_pieces():
    sp = {s["variant"]: s for s in P.variant_specs(OWN, FAIR, chip=True)}
    for k in ("obsT_obsC", "predT_obsC", "obsT_predC", "predT_predC", "predT_noC", "predT_avgC"):
        assert k in sp
    oo, po, op, pp = (sp[k]["cov"] for k in ("obsT_obsC", "predT_obsC", "obsT_predC", "predT_predC"))
    assert oo["depth_reads"] == OWN["depth_reads"] and oo["control_depth_reads"] == OWN["control_depth_reads"]
    assert po["depth_reads"] == 50e6 and po["control_depth_reads"] == OWN["control_depth_reads"]
    assert op["depth_reads"] == OWN["depth_reads"] and op["control_extsize"] == FAIR["control_extsize"]
    assert pp["depth_reads"] == 50e6 and pp["extsize"] == FAIR["extsize"]
    assert sp["predT_noC"]["C"] is None
    assert sp["obsT50_obsC"]["kT"] == pytest.approx(50e6 / 22e6)
    g = sp["pp_D100M_classext"]
    assert g["kT"] == 2.0 and g["kC"] == 2.0 and g["cov"]["depth_reads"] == 100e6
    assert g["cov"]["control_depth_reads"] == 100e6 and g["kind"] == "fair"
    assert sp["pp_Down_classext"]["kind"] == "oracle"
    assert sp["pp_D50M_ownext"]["kind"] == "oracle"
    assert sp["pp_D50M_classext"]["kT"] == 1.0


def test_variant_specs_dnase_has_no_control():
    sp = P.variant_specs({**OWN, "extsize": 150.0}, FAIR, chip=False)
    assert all(s["C"] is None for s in sp)
    assert {"obsT_noC", "predT_noC", "pp_D50M_classext"} <= {s["variant"] for s in sp}


def _row(t, v, g, m, n, s1):
    return {"track": t, "variant": v, "kind": "fair", "gwcorr": g, "mse": m, "nmse": n,
            "mse1obs": s1, "top1_ratio": 1.0, "s": 1.0}


def test_decomposition_parts_add_up():
    rows = []
    for t, (oo, po, op, pp) in {"A": (0.9, 0.6, 0.8, 0.5), "B": (0.8, 0.5, 0.7, 0.45)}.items():
        for v, g in zip(("obsT_obsC", "predT_obsC", "obsT_predC", "predT_predC"), (oo, po, op, pp)):
            rows.append(_row(t, v, g, 1 - g, 1 - g, 1 - g))
    _, dec = P.decomposition(rows)
    by = {(r["measure"], r["part"]): r["median"] for r in dec}
    assert by[("gwcorr", "total")] == pytest.approx(np.median([-0.4, -0.35]))
    assert by[("gwcorr", "treatment")] == pytest.approx(-0.3)
    assert by[("gwcorr", "control")] == pytest.approx(-0.1)
    assert by[("gwcorr", "interaction")] == pytest.approx(np.median([0.0, 0.05]))


def test_summarize_ranks_and_reference_delta():
    rows = []
    for t in ("A", "B", "C"):
        rows.append(_row(t, "predT_predC", 0.5, 2.0, 1.0, 9.0))
        rows.append(_row(t, "better", 0.6, 1.0, 0.5, 4.0))
    cols, out = P.summarize(rows)
    assert out[0]["variant"] == "better" and out[0]["mean_rank"] == 1.0
    assert out[0]["d_gwcorr"] == pytest.approx(0.1)
    assert out[0]["d_mse1obs"] == pytest.approx(-5.0)
    assert math.isclose(out[1]["d_gwcorr"], 0.0, abs_tol=1e-12)


def test_truth_matched_specs():
    sp = {s["variant"]: s for s in P.truth_matched_specs(FAIR, "narrow_histone", chip=True)}
    s = sp["tm_D60M_d210_rescaled"]
    assert s["kT"] == pytest.approx(1.2 * 210 / 150) and s["kC"] == pytest.approx(1.2)
    assert s["cov"]["depth_reads"] == 60e6 and s["cov"]["extsize"] == 210.0
    assert sp["tm_D60M_d210"]["kT"] == pytest.approx(1.2)
    assert "tm_D30M_d210" in sp
    dn = P.truth_matched_specs({**FAIR, "extsize": 150.0}, "accessibility_dnase", chip=False)
    assert len(dn) == 1 and dn[0]["C"] is None and dn[0]["cov"]["extsize"] == 73.0
    assert dn[0]["kT"] == pytest.approx(2.0 * 73 / 150)
