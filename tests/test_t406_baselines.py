"""t406 D3: the baseline statistics on planted data (tools/t406/baselines.py)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.t406 import baselines as B  # noqa: E402
from tools.t406 import common as C  # noqa: E402


def test_partial_r_removes_the_average():
    rng = np.random.default_rng(0)
    a = rng.normal(size=200_000)
    e = rng.normal(size=a.shape[0])                    # what the model adds beyond the Average
    p = a + 0.5 * e + 0.1 * rng.normal(size=a.shape[0])
    t = 2.0 * a + e + rng.normal(size=a.shape[0])
    # after removing a from both, p ~ 0.5e + noise(0.1), t ~ e + noise(1)
    want = (0.5 * 1.0) / np.sqrt((0.25 + 0.01) * 2.0)
    assert B.partial_r(p, t, a) == pytest.approx(want, abs=0.01)
    # closed form of the partial correlation
    rpt, rpa, rta = C.pearson(p, t), C.pearson(p, a), C.pearson(t, a)
    closed = (rpt - rpa * rta) / np.sqrt((1 - rpa ** 2) * (1 - rta ** 2))
    assert B.partial_r(p, t, a) == pytest.approx(closed, abs=1e-9)
    # a prediction that is only the Average adds nothing
    assert abs(B.partial_r(a + 1e-3 * rng.normal(size=a.shape[0]), t, a)) < 0.02


def test_mean_blend_is_scale_free():
    rng = np.random.default_rng(1)
    t = rng.normal(size=100_000)
    p = t + rng.normal(size=t.shape[0])
    a = t + rng.normal(size=t.shape[0])                # independent errors: the blend helps
    r = B.mean_blend_r(p, a, t)
    assert r == pytest.approx(np.sqrt(2 / 3), abs=0.01)
    assert r > C.pearson(p, t) + 0.05
    assert B.mean_blend_r(100 * p + 7, 0.01 * a - 3, t) == pytest.approx(r, abs=1e-9)


def test_leave_target_out_average():
    rng = np.random.default_rng(2)
    members = rng.gamma(0.5, 2.0, size=(6, 1000))
    total = members.sum(axis=0).astype(np.float32).astype(np.float64)   # stored float32
    loo = B.loo_average(total, members[2], 6)
    rebuilt = np.delete(members, 2, axis=0).mean(axis=0)
    assert np.max(np.abs(loo - rebuilt)) < 1e-5
    assert np.allclose(B.loo_average(total, None, 6), total / 6)
    # the leave-target-out Average correlates less with the target than the stored one
    t = members[2]
    assert C.pearson_log1p(total / 6, t) > C.pearson_log1p(loo, t)


def test_leak_row_flags_a_second_same_cell_member(monkeypatch):
    rows = {"a": {"cell": "C01"}, "b": {"cell": "C02"}, "c": {"cell": "C02"}}
    monkeypatch.setattr(B, "avg_group", lambda h5, assay: (3, ["a", "b", "c"]))
    r = dict(track="C02M22", cell="C02", assay_name="H3K4me3", measurement_id="x")
    assert B._leak_row("validation", r, "h5", rows)["target_in_model_average"] == "yes"
    r1 = dict(r, cell="C01")
    row = B._leak_row("validation", r1, "h5", rows)
    assert row["target_in_model_average"] == "no" and row["model_subtracts_own"] == 1
    r3 = dict(r, cell="C09")
    assert B._leak_row("validation", r3, "h5", rows)["same_cell_any_member"] == 0


def test_entrant_medians_use_the_scored_tracks():
    long_rows = [dict(entrant="E", board="moesm2", experiment=e, assay=e[3:], gwcorr=str(g))
                 for e, g in (("C01M22", 0.1), ("C02M22", 0.3), ("C03M17", 0.5), ("C04M17", 0.9))]
    out = B.entrant_medians(long_rows, {"moesm2": {"C01M22", "C02M22", "C03M17"}})
    assert len(out) == 1
    assert out[0]["n"] == 3 and out[0]["median_gwcorr"] == pytest.approx(0.3)
    assert out[0]["M22"] == pytest.approx(0.2) and out[0]["M17"] == pytest.approx(0.5)


def test_slug_matches_max_folders():
    assert B.slug("Hongyang Li and Yuanfang Guan v1") == "Hongyang_Li_and_Yuanfang_Guan_v1"
    assert B.slug("KKT-ENCODE-Impute") == "KKT-ENCODE-Impute"
