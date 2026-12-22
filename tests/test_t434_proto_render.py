"""t434 next/proto_render: the sums scorer's helpers and the laptop analysis."""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

from tools.t434 import proto_render as P
from tools.t434 import proxy as PX
from tools.t434 import single as S

ROOT = Path(__file__).resolve().parents[1]


def _analyze():
    p = ROOT / "cruxvault/results/t434/next/proto_render/analyze.py"
    spec = importlib.util.spec_from_file_location("proto_render_analyze", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _row(x, y, A=None, ref=None, **kw):
    top = y >= PX.top1_threshold(y)
    return {**{k: "" for k in P.COLS}, **P.stat_row(x, y, top, A, ref), **kw}


def test_assay_ref_leaves_the_library_out():
    refs = [{"track": "a", "assay": "X", "q9999": "10", "max": "50", "top1": "5", "mean": "1"},
            {"track": "b", "assay": "X", "q9999": "20", "max": "80", "top1": "7", "mean": "1"},
            {"track": "c", "assay": "Y", "q9999": "99", "max": "99", "top1": "9", "mean": "1"}]
    full = P.assay_ref(refs, "X")
    assert (full["n"], full["q"], full["max"], full["contrast"]) == (2, 15.0, 80.0, 5.0)
    loo = P.assay_ref(refs, "X", leave_out="b")
    assert (loo["n"], loo["q"], loo["max"], loo["contrast"]) == (1, 10.0, 50.0, 4.0)
    assert P.assay_ref(refs, "Y", leave_out="c") is None


def test_scorer_lengths_and_cut_follow_the_scorer_rule():
    core = {"c": (np.zeros(100, np.float32), None, None)}
    bl = {"c": np.array([3, 5, 200])}
    lens = P.scorer_lengths(core, {"c": np.zeros(97)}, bl, ["c"])
    assert lens == {"c": 97}                      # 100 - 2 blacklisted = 98, cut to the truth's 97
    assert P.cut({"c": np.arange(97.0)}, lens, ["c"]).shape == (97,)
    assert P.cut({"c": np.arange(96.0)}, lens, ["c"])[-1] == 0.0
    with pytest.raises(ValueError):
        P.scorer_lengths(core, {"c": np.zeros(90)}, bl, ["c"])


def test_blend_is_mean_matched_and_share_zero_is_the_cross_cell_term():
    rng = np.random.default_rng(0)
    core = {"c": (rng.gamma(1, 1, 500).astype(np.float32), np.ones(500, np.float32), None)}
    vx = {"c": rng.gamma(1, 1, 500) * 0.3}
    b, s = P.blended(core, vx, 0.0, ["c"])
    assert s == pytest.approx(core["c"][0].astype(np.float64).sum() / vx["c"].sum())
    assert np.allclose(b["c"][0], vx["c"] * s, rtol=1e-5)
    b1, _ = P.blended(core, vx, 1.0, ["c"])
    assert np.allclose(b1["c"][0], core["c"][0], rtol=1e-5)


def test_pavg_average_leave_one_out(tmp_path):
    d = tmp_path / "X"
    d.mkdir()
    np.save(d / "c.npy", np.arange(5.0) * 3)
    (d / "members.txt").write_text("a\tE1\nb\tE2\nc\tE3\n")
    A, n = P.pavg_average(tmp_path, "X", ["c"])
    assert n == 3 and np.allclose(A["c"], np.arange(5.0))
    A, n = P.pavg_average(tmp_path, "X", ["c"], own={"c": np.arange(5.0)})
    assert n == 2 and np.allclose(A["c"], np.arange(5.0))
    assert P.pavg_average(tmp_path, "X", ["c", "d"]) == (None, 0)


def test_anchor_from_sums_equals_the_pilot_anchor_on_the_track():
    A = _analyze()
    rng = np.random.default_rng(1)
    y = rng.gamma(0.5, 2.0, 5000)
    x = 0.4 * y + rng.gamma(0.5, 1.0, 5000)
    refv = np.sort(rng.gamma(0.5, 3.0, 5000))
    contrast = S.height(refv) - float(refv.mean())
    r = _row(x, y, ref_contrast=contrast)
    full = S.top_anchor(x, refv)                               # the pilot's full anchor
    assert A.meas(r, A.anchor_slope(r, 1.0))["mse"] == pytest.approx(float(np.mean((full - y) ** 2)))
    assert A.anchor_slope(r, 0.0) == 1.0
    half = x.mean() + A.anchor_slope(r, 0.5) * (x - x.mean())
    assert A.meas(r, A.anchor_slope(r, 0.5))["mse"] == pytest.approx(float(np.mean((half - y) ** 2)))


def test_map_fit_and_measures_from_sums():
    A = _analyze()
    rng = np.random.default_rng(2)
    x = rng.gamma(0.5, 2.0, 4000)
    avg = rng.gamma(0.5, 2.0, 4000)
    y = 0.3 + 0.7 * x + 0.5 * avg + rng.normal(0, 0.1, 4000)
    r = _row(x, y, A=avg)
    a, b, c = A.ols_map(r)
    assert (a, b, c) == pytest.approx((0.3, 0.7, 0.5), abs=0.02)
    m = A.map_meas(r, a, b, c)
    p = a + b * x + c * avg
    assert m["mse"] == pytest.approx(float(np.mean((p - y) ** 2)))
    assert m["r"] == pytest.approx(float(np.corrcoef(p, y)[0, 1]))
    assert A.map_meas(r, 0.0, 1.0, 0.0)["mse"] == pytest.approx(A.meas(r)["mse"])


def test_compare_spread_worst_and_verdict():
    A = _analyze()
    ref = {"t1": {"mse": 1.0, "r": 0.5}, "t2": {"mse": 2.0, "r": 0.6}}
    e = {"t1": {"mse": 2.0, "r": 0.6}, "t2": {"mse": 2.0, "r": 0.6}}
    c = A.compare(e, ref)
    assert c["primary"] == pytest.approx(math.log(2) / 2) and c["d_r"] == pytest.approx(0.05)
    assert c["better"] == 0 and c["n"] == 2
    assert A.spread([ref, ref]) == 0.0
    assert A.worst([e, ref], ref) == pytest.approx(math.log(2) / 2)
    assert (A.verdict(0.01, 0.02), A.verdict(-0.05, 0.02), A.verdict(0.05, 0.02)) == ("tie", "better", "worse")


def test_scored_equals_the_scorer_bins():
    from tools.t406 import common as C
    rng = np.random.default_rng(3)
    raw = {"a": rng.gamma(1, 1, 300).astype(np.float32), "b": rng.gamma(1, 1, 200).astype(np.float32)}
    bl = {"a": np.array([0, 7, 250]), "b": np.array([199, 400])}
    truth = {"a": rng.gamma(1, 1, 297).astype(np.float32), "b": rng.gamma(1, 1, 198).astype(np.float32)}
    core = {c: (raw[c], None, None) for c in raw}
    lens = P.scorer_lengths(core, truth, bl, ["a", "b"])
    x, y = C.scorer_bins(raw, truth, bl=bl, chroms=["a", "b"])
    assert np.array_equal(P.scored(raw, bl, lens, ["a", "b"]), x)
    assert np.array_equal(P.cut(truth, lens, ["a", "b"]), y)


def test_pc_alpha_recovers_the_cell_code_from_the_cells_own_assays():
    rng = np.random.default_rng(4)
    n_cells, k, bins = 12, 3, 4000
    cells = [f"C{i}" for i in range(n_cells)]
    code = rng.normal(0, 1, (n_cells + 1, k))               # the last row is the target cell

    def assay():
        basis = rng.normal(0, 1, (k, bins))
        mean = rng.normal(0, 1, bins)
        return mean + code @ basis

    La = assay()
    V, share = P.pc_directions(La[:n_cells], k)
    assert share > 0.999
    own = []
    for _ in range(4):
        Lb = assay()
        own.append((Lb[n_cells], Lb[:n_cells], cells))
    alpha, n_used, r2 = P.pc_alpha(V, cells, own, ridge=1e-9)
    assert n_used == 4 and r2 > 0.99
    mu = La[:n_cells].mean(0)
    pred = mu + alpha @ (V.T @ (La[:n_cells] - mu))
    assert np.corrcoef(pred - mu, La[n_cells] - mu)[0, 1] > 0.99
    assert P.pc_alpha(V, cells, [])[1] == 0                  # no own assay: alpha 0, the mean


def test_expected_fast_is_the_renderers_expectation_within_the_rounding():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    from onion_eval import signal_from_counts as SF
    rng = np.random.default_rng(5)
    mu = np.exp(rng.uniform(np.log(0.05), np.log(300), 400))
    lam = np.exp(rng.uniform(np.log(0.5), np.log(20), 400))
    size = np.exp(rng.uniform(np.log(0.1), np.log(5), 400))
    fast, n_unique = P.expected_fast(SF, mu, size, lam)
    exact = SF.nb_expected_neglog10p(mu, size, 1.0, lam)
    assert n_unique <= 400
    assert np.max(np.abs(fast - exact) / np.maximum(exact, 0.05)) < 0.02
    # the expectation is never below the plug-in score by more than the floor() step allows,
    # and is above it where the count is uncertain (Jensen)
    assert np.mean(exact) > np.mean(SF.plug_in_neglog10p(mu, 1.0, lam))


def test_lam_and_mu_reproduces_render():
    from tools.t434 import recipe as RC
    Sg, _ = RC.sfc()
    rng = np.random.default_rng(6)
    v = rng.gamma(0.5, 2.0, 3000)
    n = np.full(3000, 0.3)
    ctl = rng.gamma(2.0, 0.5, 3000)
    avg = rng.gamma(2.0, 4.0, 3000)
    for proc in (RC.Processing("single", 3e7, 200.0, True, 36.0, 3e7, "mixed", 4e7),
                 RC.Processing("paired", 6e7, 180.0, True, 100.0, None, "predicted", 4e7),
                 RC.Processing("single", 5e7, 150.0, False, 36.0, None, "none", None)):
        mu, lam = P.lam_and_mu(Sg, v, n, ctl, proc, avg)
        mine = Sg.plug_in_neglog10p(mu, 1.0, lam).astype(np.float32)
        assert np.array_equal(mine, RC.render(v, n, ctl, proc, np.inf, avg))
