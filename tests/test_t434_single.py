"""t434 next/single: the proxy scorer's pure parts (`tools/t434/single.py`)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from tools.t434 import single as S


def _row(source, track, mse, r, height=1.0, var_y=2.0):
    return {"source": source, "track": track, "mse": str(mse), "r": str(r), "var_y": str(var_y),
            "height": str(height)}


def test_pool_is_the_arithmetic_mean_and_keeps_a_missing_control():
    a = {"chr1": (np.array([1.0, 3.0]), np.array([2.0, 2.0]), np.array([0.0, 4.0]))}
    b = {"chr1": (np.array([3.0, 5.0]), np.array([4.0, 6.0]), np.array([2.0, 0.0]))}
    v, n, ctl = S.pool([a, b])["chr1"]
    assert v.tolist() == [2.0, 4.0] and n.tolist() == [3.0, 4.0] and ctl.tolist() == [1.0, 2.0]
    c = {"chr1": (np.array([1.0]), np.array([1.0]), None)}
    assert S.pool([c, c])["chr1"][2] is None


def test_height_is_the_mean_of_the_top_one_percent():
    v = np.arange(1000, dtype=float)
    assert S.height(v) == pytest.approx(np.arange(990, 1000).mean())
    assert S.height(np.array([2.0, 7.0])) == 7.0


def test_pearson_and_mean_pairs():
    x = np.array([1.0, 2.0, 3.0, 5.0])
    assert S.pearson(x, 2 * x + 1) == pytest.approx(1.0)
    assert S.pearson(x, -x) == pytest.approx(-1.0)
    assert S.mean_pairs([1.0, 2.0, 4.0], lambda a, b: b - a) == pytest.approx((1 + 3 + 2) / 3)


def test_compare_is_paired_on_the_common_targets():
    rows = [_row("ens", "A", 1.0, 0.5), _row("ens", "B", 2.0, 0.6), _row("ens", "C", 9.0, 0.1),
            _row("one", "A", 2.0, 0.4, height=2.0), _row("one", "B", 2.0, 0.6, height=2.0)]
    out = {r["source"]: r for r in S.compare(rows, "ens")}
    one = out["one"]
    assert one["n_targets"] == 2                               # C has no row for `one`
    assert one["log_mse_ratio"] == pytest.approx(math.log(2.0) / 2)
    assert one["d_r"] == pytest.approx(-0.05)
    assert one["log_height_ratio"] == pytest.approx(math.log(2.0))
    assert one["better_mse_targets"] == 0
    assert out["ens"]["log_mse_ratio"] == 0.0 and out["ens"]["n_targets"] == 3
    with pytest.raises(KeyError):
        S.compare(rows, "absent")


def test_noise_floor_and_verdict():
    summary = [{"source": "s0", "log_mse_ratio": 0.10}, {"source": "s1", "log_mse_ratio": 0.20},
               {"source": "s2", "log_mse_ratio": 0.30}, {"source": "x", "log_mse_ratio": 9.0}]
    floor = S.noise_floor(summary, ["s0", "s1", "s2"])
    assert floor == pytest.approx(0.2)                         # 2 x SD 0.1
    assert S.verdict(0.15, floor) == "tie" and S.verdict(-0.15, floor) == "tie"
    assert S.verdict(-0.25, floor) == "better" and S.verdict(0.25, floor) == "worse"
    with pytest.raises(ValueError):
        S.noise_floor(summary, ["s0"])


def test_sources_file(tmp_path):
    p = tmp_path / "sources.tsv"
    p.write_text("source\tmembers\nens\trun/seed0, run/seed1\none\trun/seed0/\n")
    assert S.read_sources(p) == {"ens": ["run/seed0", "run/seed1"], "one": ["run/seed0"]}
    p.write_text("source\tmembers\na\tx/seed0\na\tx/seed1\n")
    with pytest.raises(ValueError):
        S.read_sources(p)


def test_top_anchor_sets_the_contrast_and_keeps_the_order_and_mean():
    rng = np.random.default_rng(0)
    x = rng.gamma(1.0, 2.0, 5000)
    ref = np.sort(rng.gamma(1.0, 5.0, 3000))
    out = S.top_anchor(x, ref)
    assert out.mean() == pytest.approx(x.mean())
    assert S.height(out) - out.mean() == pytest.approx(S.height(ref) - ref.mean())
    assert S.pearson(out, x) == pytest.approx(1.0)
    assert S.top_anchor(3.0 * x, ref) - (3.0 * x).mean() == pytest.approx(out - out.mean())
    flat = np.ones(10)
    assert S.top_anchor(flat, ref) is not None and np.array_equal(S.top_anchor(flat, ref), flat)
