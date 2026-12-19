"""C18 smooth, cap-free fork 6 arm (tools/t434/smooth_cap.py)."""
import inspect
import math

import numpy as np

from tools.t434 import arms as A
from tools.t434 import smooth_cap as S


def test_geometric_mean_of_equal_seeds_is_the_seed():
    rng = np.random.default_rng(0)
    x = rng.gamma(0.5, 2.0, 1000) + 1e-6
    out = S.ensemble([x, x, x], "geometric")
    np.testing.assert_allclose(out, x, rtol=1e-12, atol=0)


def test_geometric_damps_a_one_seed_tower():
    a = np.array([1.0, 1.0, 1.0])
    tower = np.array([1.0, 1000.0, 1.0])
    g = S.ensemble([a, a, tower], "geometric")
    m = S.ensemble([a, a, tower], "arithmetic")
    assert math.isclose(g[1], 10.0) and math.isclose(m[1], 334.0) and g[1] < m[1]


def test_module_exposes_no_fit_function():
    names = [n for n, v in vars(S).items() if callable(v) and not inspect.ismodule(v)
             and getattr(v, "__module__", "") == S.__name__]
    assert names and not [n for n in names if "fit" in n.lower()]


def _grid_row(track, cell, ceiling, k):
    n = 100
    sx, sy = 10.0 * k, 12.0
    return {"track": track, "cell": cell, "assay": "H3K4me3", "assay_class": "narrow_histone",
            "source": "ens", "rendering": "recorded_mixed", "truth": "official", "ceiling": ceiling,
            "n": n, "sx": sx, "sy": sy, "sxx": 5.0 * k * k, "syy": 6.0, "sxy": 4.0 * k,
            "nt": 1, "sx_t": 1.0, "sy_t": 1.0, "sxx_t": 1.0, "syy_t": 1.0, "sxy_t": 1.0}


def test_nocap_rows_use_no_ceiling_and_the_given_rho():
    grid = [_grid_row("C01M01", "C01", math.inf, 1.0), _grid_row("C01M01", "C01", 20.0, 2.0)]
    loco = {"C01": {"cap": {"H3K4me3": 20.0}, "rho": {"sharp_active": 0.5}}}
    from tools.t434 import recipe as R
    rho = R.rho_of(loco["C01"]["rho"], "H3K4me3", "narrow_histone")
    rows = S.nocap_rows(grid, loco)
    assert len(rows) == 1 and rows[0]["ceiling"] == math.inf and rows[0]["slope"] == rho


def test_read_loco_keeps_mixed_control_only(tmp_path):
    p = tmp_path / "fit_loco.tsv"
    p.write_text("cell\tcontrol\tkind\tkey\tvalue\n"
                 "C01\tmixed\tcap\tH3K4me3\tinf\nC01\tmixed\trho\tsharp_active\t0.6\n"
                 "C01\tpredicted\trho\tsharp_active\t0.9\n")
    f = S.read_loco(p)
    assert f == {"C01": {"cap": {"H3K4me3": math.inf}, "rho": {"sharp_active": 0.6}}}


def test_compare_keeps_default_on_identical_rows():
    rows = [{"track": f"C0{i}M01", "cell": f"C0{i}", "r2_raw": 0.1 * i, "gwcorr": 0.5, "mse1obs": 1.0,
             "s": 0.3} for i in range(1, 5)]
    _, v = A.compare(rows, rows, S.FORK, S.ARM, n_boot=200)
    assert v == "keep"
