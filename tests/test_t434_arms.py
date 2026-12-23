"""t434 C15: validation arms (plan interface I7)."""
import math

import numpy as np
import pytest

from tools.t434 import arms as A
from tools.t434 import proxy as PX
from tools.t434 import recipe as R


def _pt(vals, cells, gw=None):
    gw = gw or [0.5] * len(vals)
    return [{"track": f"T{i:02d}", "cell": c, "r2_raw": v, "gwcorr": g, "mse1obs": 1.0, "s": 0.8}
            for i, (v, c, g) in enumerate(zip(vals, cells, gw))]


def test_bootstrap_resamples_cell_types():
    # cell A: 10 targets at 1; cell B: 1 target at 0. Resampling cell types (2 picks) can only give
    # the means 1 (A, A), 0 (B, B) or 10/11 (A, B); resampling targets would give many others.
    cells = ["A"] * 10 + ["B"]
    vals = [1.0] * 10 + [0.0]
    d = A.boot_draws(cells, vals, None, A.mean, n_boot=2000, seed=1)
    got = set(np.round(d, 12))
    assert got <= {1.0, 0.0, round(10 / 11, 12)}
    assert len(got) == 3


def test_compare_identical_keeps_default():
    rng = np.random.default_rng(0)
    cells = [f"C{i % 7}" for i in range(20)]
    pt = _pt(list(rng.normal(0.3, 0.2, 20)), cells, list(rng.uniform(0.3, 0.8, 20)))
    rows, verdict = A.compare(pt, [dict(r) for r in pt], "5", "no_shrink", n_boot=500)
    assert verdict == "keep"
    assert A.decision_text(verdict) == "keep default"
    assert all(float(r["delta_vs_default"]) == 0.0 for r in rows)
    assert {r["verdict"] for r in rows} == {"keep"}
    assert tuple(rows[0]) == A.ARM_COLS == R.ARM_COLS


def test_compare_replace_needs_interval_and_gwcorr():
    cells = [f"C{i % 6}" for i in range(18)]
    base = _pt([0.2] * 18, cells, [0.6] * 18)
    better = _pt([0.4] * 18, cells, [0.6] * 18)
    _, v = A.compare(base, better, "6", "x", n_boot=300)
    assert v == "replace"
    lower_gw = _pt([0.4] * 18, cells, [0.55] * 18)
    _, v = A.compare(base, lower_gw, "6", "x", n_boot=300)
    assert v == "keep"


def test_compare_cli_writes_arm_tsv(tmp_path):
    cells = [f"C{i % 4}" for i in range(8)]
    pt = _pt([0.1 * i for i in range(8)], cells)
    d, a = tmp_path / "d.tsv", tmp_path / "a.tsv"
    cols = ("track", "cell", "r2_raw", "gwcorr", "mse1obs", "s")
    A.write_tsv(d, cols, pt)
    A.write_tsv(a, cols, pt)
    out = tmp_path / "fork7" / "ARM.tsv"
    assert A.main(["compare", "--default", str(d), "--arm", str(a), "--out", str(out),
                   "--n-boot", "200"]) == 0
    rows = A.read_tsv(out)
    assert tuple(rows[0]) == R.ARM_COLS
    assert {r["fork"] for r in rows} == {"7"} and {r["verdict"] for r in rows} == {"keep"}


def test_se_view_prefers_pooled_se_row():
    rows = [{"measurement_id": "E1.br1.uniform.base", "unit": "br1", "in_eic": "val",
             "run_type": "paired-ended", "dedup": "1"},
            {"measurement_id": "E1.pooled.uniform.se", "unit": "pooled", "in_eic": "val"},
            {"measurement_id": "E2.pooled.uniform.base", "unit": "pooled", "in_eic": "val",
             "run_type": "single-ended", "dedup": "1"},
            {"measurement_id": "E3.pooled.uniform.base", "unit": "pooled", "in_eic": "val",
             "run_type": "mixed", "dedup": "1"}]
    assert A.se_view(rows, rows[0])["measurement_id"] == "E1.pooled.uniform.se"
    assert A.se_view(rows, rows[2]) is rows[2]
    assert A.se_view(rows, rows[3]) is None


def _grid(seed=0):
    """Synthetic grid: 6 targets in 3 cell types (ChIP-seq and DNase-seq), every rendering and
    ceiling, ensemble and 2 seeds."""
    rng = np.random.default_rng(seed)
    tg = [("C01M01", "C01", "H3K4me3", "narrow_histone"), ("C02M01", "C02", "H3K4me3", "narrow_histone"),
          ("C03M01", "C03", "H3K4me3", "narrow_histone"), ("C01M02", "C01", "DNase-seq", "accessibility_dnase"),
          ("C02M02", "C02", "DNase-seq", "accessibility_dnase"), ("C03M20", "C03", "H3K4me1", "broad_histone")]
    rows = []
    for tr, cell, assay, cls in tg:
        y = rng.gamma(1.0, 1.0, 4000)
        chip = cls != "accessibility_dnase"
        for src in ("ens", "seed0", "seed1"):
            fams = [A.family(chip, "mixed")] + ([A.family(chip, "predicted")] if chip else [])
            if src == "ens":
                fams += ["corrected_raw", "corrected_qn"]
            for fam in fams:
                for cap in R.CEILS:
                    noise = 1.0 + (5.0 / cap if math.isfinite(cap) else 0.0)
                    x = 1.5 * y + rng.normal(0, noise, y.size)
                    acc = PX.new_sums()
                    PX.add_sums(acc, x, y, y >= PX.top1_threshold(y))
                    rows.append({"track": tr, "cell": cell, "assay": assay, "assay_class": cls,
                                 "source": src, "rendering": fam,
                                 "truth": "normalized" if fam.startswith("corrected") else "official",
                                 "ceiling": cap, **acc, **PX.measures(acc), "seconds": 0.0})
    return rows


def test_collect_end_to_end(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "look_line", lambda: "Blind looks so far: 0")
    A.write_tsv(tmp_path / "grid" / "g.tsv", A.GRID_COLS, _grid())
    root = tmp_path / "arms"
    assert A.main(["collect", "--grid", str(tmp_path / "grid"), "--root", str(root),
                   "--n-boot", "200"]) == 0
    for f in ("4", "5", "6", "7"):
        rows = A.read_tsv(root / f"fork{f}" / "ARM.tsv")
        assert tuple(rows[0]) == R.ARM_COLS and {r["fork"] for r in rows} == {f}
        assert {r["verdict"] for r in rows} <= set(A.VERDICTS)
        md = (root / f"fork{f}" / f"FORK{f}.md").read_text()
        assert md.rstrip().splitlines()[-1] == "Blind looks so far: 0"
    assert "validation libraries only" in (root / "fork6" / "FORK6.md").read_text()
    caps = A.read_tsv(root / "default" / "fit_cap.tsv")
    assert {r["assay"] for r in caps} == {"H3K4me3", "DNase-seq", "H3K4me1"}
    # fewer than 2 validation libraries: no ceiling
    assert {r["assay"]: r["ceiling"] for r in caps}["H3K4me1"] == "inf"


def test_loco_fit_never_reads_the_target_cell():
    g = _grid()
    _, loco = A.arm_tables(g, "ens")
    for cell, f in loco["mixed"].items():
        assert cell not in {t[:3] for t in f["tracks"]}


def test_entry_shrink_matches_moments():
    g = _grid()
    idx = {(r["track"], r["source"], r["rendering"], r["ceiling"]): r for r in g}
    e1 = A.entry(idx, "C01M01", "ens", "recorded_mixed", math.inf, 1.0)
    e5 = A.entry(idx, "C01M01", "ens", "recorded_mixed", math.inf, 0.5)
    assert e5["gwcorr"] == pytest.approx(e1["gwcorr"])
    r, s = e1["gwcorr"], e1["s"]
    offset = 2 * r * s - s * s - e1["r2_raw"]
    assert e5["r2_raw"] == pytest.approx(2 * 0.5 * r * s - 0.25 * s * s - offset, abs=1e-9)
    assert e5["s"] == pytest.approx(0.5 * s)


def test_gwcorr_not_lower_tolerates_float_noise():
    assert A.decide(0.01, 0.6322 - 1e-16, 0.6322) == "replace"
    assert A.decide(0.01, 0.6322 - 2.2e-16, 0.6322) == "replace"
    assert A.decide(0.01, 0.6322 - 1e-6, 0.6322) == "keep"
    assert A.decide(0.0, 0.7, 0.6) == "keep"


def test_measures_match_the_scorer_after_cap_and_shrink():
    """Sums -> measures(sums, rho) equal the scorer's numbers on the shrunk capped track:
    pefold_score.frozen_measures (mse, mse1obs) and tools/t406/recipe.moments (r, s, raw R^2)."""
    from tools.t406 import pefold_score as PS
    from tools.t406 import recipe as T6
    rng = np.random.default_rng(3)
    y = rng.gamma(0.4, 3.0, 50_000)                          # heavy-tailed truth, -log10 p shaped
    core = 1.7 * y + rng.gamma(0.5, 2.0, y.size)
    x = np.minimum(core, np.quantile(core, 0.995))           # capped prediction
    rho = 0.62
    acc = PX.new_sums()
    PX.add_sums(acc, x, y, y >= PX.top1_threshold(y))
    got = PX.measures(acc, rho)
    xs = R.shrink(x, float(x.mean()), rho)
    fm = PS.frozen_measures(xs, y)
    mo = T6.moments(xs, y)
    assert got["mse"] == pytest.approx(fm["mse"], rel=1e-9)
    assert got["mse1obs"] == pytest.approx(fm["mse1obs"], rel=1e-9)
    assert got["r"] == pytest.approx(mo["r"], rel=1e-9)
    assert got["s"] == pytest.approx(mo["s"], rel=1e-9)
    assert got["r2_raw"] == pytest.approx(mo["r2_raw"], rel=1e-9)
