"""tools/t434/proxy.py (t434 C6): the pure pieces, checked on the laptop without the frozen scorer."""
from __future__ import annotations

import math

import numpy as np
import pytest

from tools.t434 import proxy as PX
from tools.t406 import recipe as RC

META = ("log2_depth", "run_type_pe", "read_length", "dedup_on", "mapq_threshold", "pipeline_id",
        "pipeline_version_id", "lab_id", "platform_id", "antibody_id", "donor_id")


def test_request_meta_takes_only_the_four_processing_columns_from_the_target():
    typical = [25.6, 0, 36, 1, 30, 1, 2, 3, 4, 5, 6]
    own = [24.0, 1, 100, 0, 10, 9, 9, 9, 9, 9, 9]
    got = PX.request_meta(typical, own, META)
    assert got[:4] == [24.0, 1.0, 100.0, 0.0]
    assert got[4:] == [float(v) for v in typical[4:]]


def test_mixed_control_rescales_the_predicted_control_to_50M_and_extension_150():
    pred = np.array([2.0, 4.0, 6.0])
    avg = np.array([1.0, 1.0, 1.0, 9.0])
    got = PX.mixed_control(pred, avg, pred_depth=25_000_000, pred_ext=300.0)
    # pred x (50M / 25M) x (150 / 300) = pred; the result is cut to the shorter track
    np.testing.assert_allclose(got, 0.5 * (pred + avg[:3]))


def _direct(x, y, slope=1.0):
    m = x.mean()
    xp = m + slope * (x - m)
    d = y - xp
    thr = PX.top1_threshold(y)
    top = y >= thr
    return {"r": np.corrcoef(xp, y)[0, 1], "s": xp.std() / y.std(), "mse": np.mean(d * d),
            "r2_raw": 1 - np.mean(d * d) / y.var(), "mse1obs": np.mean(d[top] ** 2)}


@pytest.mark.parametrize("slope", [1.0, 0.6, 0.25])
def test_measures_from_sums_equal_direct_numpy_for_any_shrink_slope(slope):
    rng = np.random.default_rng(1)
    y = rng.gamma(0.5, 2.0, 20_000)
    x = 0.7 * y + rng.gamma(0.8, 1.5, y.size)
    thr = PX.top1_threshold(y)
    acc = PX.new_sums()
    for lo, hi in ((0, 7000), (7000, 20_000)):          # two "chromosomes", one global threshold
        PX.add_sums(acc, x[lo:hi], y[lo:hi], y[lo:hi] >= thr)
    got = PX.measures(acc, slope)
    want = _direct(x, y, slope)
    for k in want:
        assert got[k] == pytest.approx(want[k], rel=1e-9, abs=1e-12), k


def test_top1_threshold_selects_one_percent():
    y = np.arange(1000, dtype=float)
    assert int((y >= PX.top1_threshold(y)).sum()) == 10


def _grid(cells_assays, r_of):
    """Grid rows: one requested row per ceiling with sums that give a chosen r, plus an Average."""
    rows = []
    rng = np.random.default_rng(0)
    for track, cell, assay, cls in cells_assays:
        y = rng.gamma(0.5, 2.0, 5000)
        noise = rng.normal(0, 1, y.size)
        for c in RC.CEILS:
            r = r_of(track, c)
            x = r * (y - y.mean()) / y.std() + math.sqrt(max(1 - r * r, 0)) * noise
            acc = PX.new_sums()
            PX.add_sums(acc, x, y, y >= PX.top1_threshold(y))
            rows.append({"track": track, "cell": cell, "assay": assay, "assay_class": cls,
                         "rendering": "requested", "ceiling": PX._g(c), **acc,
                         **PX.measures(acc)})
        acc = PX.new_sums()
        PX.add_sums(acc, 0.3 * y, y, y >= PX.top1_threshold(y))
        rows.append({"track": track, "cell": cell, "assay": assay, "assay_class": cls,
                     "rendering": "average", "ceiling": "", **acc, **PX.measures(acc)})
    # grid rows travel through a TSV: every value is a string
    return [{k: PX._g(v) if not isinstance(v, str) else v for k, v in r.items()} for r in rows]


def test_loco_fit_never_uses_the_target_cell():
    t = [("C01M01", "C01", "H3K27me3", "broad_histone"), ("C02M01", "C02", "H3K27me3", "broad_histone"),
         ("C03M01", "C03", "H3K27me3", "broad_histone")]

    def r_of(track, c):                 # C01 alone peaks at ceiling 5; the others never cap
        if track == "C01M01":
            return 0.9 if c == 5.0 else 0.1
        return 0.2 + 0.05 * math.log2(c) if math.isfinite(c) else 0.9
    grid = _grid(t, r_of)
    ce, rho = PX.loco_fits(grid, "C01")
    assert ce["H3K27me3"]["n"] == 2
    assert math.isinf(ce["H3K27me3"]["ceiling"])
    ce2, _ = PX.loco_fits(grid, "C02")
    assert ce2["H3K27me3"]["n"] == 2 and ce2["H3K27me3"]["ceiling"] == 5.0   # C01 is in the fit
    assert rho["repressive"]["n"] == 2


def test_three_entries_and_average_per_target_and_requested_is_uncapped_unshrunk():
    t = [(f"C0{i}M01", f"C0{i}", "H3K4me3", "narrow_histone") for i in range(1, 5)]
    grid = _grid(t, lambda track, c: 0.6)
    pt = PX.target_entries(grid)
    assert len(pt) == 4 * 4
    for track in {r["track"] for r in pt}:
        rows = {r["entry"]: r for r in pt if r["track"] == track}
        assert set(rows) == {"requested", "ceiling", "ceiling_rho", "average"}
        assert math.isinf(rows["requested"]["ceiling"])
        # the shrink leaves gwcorr unchanged and scales s by rho
        assert rows["ceiling_rho"]["gwcorr"] == pytest.approx(rows["ceiling"]["gwcorr"], abs=1e-9)
        assert rows["ceiling_rho"]["s"] == pytest.approx(rows["ceiling"]["s"] * rows["ceiling_rho"]["rho"],
                                                         rel=1e-9)


def test_summary_floors_negative_r2_and_reports_against_the_average():
    pt = []
    for i, (r2, a2) in enumerate(((-0.5, 0.1), (0.4, 0.2), (0.2, -0.3))):
        base = {"track": f"C0{i}M01", "cell": f"C0{i}", "assay": "H3K4me3", "assay_class": "x",
                "group": "g", "gwcorr": 0.5, "mse1obs": 1.0, "s": 1.0, "n": 10}
        for e in PX.ENTRIES:
            pt.append({**base, "entry": e, "r2_raw": r2})
        pt.append({**base, "entry": "average", "r2_raw": a2, "gwcorr": 0.4})
    s = {r["entry"]: r for r in PX.summary(pt, n_boot=200)}
    assert s["requested"]["floored_mean_raw_r2"] == pytest.approx((0 + 0.4 + 0.2) / 3)
    assert s["average"]["floored_mean_raw_r2"] == pytest.approx((0.1 + 0.2 + 0) / 3)
    assert s["requested"]["fmr2_delta_vs_average"] == pytest.approx(0.2 - 0.1)
    assert s["requested"]["gwcorr_median_delta_vs_average"] == pytest.approx(0.1)
    assert s["requested"]["raw_r2_mean"] == pytest.approx(0.1 / 3)
    assert s["requested"]["fmr2_delta_lo"] <= s["requested"]["fmr2_delta_hi"]


def test_boot_by_cell_resamples_cell_types_with_all_their_targets():
    cells = ["A", "A", "B"]
    a = [1.0, 1.0, 0.0]
    b = [0.0, 0.0, 0.0]
    lo, hi = PX.boot_by_cell(cells, a, b, lambda v: sum(v) / len(v), n_boot=500)
    # possible resample means: all-A 1, all-B 0, one of each 2/3 (A carries two targets)
    assert lo >= 0.0 and hi <= 1.0


def test_target_rows_are_sorted_val_leave_one_assay_out_with_own_processing():
    rows = [
        {"measurement_id": "m2", "eic_track": "C02M22", "cell": "C02", "assay": "H3K4me3",
         "assay_class": "narrow_histone", "in_eic": "val", "depth_reads": "2e7", "read_length": "36",
         "run_type": "single-ended", "dedup": "1", "control_measurement_id": "c2"},
        {"measurement_id": "m1", "eic_track": "C01M02", "cell": "C01", "assay": "DNase-seq",
         "assay_class": "accessibility_dnase", "in_eic": "val", "depth_reads": "4e7",
         "read_length": "36", "run_type": "single-ended", "dedup": "1"},
        {"measurement_id": "t1", "eic_track": "C05M22", "cell": "C05", "assay": "H3K4me3",
         "assay_class": "narrow_histone", "in_eic": "train", "depth_reads": "3e7", "read_length": "50",
         "control_measurement_id": "c5"},
        {"measurement_id": "t2", "eic_track": "C06M02", "cell": "C06", "assay": "DNase-seq",
         "assay_class": "accessibility_dnase", "in_eic": "train", "depth_reads": "3e7",
         "read_length": "50"},
    ]
    ext = {"m2": {"extsize": "190"}, "t1": {"extsize": "200"}, "c5": {"extsize": "120"}}
    ev = {"imputation_targets": [
        {"target": "m2", "split": "val", "regime": "leave_one_assay_out", "inputs": []},
        {"target": "m1", "split": "val", "regime": "leave_one_assay_out", "inputs": []},
        {"target": "m1", "split": "val", "regime": "accessibility_only", "inputs": []}]}
    got = PX.target_rows(rows, ext, ev)
    assert [t["track"] for t in got] == ["C01M02", "C02M22"]
    assert got[0]["route"] == "dnase" and got[0]["extsize"] == 150.0
    assert got[1]["route"] == "chip" and got[1]["extsize"] == 190.0
    assert got[1]["depth_reads"] == 2e7 and got[1]["class_control_extsize"] == 120.0


def test_score_target_writes_a_row_per_ceiling_plus_the_average():
    rng = np.random.default_rng(3)
    chroms = ("chr1", "chr21")
    mu = {c: rng.gamma(0.5, 2.0, n) for c, n in zip(chroms, (400, 200))}
    truth = {c: mu[c][:-1] * 2 for c in chroms}          # truth one bin shorter, as the scorer allows

    def convert(m, ctl, chrom):
        return np.log1p(m)

    def sb(raw, tr, cs):
        xs, ys = [], []
        for c in cs:
            L = min(raw[c].size, tr[c].size)
            xs.append(np.asarray(raw[c][:L], float))
            ys.append(np.asarray(tr[c][:L], float))
        return np.concatenate(xs), np.concatenate(ys)
    pavg = {c: truth[c] * 0.5 for c in chroms}
    t = {"track": "C01M22", "cell": "C01", "assay": "H3K4me3", "assay_class": "narrow_histone"}
    rows = PX.score_target(t, mu, None, truth, {}, convert, sb, pavg, chroms, ceilings=(2.0, math.inf))
    assert [r["rendering"] for r in rows] == ["requested", "requested", "average"]
    x = np.concatenate([np.log1p(mu[c][:-1] + PX.EPS) for c in chroms])
    y = np.concatenate([truth[c] for c in chroms])
    assert rows[1]["r"] == pytest.approx(np.corrcoef(x, y)[0, 1], rel=1e-9)
    assert rows[0]["bins_capped_per_million"] > 0
    assert rows[2]["r"] == pytest.approx(1.0)
