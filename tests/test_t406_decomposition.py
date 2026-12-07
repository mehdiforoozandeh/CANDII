"""t406 D1: tools/t406/decomposition.py recovers planted defects on synthetic tracks."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.t406 import common as C  # noqa: E402
from tools.t406 import decomposition as D  # noqa: E402

CH = ["chr1", "chr2", "chrX"]
N = {"chr1": 60_000, "chr2": 50_001, "chrX": 40_000}      # raw (ceil) grid bins
BL = {"chr1": np.array([10, 11, 12, 30_000]), "chr2": np.array([5]), "chrX": np.array([], int)}


def smooth(rng, n, w=9):
    z = rng.normal(size=n + w)
    return np.convolve(z, np.ones(w) / w, "valid")[:n]


def world(seed=0, s_count=0.75, s_conv=0.5, s_truth=0.4):
    """obs -> mu (count noise) -> pred (conversion noise); obs -> floor; floor -> truth.
    Linear Gaussian steps, so each r is 1 / sqrt(1 + s^2 / var) and can be checked."""
    rng = np.random.default_rng(seed)
    obs, mu, pred, floor, truth = {}, {}, {}, {}, {}
    for c in CH:
        n = N[c]
        o = rng.normal(size=n)
        obs[c] = o[:n - 1]                                   # counts: floor grid, one bin short
        mu[c] = (o + s_count * rng.normal(size=n))[:n - 1]
        floor[c] = o.astype(np.float32)
        pred[c] = (mu[c].tolist() + [0.0])                    # raw grid again
        pred[c] = (np.array(pred[c]) + s_conv * rng.normal(size=n)).astype(np.float32)
        t = o + s_truth * rng.normal(size=n)
        truth[c] = np.delete(t, BL[c][BL[c] < n]).astype(np.float32)
    return obs, mu, pred, floor, truth


def test_tiles_cover_once_and_boundaries():
    for n in (1024, 1500, 4096, 5000, 10_000):
        t = D.tiles(n)
        cover = np.zeros(n, int)
        for w, lo, hi in t:
            assert w <= lo and hi <= w + 1024
            cover[lo:hi] += 1
        assert (cover == 1).all()
    assert list(D.boundaries(4096)[:3]) == [768, 1280, 1792]


def test_planted_correlations_recovered():
    obs, mu, pred, floor, truth = world()
    m = D.measure(pred, floor, truth, mu, obs, BL, CH)
    d = m["decomposition"]
    assert d["r_mu_obs"] == pytest.approx(1 / np.sqrt(1 + 0.75 ** 2), abs=0.01)
    assert d["r_floor_truth"] == pytest.approx(1 / np.sqrt(1 + 0.4 ** 2), abs=0.01)
    assert d["r_pred_floor"] == pytest.approx(1 / np.sqrt(1 + 0.75 ** 2 + 0.5 ** 2), abs=0.01)
    assert d["share_lost_count"] == pytest.approx(1 - d["r_mu_obs"])
    assert d["share_lost_conversion"] == pytest.approx(d["r_mu_obs"] - d["r_pred_floor"])
    assert d["r_pred_floor"] < d["r_mu_obs"] < 1
    # the shared bins: blacklist deleted, each chromosome cut to the shortest track
    lens = D.common_lengths({"p": pred, "m": mu}, truth, BL, CH)
    assert d["n_bins"] == sum(lens.values())
    # r_pred_truth on the shared bins agrees with common.scorer_bins to far below 0.002
    x, y = C.scorer_bins(pred, truth, bl=BL, chroms=CH)
    assert abs(d["r_pred_truth"] - C.pearson(x, y)) < 1e-3
    assert d["r_uncapped_truth"] is None
    m2 = D.measure(pred, floor, truth, mu, obs, BL, CH, uncapped=floor)
    assert m2["decomposition"]["r_uncapped_truth"] == pytest.approx(d["r_floor_truth"])


def test_two_bin_shift_found_and_floor_is_control():
    obs, mu, pred, floor, truth = world(s_count=0.1, s_conv=0.1)
    rng = np.random.default_rng(3)
    for c in CH:                                    # smooth signal, so neighbours correlate
        o = smooth(rng, N[c])
        floor[c] = o.astype(np.float32)
        truth[c] = np.delete(o + 0.2 * rng.normal(size=N[c]), BL[c][BL[c] < N[c]])
        p = np.zeros(N[c])
        p[2:] = o[:-2]                              # prediction lags the genome by 2 bins
        pred[c] = p.astype(np.float32)
    lag = D.measure(pred, floor, truth, mu, obs, BL, CH)["lag_scan"]
    assert lag["best_lag_pred"] == -2
    assert lag["best_lag_floor"] == 0
    assert lag["gain_at_best_lag"] > 0.05
    assert lag["r_pred_lag_m2"] > lag["r_pred_lag_0"]


def test_zero_filled_chromosome_flagged():
    obs, mu, pred, floor, truth = world()
    pred["chr2"] = np.zeros_like(pred["chr2"])
    pc = D.measure(pred, floor, truth, mu, obs, BL, CH)["per_chrom"]
    by = {r["chrom"]: r for r in pc}
    assert by["chr2"]["pred_all_zero"] == 1 and by["chr1"]["pred_all_zero"] == 0
    assert np.isnan(by["chr2"]["r_pred_truth"])
    assert all(r["n_zero_filled_chroms"] == 1 for r in pc)
    assert by["chr1"]["truth_all_zero"] == 0
    assert by["chrX"]["r_without_chrX"] is not None


def test_boundary_jump_flagged_and_obs_is_control():
    obs, mu, pred, floor, truth = world()
    rng = np.random.default_rng(5)
    for c in CH:
        o = smooth(rng, N[c] - 1)
        obs[c] = o
        mu[c] = o.copy()
    clean = D.measure(pred, floor, truth, mu, obs, BL, CH)["window_edge"]
    assert clean["edge_jump_ratio"] == pytest.approx(1.0, abs=0.1)
    for c in CH:                                    # each window gets its own offset
        t = D.tiles(len(mu[c]))
        for k, (_, lo, hi) in enumerate(t):
            mu[c][lo:hi] += (k % 2) * 3.0
    bad = D.measure(pred, floor, truth, mu, obs, BL, CH)["window_edge"]
    assert bad["edge_jump_ratio"] > 3
    assert bad["edge_jump_ratio_obs"] == pytest.approx(1.0, abs=0.1)
    assert bad["n_boundaries"] == sum(len(D.boundaries(len(mu[c]))) for c in CH)
    assert 0 < bad["n_edge_bins"] < sum(N.values())


def test_collect_writes_tables(tmp_path):
    import json
    obs, mu, pred, floor, truth = world()
    parts = tmp_path / "parts"
    parts.mkdir()
    for i, (t, a) in enumerate([("C01M22", "M22"), ("C02M22", "M22"), ("C03M17", "M17")]):
        m = D.measure(pred, floor, truth, mu, obs, BL, CH)
        m["decomposition"]["abs_diff_board"] = 0.0
        m["meta"] = {"board": "validation", "track": t, "assay_code": a, "assay_class": "x",
                     "n_inputs": i + 1, "n_same_class_inputs": i, "no_same_class_input": int(i == 0)}
        (parts / f"{t}.json").write_text(json.dumps(m))
    missing = D.collect(parts, "validation", tmp_path, ["C01M22", "C02M22", "C03M17", "C04M01"])
    assert missing == ["C04M01"]
    for f in ("decomposition", "decomposition_by_assay", "decomposition_by_inputs", "lag_scan",
              "per_chrom", "window_edge"):
        assert (tmp_path / f"{f}_val.tsv").exists()
    rows = (tmp_path / "decomposition_val.tsv").read_text().splitlines()
    assert rows[0].split("\t")[-1] == "abs_diff_board" and len(rows) == 4
    assert len((tmp_path / "per_chrom_val.tsv").read_text().splitlines()) == 1 + 3 * len(CH)
    ba = (tmp_path / "decomposition_by_assay_val.tsv").read_text().splitlines()
    assert [r.split("\t")[1] for r in ba[1:4]] == ["all", "M17", "M22"]
    bi = (tmp_path / "decomposition_by_inputs_val.tsv").read_text().splitlines()
    assert [r.split("\t")[1] for r in bi[1:]] == ["all", "1", "2-3", "0", "1"]
