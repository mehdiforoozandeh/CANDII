"""t406 S0: the shared loaders and statistics (tools/t406/common.py) and the track index."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.t406 import common as C  # noqa: E402
from tools.t406.build_index import COLUMNS  # noqa: E402

INDEX = ROOT / "cruxvault" / "results" / "t406" / "tracks.tsv"


def test_pearson_matches_corrcoef():
    rng = np.random.default_rng(1)
    x = rng.gamma(0.5, 3.0, 100_000).astype(np.float32)
    y = 0.6 * x + rng.normal(0, 2, x.shape[0]).astype(np.float32)
    ref = np.corrcoef(x.astype(np.float64), y.astype(np.float64))[0, 1]
    assert abs(C.pearson(x, y) - ref) < 1e-12
    x64, y64 = x.astype(np.float64), np.abs(y.astype(np.float64))
    assert abs(C.pearson_log1p(x, np.abs(y)) - np.corrcoef(np.log1p(x64), np.log1p(y64))[0, 1]) < 1e-12
    assert np.isnan(C.pearson(np.ones(5), np.arange(5.0)))


def test_spearman_sub():
    rng = np.random.default_rng(2)
    x = rng.normal(size=20_000)
    y = np.exp(x) + 0.0               # monotone: Spearman 1, Pearson below 1
    assert C.spearman_sub(x, y) == pytest.approx(1.0, abs=1e-12)
    z = np.round(x + rng.normal(size=x.shape[0]), 1)          # ties
    from scipy.stats import spearmanr
    assert C.spearman_sub(x, z) == pytest.approx(spearmanr(x, z)[0], abs=1e-10)
    a = C.spearman_sub(x, z, n=5_000, seed=0)
    assert a == C.spearman_sub(x, z, n=5_000, seed=0)          # deterministic
    assert abs(a - spearmanr(x, z)[0]) < 0.05


def test_paired_bootstrap():
    rng = np.random.default_rng(3)
    d = rng.normal(0.1, 0.05, 45)
    med, lo, hi = C.paired_bootstrap(d)
    assert med == pytest.approx(float(np.median(d)))
    assert lo < med < hi and lo > 0                            # a clear effect excludes 0
    assert (med, lo, hi) == C.paired_bootstrap(d)              # seed 0 is deterministic
    med0, lo0, hi0 = C.paired_bootstrap(rng.normal(0, 0.05, 45))
    assert lo0 <= med0 <= hi0 and hi0 - lo0 < 0.1


def _grid():
    raw = {"chr1": np.arange(10, dtype=np.float32), "chr2": np.arange(100, 106, dtype=np.float32)}
    bl = {"chr1": np.array([2, 3, 50], np.int64)}             # 50 is past the end: ignored
    return raw, bl


def test_scorer_bins_blacklist_and_align():
    raw, bl = _grid()
    truth = {"chr1": np.array([0, 1, 4, 5, 6, 7, 8], np.float32),   # 8 bins after deletion: 1 short
             "chr2": np.arange(100, 106, dtype=np.float32)}
    x, y = C.scorer_bins(raw, truth, bl=bl, chroms=["chr1", "chr2"])
    assert x.dtype == np.float64 and y.dtype == np.float64
    assert x.tolist() == [0, 1, 4, 5, 6, 7, 8] + list(range(100, 106))
    assert np.array_equal(x, y)
    xo, yo = C.scorer_bins(raw, None, bl=bl, chroms=["chr1", "chr2"])
    assert yo is None and xo.shape[0] == 8 + 6
    bad = dict(truth, chr1=np.zeros(5, np.float32))
    with pytest.raises(ValueError):
        C.scorer_bins(raw, bad, bl=bl, chroms=["chr1", "chr2"])
    assert C.flat(raw, ["chr2", "chr1"])[:6].tolist() == list(range(100, 106))


def test_readers_on_synthetic_files(tmp_path):
    h5py = pytest.importorskip("h5py")
    chroms = ["chr1", "chr2"]
    p = tmp_path / "pred.h5"
    with h5py.File(p, "w") as f:
        for c in chroms:
            f.create_dataset(f"mu/{c}", data=np.full(4, 1.5, np.float32))
            f.create_dataset(f"n/{c}", data=np.full(4, 2.0, np.float32))
    o = tmp_path / "obs.h5"
    with h5py.File(o, "w") as f:
        for c in chroms:
            f.create_dataset(c, data=np.arange(4, dtype=np.uint16))
    mu = C.load_counts(p, chroms=chroms)
    assert mu["chr1"].dtype == np.float64 and mu["chr2"].tolist() == [1.5] * 4
    assert C.load_counts(p, "n", chroms=chroms)["chr1"].tolist() == [2.0] * 4
    assert C.load_counts(o, chroms=chroms)["chr2"].tolist() == [0, 1, 2, 3]
    if not C.FROZEN.is_dir():          # laptop: the .npy and cache fallbacks
        arr = np.empty((), dtype=object)
        arr[()] = {c: np.arange(3, dtype=np.float64) for c in C.CHROMS23}
        np.save(tmp_path / "t.npy", arr, allow_pickle=True)
        s = C.load_signal(tmp_path / "t.npy")
        assert list(s) == C.CHROMS23 and s["chrX"].dtype == np.float32
        for c in C.CHROMS23:
            (tmp_path / "cache" / "truth" / "C01M01").mkdir(parents=True, exist_ok=True)
            np.save(tmp_path / "cache" / "truth" / "C01M01" / f"{c}.npy", np.ones(2, np.float32))
        assert C.load_truth(tmp_path / "cache", "C01M01")["chr7"].tolist() == [1, 1]


def test_index_shape_and_columns():
    with open(INDEX) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    assert header == COLUMNS
    allrows = C.read_index(INDEX, scored_only=False)
    assert sum(r["board"] == "blind" for r in allrows) == 51
    assert sum(r["board"] == "validation" for r in allrows) == 45
    unscored = sorted(r["track"] for r in allrows if not r["scored"])
    assert unscored == ["C34M02", "C50M02"]
    assert len(C.read_index(INDEX, board="validation")) == 43
    assert len({(r["board"], r["track"]) for r in allrows}) == 96
    for r in allrows:
        assert r["cluster"] == {"blind": "nibi", "validation": "fir"}[r["board"]]
        assert r["assay_class"] in ("accessibility", "narrow_histone", "broad_histone")
        assert (r["uncapped_raw"] is not None) == (r["board"] == "blind")
        assert r["track"] == r["cell"] + r["assay_code"]
        if r["scored"]:
            assert 0 < r["board_gwcorr"] < 1 and 0 < r["floor_board_gwcorr"] < 1
            assert 0 <= r["n_same_class_inputs"] <= r["n_inputs"]
            assert r["pred_raw"].endswith(f"raw/{r['track']}/{r['track']}.npy")
    c19 = [r for r in allrows if r["track"] == "C19M22"]
    assert len(c19) == 1 and abs(c19[0]["board_gwcorr"] - 0.8328) < 5e-5


def test_index_check_all_present():
    lines = (INDEX.parent / "index_check.txt").read_text().splitlines()[1:]
    assert len(lines) == 20
    for ln in lines:
        cl, col, txt = ln.split("\t")
        e, _, n = txt.split()
        if col.startswith("pred_") and cl == "fir":
            assert (int(e), int(n)) == (43, 45)                # C34M02, C50M02 have no prediction
        else:
            assert e == n, ln
