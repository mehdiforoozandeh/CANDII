"""t406 D2: track anatomy (tools/t406/anatomy.py). A synthetic truth, a smoothed copy, a
height-compressed copy and a shifted copy; each measure flags its own defect and not the other two."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.t406 import anatomy as A  # noqa: E402
from tools.t406 import common as C  # noqa: E402

N = 200_000


def _truth(seed=0):
    rng = np.random.default_rng(seed)
    t = rng.gamma(1.0, 0.3, N)
    pos = rng.choice(np.arange(100, N - 100), 400, replace=False)
    x = np.arange(-30, 31)
    bump = np.exp(-0.5 * (x / 4) ** 2)
    for p, h in zip(pos, rng.lognormal(2.0, 0.5, 400)):
        t[p - 30:p + 31] += h * bump
    return t


def _chunks(a):
    return [a[:120_000], a[120_000:]]


def _defects(t):
    sm = np.convolve(t, np.ones(25) / 25, "same")
    sm *= np.percentile(t, 99.9) / np.percentile(sm, 99.9)       # smoothed at equal peak height
    hc = np.where(t > 1.5, 1.5 + 0.25 * (t - 1.5), t)             # monotone height compression
    sh = np.roll(t, 60)                                           # peaks moved by 60 bins
    return {"smooth": sm, "height": hc, "shift": sh}


@pytest.fixture(scope="module")
def rows():
    t = _truth()
    return {k: A.anatomy({"pred": _chunks(y)}, _chunks(t), oracle=True)
            for k, y in {"truth": t, **_defects(t)}.items()}


def _flags(r):
    return {"smooth": r["pred_acf_halfwidth"] / r["truth_acf_halfwidth"] >= 1.5,
            "height": r["pred_q999"] / r["truth_q999"] < 0.7,
            "shift": r["pred_top1_recall"] < 0.3}


def test_identity(rows):
    r = rows["truth"]
    for m in ("top1_ratio", "top01_ratio", "r_in_peaks", "top1_recall", "r", "r_winsor999",
              "r_after_monotone_oracle"):
        assert r[f"pred_{m}"] == pytest.approx(1.0, abs=1e-12)
    assert r["pred_acf_halfwidth"] == r["truth_acf_halfwidth"]
    assert not any(_flags(r).values())


@pytest.mark.parametrize("defect", ["smooth", "height", "shift"])
def test_each_measure_flags_only_its_defect(rows, defect):
    f = _flags(rows[defect])
    assert f[defect], (defect, f)
    assert [k for k, v in f.items() if v] == [defect], (defect, f)


def test_height_vs_shift_detail(rows):
    h, s = rows["height"], rows["shift"]
    assert h["pred_top1_ratio"] < 0.5 and h["pred_top1_recall"] == 1.0
    assert h["pred_r_after_monotone_oracle"] == pytest.approx(1.0, abs=1e-9)   # oracle undoes it
    assert s["pred_r_after_monotone_oracle"] < 0.1 and s["pred_r_in_peaks"] < 0.3
    assert s["pred_q999"] == pytest.approx(s["truth_q999"])


def test_acf_halfwidth_known_and_chunk_boundary():
    rng = np.random.default_rng(3)
    white = rng.normal(size=100_000)
    assert A.acf_halfwidth([white]) == 1
    box = np.convolve(white, np.ones(20), "same")      # triangular acf: 0.5 at lag 10
    assert A.acf_halfwidth([box]) in (10, 11)
    assert A.acf_halfwidth([np.ones(10)]) == A.ACF_MAX_LAG + 1   # zero variance: censored
    # products never cross chunks: two constant chunks at different levels have acf 1 within
    # chunks if pooled, but each chunk of length 1 has no pair at lag 1 -> m == 0 -> lag 1
    assert A.acf_halfwidth([np.array([0.0]), np.array([1.0])]) == 1


def test_copy_number_locus_and_winsor():
    rng = np.random.default_rng(4)
    t = rng.gamma(1.0, 1.0, N)
    x = rng.gamma(1.0, 1.0, N)                          # unrelated tracks
    t[1000:1100] += 500.0                               # an amplified locus in both
    x[1000:1100] += 500.0
    r = A.anatomy({"pred": [x]}, [t], oracle=False)
    assert r["pred_cov_share_top100bins"] > 0.95
    assert r["pred_r"] > 0.5 and abs(r["pred_r_winsor999"]) < r["pred_r"]
    assert "pred_r_after_monotone_oracle" not in r


def test_monotone_oracle_ties():
    t = np.arange(10.0)
    x = np.array([0, 0, 1, 1, 2, 2, 3, 3, 4, 4], float)
    # tie blocks get their mean of sorted truth: a linear map of x, so r = pearson(x, t)
    assert A.monotone_oracle(x, t) == pytest.approx(C.pearson(x, t))


def _index(path, board, tracks):
    from tools.t406.build_index import COLUMNS
    with open(path, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for tr, a in tracks:
            v = dict(board=board, track=tr, assay_code=a, assay_class="narrow_histone",
                     n_inputs="1", scored="1", board_gwcorr="0.5")
            fh.write("\t".join(v.get(c, "") for c in COLUMNS) + "\n")


@pytest.mark.parametrize("board", ["validation", "blind"])
def test_aggregate_and_blind_has_no_oracle(tmp_path, monkeypatch, board):
    t = _truth(1)
    defs = _defects(t)
    tracks = [("C01M22", "M22"), ("C02M22", "M22"), ("C03M17", "M17")]
    idx = tmp_path / "tracks.tsv"
    _index(idx, board, tracks)

    def fake_aligned(row, bl=None):
        i = [tr for tr, _ in tracks].index(row["track"])
        return {"pred": _chunks(list(defs.values())[i]), "floor": _chunks(t)}, _chunks(t)

    monkeypatch.setattr(A, "aligned", fake_aligned)
    for i in range(3):
        assert A.main(["track", "--index", str(idx), "--board", board, "--task", str(i),
                       "--out", str(tmp_path)]) == 0
    assert A.main(["aggregate", "--index", str(idx), "--board", board, "--out", str(tmp_path)]) == 0
    tag = A.TAG[board]
    with open(tmp_path / f"anatomy_{tag}.tsv") as fh:
        got = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["track"] for r in got] == [tr for tr, _ in tracks]
    has_oracle = "pred_r_after_monotone_oracle" in got[0]
    assert has_oracle == (board == "validation")
    assert float(got[0]["floor_r"]) == pytest.approx(1.0)
    assert float(got[0]["abs_diff_board"]) == pytest.approx(abs(float(got[0]["pred_r"]) - 0.5))
    with open(tmp_path / f"anatomy_by_assay_{tag}.tsv") as fh:
        agg = list(csv.DictReader(fh, delimiter="\t"))
    groups = {r["assay_code"] for r in agg}
    assert groups == {"M17", "M22", "all"}
    allr = {r["measure"]: r for r in agg if r["assay_code"] == "all"}
    assert int(allr["r"]["n_tracks"]) == 3
    assert float(allr["r"]["boot_hi"]) < 0 and allr["r"]["effect"] == "1"    # pred below floor
    assert (A.ORACLE in allr) == (board == "validation")
    assert not (tmp_path / f"anatomy_{'val' if board == 'blind' else 'blind'}.tsv").exists()
