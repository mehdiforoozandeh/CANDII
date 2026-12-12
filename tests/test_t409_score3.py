"""t409 three-chromosome scoring: board rules on a subset, and the paired comparison."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from tools.t409 import score3 as S3  # noqa: E402


def test_gwcorr_sub_deletes_blacklist_and_aligns(tmp_path):
    rng = np.random.default_rng(0)
    raw = {"chr1": rng.random(11).astype(np.float32), "chr8": rng.random(6).astype(np.float32)}
    bl = {"chr1": np.array([2, 5])}
    # the truth is blacklist-deleted and one bin longer (the ceil grid)
    truth = {"chr1": np.append(np.delete(raw["chr1"], [2, 5]) * 2 + 1, 0.3),
             "chr8": raw["chr8"] * 3}
    assert S3.gwcorr_sub(raw, truth, ["chr1", "chr8"], bl) == pytest.approx(
        np.corrcoef(np.r_[np.delete(raw["chr1"], [2, 5]), raw["chr8"]],
                    np.r_[np.delete(raw["chr1"], [2, 5]) * 2 + 1, raw["chr8"] * 3])[0, 1])


def test_load_parts_reads_expectation(tmp_path):
    d = tmp_path / "parts" / "C01M01"
    d.mkdir(parents=True)
    np.savez(d / "chr1.npz", expectation=np.ones(3), plug_in=np.zeros(3), lambda_source="x")
    assert S3.load_parts(tmp_path, "C01M01", ["chr1"])["chr1"].tolist() == [1, 1, 1]
    with pytest.raises(SystemExit):
        S3.load_parts(tmp_path, "C01M01", ["chr8"])


def test_compare_rows():
    arm = {"a": 0.6, "b": 0.5, "c": 0.4}
    ctl = {"a": 0.5, "b": 0.5, "c": 0.3}
    rows = S3.compare_rows(arm, ctl, {"a": "H3K4me3", "b": "DNase-seq", "c": "H3K27me3"}, ["c"])
    by = {r["set"]: r for r in rows}
    assert by["all"]["n"] == 3 and by["all"]["median_delta"] == "0.1000"
    assert by["histone"]["n"] == 2 and by["subset"]["n"] == 1
    with pytest.raises(SystemExit):
        S3.compare_rows(arm, {"a": 0.1}, {}, None)
