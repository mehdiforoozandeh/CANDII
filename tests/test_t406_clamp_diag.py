"""t406 B1: the input clamp diagnostic (tools/t406/clamp_diag.py), synthetic data only."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "tools"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

torch = pytest.importorskip("torch")
from tools.t406 import clamp_diag as B  # noqa: E402


def test_clip_mask_is_z_at_or_above_30():
    lam, r, l2d = 1.2, 0.3, 25.0
    s = 2.0 ** (l2d - 24.0)
    m = s * lam
    sd = math.sqrt(m + m * m / r)
    y_at = math.ceil(m + 30.0 * sd)                    # first count with z >= 30
    y = np.array([0, 5, y_at - 1, y_at, y_at + 50], np.int64)
    got = B.clip_mask(y, l2d, lam, r)
    want = (y - m) / sd >= 30.0
    assert got.tolist() == want.tolist() == [False, False, False, True, True]


def test_pearson_stats_reads_and_checks_copies():
    lam = torch.arange(36, dtype=torch.float32) + 1
    r = torch.full((36,), 0.5)
    sd = {"transform.lam": lam, "transform.r": r, "nb.transform.lam": lam.clone(),
          "nb.transform.r": r.clone(), "x.weight": torch.zeros(2)}
    a, b = B.pearson_stats(sd)
    assert a[3] == 4.0 and b[0] == 0.5
    sd["nb.transform.r"] = r * 2
    with pytest.raises(ValueError):
        B.pearson_stats(sd)
    with pytest.raises(KeyError):
        B.pearson_stats({"x.weight": torch.zeros(2)})


def test_log2_depth_matches_encoder():
    assert B.log2_depth({"depth_reads": "16777216"}) == pytest.approx(24.0)
    assert B.log2_depth({"depth_reads": "50000000"}) == pytest.approx(math.log2(5e7), abs=1e-5)


def test_fit_len():
    m = np.array([1, 0, 1], bool)
    assert B.fit_len(m, 4).tolist() == [True, False, True, False]
    assert B.fit_len(m, 2).tolist() == [True, False]
    with pytest.raises(ValueError):
        B.fit_len(m, 6)


def test_target_measures_shares_and_ratios():
    n = 1000
    truth = np.arange(n, dtype=np.float64)              # top 1 % = bins 990..999
    pred = truth.copy()
    pred[990:995] *= 0.5                                # clipped top bins predicted at half height
    a = np.zeros(n, bool)
    a[990:993] = True
    a[:10] = True                                       # clipped background bins
    b = np.zeros(n, bool)
    b[993:995] = True
    row, per = B.target_measures(pred, truth, {"a": a, "b": b})
    assert row["share_clipped_top1"] == pytest.approx(0.5)
    assert row["n_top1_clipped"] == 5 and row["n_top1"] == 10
    assert row["share_clipped_all"] == pytest.approx(15 / n)
    assert row["ratio_top1_clipped"] == pytest.approx(0.5)
    assert row["ratio_top1_unclipped"] == pytest.approx(1.0)
    assert B.delta(row) == pytest.approx(-0.5)
    assert per["a"]["n_top1_clipped"] == 3 and per["b"]["share_clipped_top1"] == pytest.approx(0.2)
    row2, _ = B.target_measures(pred, truth, {})
    assert row2["n_top1_clipped"] == 0 and math.isnan(row2["ratio_top1_clipped"])
    assert math.isnan(B.delta(row2))


def _rec(track, cell, cls, share, rc, ru, n_clip, inputs):
    return {"track": track, "cell": cell, "assay": "H3K4me3", "assay_class": cls, "n_inputs": len(inputs),
            "share_clipped_all": share / 10, "share_clipped_top1": share, "ratio_top1_clipped": rc,
            "ratio_top1_unclipped": ru, "n_top1_clipped": n_clip, "inputs": inputs}


def _inp(assay, n_clip, ratio):
    return {"assay": assay, "n_top1_clipped": n_clip, "share_clipped_top1": 0.2,
            "ratio_top1_clipped": ratio}


def test_summarize_gate_yes_and_groups():
    rows = [_rec(f"C{i:02d}M22", f"C{i % 2:02d}", "narrow_histone", 0.2, 0.3 + 0.01 * i, 0.8, 50,
                 [_inp("H3K27ac", 50, 0.3)]) for i in range(8)]
    rows.append(_rec("C09M02", "C09", "accessibility", 0.0, float("nan"), 0.7, 0, [_inp("DNase-seq", 0, float("nan"))]))
    s = {r["key"]: r for r in B.summarize(rows)}
    assert s["median_share_top1"]["median"] == pytest.approx(0.2)
    assert s["delta_ratio"]["n"] == 8 and s["delta_ratio"]["hi"] < 0
    assert s["G1"]["median"] == "pass" and s["G2"]["median"] == "pass"
    assert s["gate_retrain"]["median"] == "yes"
    assert s["delta_ratio:assay_class:narrow_histone"]["lo"] is not None
    acc = s["delta_ratio:assay_class:accessibility"]
    assert acc["n"] == 0 and acc["lo"] is None
    assert "delta_ratio:input_assay:H3K27ac" in s
    assert "delta_ratio:input_assay:DNase-seq" not in s     # only input assays that clip
    small = s["delta_ratio:cell:C00"]
    assert small["n"] == 4 and small["lo"] is None           # fewer than 5: median and n only


def test_summarize_gate_no_when_share_low():
    rows = [_rec(f"C{i:02d}M22", "C01", "narrow_histone", 0.05, 0.3, 0.8, 5, []) for i in range(8)]
    s = {r["key"]: r for r in B.summarize(rows)}
    assert s["G1"]["median"] == "fail" and s["G2"]["median"] == "pass"
    assert s["gate_retrain"]["median"] == "no"


def test_targets_sorted_by_track():
    rows = {"t1": {"measurement_id": "t1", "eic_track": "C05M22"},
            "t2": {"measurement_id": "t2", "eic_track": "C02M16"},
            "i1": {"measurement_id": "i1"}, "x": {"measurement_id": "x", "eic_track": "C01M01"}}
    ev = {"imputation_targets": [
        {"target": "t1", "inputs": ["i1"], "split": "val", "regime": "leave_one_assay_out"},
        {"target": "t2", "inputs": [], "split": "val", "regime": "leave_one_assay_out"},
        {"target": "x", "inputs": [], "split": "train", "regime": "leave_one_assay_out"}]}
    got = B.targets(ev, rows)
    assert [t["eic_track"] for t, _ in got] == ["C02M16", "C05M22"]
    assert [i["measurement_id"] for i in got[1][1]] == ["i1"]


def test_summarize_command_writes_files(tmp_path):
    rd = tmp_path / "rows"
    rd.mkdir()
    for i in range(6):
        r = _rec(f"C{i:02d}M22", "C01", "narrow_histone", 0.15, 0.4, 0.9, 20, [_inp("H3K4me1", 20, 0.4)])
        (rd / f"{r['track']}.json").write_text(json.dumps(r))
    assert B.main(["summarize", "--rows", str(rd), "--out", str(tmp_path), "--expected", "6"]) == 0
    head = (tmp_path / "clamp_per_target.tsv").read_text().splitlines()[0].split("\t")
    assert tuple(head) == B.PER_TARGET_COLS
    summ = [l.split("\t") for l in (tmp_path / "clamp_summary.tsv").read_text().splitlines()]
    assert {r[0]: r[1] for r in summ}["gate_retrain"] in ("yes", "no")
    md = (tmp_path / "CLAMP.md").read_text()
    assert md.count("## What this tells us") == 1
    tail = md.split("## What this tells us")[1].strip().splitlines()
    assert 1 <= len(tail) <= 5
    assert B.main(["summarize", "--rows", str(rd), "--out", str(tmp_path), "--expected", "43"]) == 1
