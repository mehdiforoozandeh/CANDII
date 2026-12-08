"""t406 CS: quantile and flag logic of tools/t406/covshift.py on synthetic data."""
import csv
import io
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from t406 import covshift as CS  # noqa: E402


def test_qpos_mid_rank():
    ref = [1, 2, 3, 4]
    assert CS.qpos_numeric(ref, 0) == 0.0
    assert CS.qpos_numeric(ref, 5) == 1.0
    assert CS.qpos_numeric(ref, 2.5) == 0.5
    assert CS.qpos_numeric(ref, 2) == pytest.approx(1.5 / 4)


def test_numeric_flags():
    ref = list(range(1, 101))            # 1..100; p1 = 1.99, p99 = 99.01
    assert CS.flags_numeric(ref, 50)[1:] == (0, 0)
    assert CS.flags_numeric(ref, 100)[1:] == (0, 1)     # at the max: in range, in the tail
    assert CS.flags_numeric(ref, 1)[1:] == (0, 1)
    assert CS.flags_numeric(ref, 101)[1:] == (1, 1)
    assert CS.flags_numeric(ref, 0)[1:] == (1, 1)
    assert CS.flags_numeric([0, 0, 0, 1], 1)[1] == 0    # a binary flag value seen in training


def test_categorical_flags():
    ref = [1] * 199 + [2]
    assert CS.flags_categorical(ref, 1) == (pytest.approx(0.995), 0, 0)
    assert CS.flags_categorical(ref, 2) == (pytest.approx(0.005), 0, 1)
    assert CS.flags_categorical(ref, 3) == (0.0, 1, 1)


def test_depth_reference_adds_halves():
    train = [{"cls": "x", "has_pseudoreps": "1", "enc": {"log2_depth": 24.0}},
             {"cls": "x", "has_pseudoreps": "", "enc": {"log2_depth": 26.0}},
             {"cls": "y", "has_pseudoreps": "1", "enc": {"log2_depth": 20.0}}]
    assert sorted(CS._ref_values(train, "log2_depth", "x")) == [23.0, 24.0, 26.0]
    assert sorted(CS._ref_values(train, "log2_depth", None)) == [19.0, 20.0, 23.0, 24.0, 26.0]


def _row(set_, role, target, mid, cls, depth, lab):
    return {"set": set_, "role": role, "target": target, "measurement_id": mid, "assay": cls,
            "cls": cls, "has_pseudoreps": "", "depth_reads": "", "lab": "",
            "enc": {"log2_depth": depth, "lab_id": lab}}


def test_summarize_counts(tmp_path):
    train = [_row("train", "train", "", f"t{i}", "h", 20.0 + i / 10, 1) for i in range(50)]
    ev = [_row("val", "target", "V1", "V1", "h", 22.0, 1),
          _row("val", "input", "V1", "I1", "h", 22.0, 1),
          _row("blind", "target", "B1", "B1", "h", 30.0, 1),       # depth out of range
          _row("blind", "target", "B2", "B2", "h", 22.0, 7)]       # lab never in training
    n = CS._summarize(train, ev, ("log2_depth", "lab_id"), tmp_path)
    assert n == 4
    rows = list(csv.DictReader(open(tmp_path / "covshift_targets.tsv"), delimiter="\t"))
    b1 = next(r for r in rows if r["target"] == "B1")
    assert (b1["log2_depth.oor_class"], b1["log2_depth.qpos_class"]) == ("1", "1.0000")
    assert b1["lab_id.oor_class"] == "0"
    summ = list(csv.DictReader(open(tmp_path / "covshift_summary.tsv"), delimiter="\t"))
    get = {(r["kind"], r["set"], r["role"], r["assay_class"], r["covariate"]): r for r in summ}
    anyb = get["flags", "blind", "target", "all", "any"]
    assert (anyb["n"], anyb["n_oor_class"]) == ("2", "2")
    anyv = get["flags", "val", "target", "all", "any"]
    assert (anyv["n"], anyv["n_oor_class"]) == ("1", "0")
    rng = get["train_range", "train", "", "all", "log2_depth"]
    assert (rng["min"], rng["max"]) == ("20", "24.9")


def test_extract_reads_only_metadata(tmp_path):
    head = ["measurement_id", "cell", "assay", "assay_class", "in_eic", "counts_path"]
    rows = [["m1", "C01", "H3K4me3", "", "train", "/nope"],
            ["m2", "C02", "H3K4me3", "", "val", "/nope"],
            ["m3", "C02", "DNase-seq", "", "train", "/nope"]]
    with open(tmp_path / "measurements.tsv", "w") as fh:
        fh.write("\n".join("\t".join(r) for r in [head] + rows) + "\n")
    ev = {"imputation_targets": [
        {"target": "m2", "inputs": ["m3"], "split": "val", "regime": "leave_one_assay_out"},
        {"target": "m2", "inputs": ["m3"], "split": "val", "regime": "accessibility_only"}]}
    (tmp_path / "ev.json").write_text(json.dumps(ev))
    out = io.StringIO()
    n = CS.extract(str(tmp_path), str(tmp_path / "ev.json"), "val", True, out)
    got = list(csv.DictReader(io.StringIO(out.getvalue()), delimiter="\t"))
    assert n == 4
    assert [(r["set"], r["role"], r["measurement_id"]) for r in got] == [
        ("train", "train", "m1"), ("train", "train", "m3"),
        ("val", "target", "m2"), ("val", "input", "m3")]
