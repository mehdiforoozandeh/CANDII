"""tools/t434/blind_tables_v17.py: new blind tables on the training tables of the final models.

Synthetic tables: one blind cell with two input tracks and one blind target; the training tables
add a value at the front of the `pipeline` vocabulary (the defect of 2026-12-21) and rebuild the
counts of one input row."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.t434 import blind_tables_v17 as BT  # noqa: E402

COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "eic_track", "in_eic"] + \
       [f"c{i}" for i in range(8, 17)] + ["depth_reads", "depth_fragments", "run_type", "read_length",
       "platform", "lab", "pipeline", "pipeline_version", "image_digest", "dedup", "mapq_threshold",
       "antibody", "donor", "control_measurement_id"] + [f"q{i}" for i in range(31, 39)] + \
       ["frag_len", "counts_path", "sha256"]
assert len(COLS) == 41 and COLS[38] == "frag_len"


def row(mid, cell, role, sha, path="h5:/x", pipeline="chip-seq-pipeline2", antibody="", ctl=""):
    r = dict.fromkeys(COLS, "")
    r.update(measurement_id=mid, experiment=mid.split(".")[0], assay="H3K4me3", assay_class="narrow_histone",
             cell=cell, eic_track=cell + "M17", in_eic=role, depth_reads="1000", run_type="single-ended",
             read_length="36", pipeline=pipeline, pipeline_version="v2.2.2", lab="a", platform="p",
             antibody=antibody, donor="d", control_measurement_id=ctl, counts_path=path, sha256=sha)
    return r


def write(d: Path, rows, vocab_pipeline):
    d.mkdir(parents=True)
    with open(d / "measurements.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(d / "ext.tsv", "w") as f:
        f.write("measurement_id\textsize\n" + "".join(f"{r['measurement_id']}\t150\n" for r in rows))
    (d / "covariates.json").write_text(json.dumps({"schema": 1, "vocab": {
        "pipeline": vocab_pipeline, "pipeline_version": ["v2.2.2"], "lab": ["a"], "platform": ["p"],
        "antibody": [], "donor": ["d"]}}))
    (d / "pairs.tsv").write_text("a\tb\n")
    return d


@pytest.fixture
def box(tmp_path):
    old = write(tmp_path / "old", [
        row("E1.pooled.uniform.base", "C05", "train", "s1"), row("E2.pooled.uniform.base", "C05", "val", "s2"),
        row("E3.pooled.uniform.base", "C01", "train", "s3"), row("E9.pooled.uniform.base", "C01", "train", "s9"),
        row("B1.pooled.uniform.base", "C05", "blind", "b1", antibody="ENCAB1", ctl="E1.pooled.uniform.base")],
        ["atac-seq-pipeline", "chip-seq-pipeline2"])
    train = write(tmp_path / "train", [
        row("E1.pooled.uniform.base", "C05", "train", "s1"),
        row("E2.pooled.uniform.base", "C05", "val", "s2_rebuilt", path="h5:/v2/x"),
        row("E3.pooled.uniform.base", "C01", "train", "s3"),
        row("N1.pooled.uniform.base", "C01", "train", "n1", pipeline="DNase-seq pipeline")],
        ["DNase-seq pipeline", "atac-seq-pipeline", "chip-seq-pipeline2"])
    return tmp_path, old, train


def build(box, *extra):
    tmp, old, train = box
    return BT.main(["build", "--old", str(old), "--train", str(train), "--out", str(tmp / "new"), *extra])


def test_build_takes_the_training_side_from_the_new_tables_and_keeps_blind_rows(box):
    tmp, old, train = box
    assert build(box) == 0
    new = {r["measurement_id"]: r for r in BT.read_tsv(tmp / "new/measurements.tsv")}
    assert set(new) == {"E1.pooled.uniform.base", "E2.pooled.uniform.base", "E3.pooled.uniform.base",
                        "N1.pooled.uniform.base", "B1.pooled.uniform.base"}        # E9 left, N1 came
    assert new["E2.pooled.uniform.base"]["sha256"] == "s2_rebuilt"
    oldb = {r["measurement_id"]: r for r in BT.read_tsv(old / "measurements.tsv")}
    assert new["B1.pooled.uniform.base"] == oldb["B1.pooled.uniform.base"]
    assert json.loads((tmp / "new/covariates.json").read_text()) == json.loads((train / "covariates.json").read_text())
    need = {r["measurement_id"]: r["changed"] for r in BT.read_tsv(tmp / "new/needed_counts.tsv")}
    assert need == {"E1.pooled.uniform.base": "0", "E2.pooled.uniform.base": "1"}
    assert (tmp / "new/pairs.tsv").read_text() == "a\tb\n"


def test_build_never_writes_into_an_existing_folder_and_a_dry_run_writes_nothing(box):
    tmp, old, train = box
    assert build(box, "--dry-run") == 0 and not (tmp / "new").exists()
    assert build(box) == 0
    with pytest.raises(SystemExit, match="written once"):
        build(box)
    with pytest.raises(SystemExit):
        BT.main(["build", "--old", str(old), "--train", str(train), "--out", str(old)])
    assert len(BT.read_tsv(old / "measurements.tsv")) == 5                  # the old tables are intact


def test_check_counts_the_changed_inputs_and_fails_on_another_expectation(box):
    tmp, old, train = box
    build(box)
    args = ["check", "--old", str(old), "--new", str(tmp / "new"), "--train", str(train), "--expect-inputs", "2"]
    assert BT.main(args + ["--expect-changed", "1"]) == 0
    assert BT.main(args + ["--expect-changed", "0"]) == 1


def test_check_fails_when_an_input_covariate_changed(box):
    tmp, old, train = box
    build(box)
    rows = BT.read_tsv(tmp / "new/measurements.tsv")
    for r in rows:
        if r["measurement_id"].startswith("E1"):
            r["read_length"] = "50"
    BT.write_tsv(tmp / "new/measurements.tsv", rows, COLS)
    assert BT.main(["check", "--old", str(old), "--new", str(tmp / "new")]) == 1


def test_build_refuses_a_missing_control(box):
    tmp, old, train = box
    rows = [r for r in BT.read_tsv(train / "measurements.tsv") if not r["measurement_id"].startswith("E1")]
    BT.write_tsv(train / "measurements.tsv", rows, COLS)
    with pytest.raises(SystemExit, match="control ids"):
        build(box)


def test_evalset_moves_to_the_new_tables_in_a_new_folder_only(box):
    tmp, old, train = box
    build(box)
    base = tmp / "eval_old/evalset_blind.json"
    base.parent.mkdir()
    ev = {"tables": str(old), "tables_dir": str(old), "tables_sha256": BT.tables_sha256(old),
          "targets": [{"target": "B1.pooled.uniform.base", "split": "blind",
                       "inputs": ["E1.pooled.uniform.base", "E2.pooled.uniform.base"]},
                      {"target": "E3.pooled.uniform.base", "split": "val", "inputs": []}]}
    base.write_text(json.dumps(ev))
    with pytest.raises(SystemExit, match="new folder"):
        BT.main(["evalset", "--base", str(base), "--old", str(old), "--tables", str(tmp / "new"),
                 "--out", str(base.parent / "other.json")])
    out = tmp / "eval_new/evalset_blind.json"
    assert BT.main(["evalset", "--base", str(base), "--old", str(old), "--tables", str(tmp / "new"), "--out", str(out)]) == 0
    got = json.loads(out.read_text())
    assert got["targets"] == ev["targets"] and got["tables_sha256"] == BT.tables_sha256(tmp / "new")
    assert json.loads(base.read_text()) == ev                               # the old eval set is intact
    assert (tmp / "eval_new/retarget_diff.tsv").read_text().count("\n") == 1   # header only
    ev["targets"][0]["inputs"].append("E9.pooled.uniform.base")              # a row the new tables dropped
    base.write_text(json.dumps(ev))
    with pytest.raises(SystemExit, match="missing"):
        BT.main(["evalset", "--base", str(base), "--old", str(old), "--tables", str(tmp / "new"),
                 "--out", str(tmp / "eval_new2/evalset_blind.json")])


def _ev(tmp, old):
    base = tmp / "eval_old/evalset_blind.json"
    base.parent.mkdir()
    base.write_text(json.dumps({"tables": str(old), "tables_sha256": BT.tables_sha256(old), "targets": [
        {"target": "B1.pooled.uniform.base", "split": "blind", "inputs": ["E1.pooled.uniform.base"]},
        {"target": "E3.pooled.uniform.base", "split": "val", "inputs": []}]}))
    return base


def _change(train, mid):
    rows = BT.read_tsv(train / "measurements.tsv")
    for r in rows:
        if r["measurement_id"] == mid:
            r["read_length"] = "50"
    BT.write_tsv(train / "measurements.tsv", rows, COLS)


def test_evalset_lists_a_changed_row_of_a_validation_entry_and_refuses_one_of_a_blind_entry(box):
    tmp, old, train = box
    _change(train, "E3.pooled.uniform.base")                      # named by the validation entry only
    build(box)
    base, out = _ev(tmp, old), tmp / "eval_new/evalset_blind.json"
    args = ["evalset", "--base", str(base), "--old", str(old), "--tables", str(tmp / "new")]
    assert BT.main(args + ["--out", str(out)]) == 0
    assert "E3.pooled.uniform.base\t20\t36\t50" in (tmp / "eval_new/retarget_diff.tsv").read_text()


def test_evalset_refuses_a_changed_input_of_a_blind_entry(box):
    tmp, old, train = box
    _change(train, "E1.pooled.uniform.base")
    build(box)
    with pytest.raises(SystemExit, match="blind entries name differ"):
        BT.main(["evalset", "--base", str(_ev(tmp, old)), "--old", str(old), "--tables", str(tmp / "new"),
                 "--out", str(tmp / "eval_new/evalset_blind.json")])
