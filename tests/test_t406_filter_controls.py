"""t406 CT: control filtering on synthetic tables (amended rule: uncited controls leave with all
their views; cited ones stay, with or without a cell; no citation changes; dependent tables stay
consistent)."""
import json

import pytest

from tools.t406 import filter_controls as F

COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "in_eic",
        "parent_measurement_id", "reads_subset_of", "control_measurement_id", "depth_reads"]


def _row(mid, assay, cls, cell, ctl="", parent=""):
    return {"measurement_id": mid, "experiment": mid.split(".")[0], "assay": assay,
            "assay_class": cls, "cell": cell, "in_eic": "train", "parent_measurement_id": parent,
            "reads_subset_of": "", "control_measurement_id": ctl, "depth_reads": "100"}


def _tables(tmp_path):
    rows = []
    # CITED: cited control with a cell; NOCELL: cited but no cell; UNCITED: a cell, never cited;
    # BOTH: no cell and never cited
    for e, cell in (("CITED", "C01"), ("NOCELL", ""), ("UNCITED", "C02"), ("BOTH", "")):
        rows.append(_row(f"{e}.pooled.uniform.base", "chipseq-control", "control", cell))
        rows.append(_row(f"{e}.pooled.uniform.depth0.50", "chipseq-control", "control", cell,
                         parent=f"{e}.pooled.uniform.base"))
        rows.append(_row(f"{e}.br1.uniform.base", "chipseq-control", "control", cell))
    rows.append(_row("T1.pooled.uniform.base", "H3K4me3", "narrow_histone", "C01",
                     ctl="CITED.pooled.uniform.base"))
    rows.append(_row("T2.pooled.uniform.base", "H3K27ac", "narrow_histone", "C02",
                     ctl="NOCELL.pooled.uniform.base"))
    rows.append(_row("D1.pooled.uniform.base", "DNase-seq", "accessibility_dnase", "C02"))
    d = tmp_path / "base"
    d.mkdir()
    (d / "measurements.tsv").write_text(F.tsv_text(COLS, rows))
    pc = ["pair_id", "a", "b", "split"]
    pairs = [{"pair_id": "p1", "a": "CITED.pooled.uniform.base", "b": "CITED.br1.uniform.base",
              "split": "train"},
             {"pair_id": "p2", "a": "UNCITED.pooled.uniform.base",
              "b": "UNCITED.pooled.uniform.depth0.50", "split": "train"},
             {"pair_id": "p3", "a": "T2.pooled.uniform.base", "b": "BOTH.br1.uniform.base",
              "split": "train"},
             {"pair_id": "p4", "a": "T1.pooled.uniform.base", "b": "T1.pooled.uniform.base",
              "split": "train"}]
    (d / "pairs.tsv").write_text(F.tsv_text(pc, pairs))
    ext = [{"measurement_id": r["measurement_id"], "extsize": "200"} for r in rows]
    (d / "ext.tsv").write_text(F.tsv_text(["measurement_id", "extsize"], ext))
    miss = [{"experiment": "BOTH", "measurement_id": "BOTH.br2.uniform.base"},
            {"experiment": "D1", "measurement_id": "D1.br2.uniform.base"}]
    (d / "missing.tsv").write_text(F.tsv_text(["experiment", "measurement_id"], miss))
    (d / "withheld.tsv").write_text("source_knob\ttarget_knob\nnodedup\tmapq\n")
    (d / "covariates.json").write_text(json.dumps({"vocab": {"lab": ["x"]}}))
    (d / "CHANGES.md").write_text("old\n")
    (d / "build_info.json").write_text("{}\n")
    return d


def test_rule(tmp_path):
    d = _tables(tmp_path)
    rows = F.read_tsv_text((d / "measurements.tsv").read_text())[1]
    assert F.controls_to_drop(rows) == {"BOTH": "cited by no row", "UNCITED": "cited by no row"}


def test_build_consistent(tmp_path):
    d = _tables(tmp_path)
    out = tmp_path / "new"
    info = F.write_tables(d, out)
    cols, rows = F.read_tsv_text((out / "measurements.tsv").read_text())
    ids = {r["measurement_id"] for r in rows}
    assert cols == COLS
    assert ids == {f"{e}.{v}" for e in ("CITED", "NOCELL") for v in
                   ("pooled.uniform.base", "pooled.uniform.depth0.50", "br1.uniform.base")} | {
        "T1.pooled.uniform.base", "T2.pooled.uniform.base", "D1.pooled.uniform.base"}
    by = {r["measurement_id"]: r for r in rows}
    assert by["T1.pooled.uniform.base"]["control_measurement_id"] == "CITED.pooled.uniform.base"
    assert by["T2.pooled.uniform.base"]["control_measurement_id"] == "NOCELL.pooled.uniform.base"
    base_rows = {r["measurement_id"]: r for r in
                 F.read_tsv_text((d / "measurements.tsv").read_text())[1]}
    assert all(r == base_rows[m] for m, r in by.items())          # no kept row changed
    # dependent tables: no line names a dropped id or a dropped experiment
    pairs = F.read_tsv_text((out / "pairs.tsv").read_text())[1]
    assert [p["pair_id"] for p in pairs] == ["p1", "p4"]
    ext = F.read_tsv_text((out / "ext.tsv").read_text())[1]
    assert {r["measurement_id"] for r in ext} == ids
    miss = F.read_tsv_text((out / "missing.tsv").read_text())[1]
    assert [m["experiment"] for m in miss] == ["D1"]
    for f in ("withheld.tsv", "covariates.json"):
        assert (out / f).read_bytes() == (d / f).read_bytes()
    assert info["before"]["control"] == 12 and info["after"]["control"] == 6
    assert info["removed"] == {"measurements.tsv": 6, "pairs.tsv": 2, "ext.tsv": 6,
                               "missing.tsv": 1}
    bi = json.loads((out / "build_info.json").read_text())
    for f, h in bi["files_sha256"].items():
        assert F.sha256_file(out / f) == h
    changes = (out / "CHANGES.md").read_text()
    for e in ("BOTH", "UNCITED"):
        assert f"`{e}`" in changes and f"`{e}.br1.uniform.base`" in changes
    assert "`CITED`" not in changes and "`NOCELL`" not in changes
    assert F.sha256_file(out / "build_info.json") in changes
    # the base is untouched and the version is written once
    assert (d / "CHANGES.md").read_text() == "old\n"
    with pytest.raises(SystemExit):
        F.write_tables(d, out)
    assert F.verify(d, out) == []


def test_verify_catches_edit(tmp_path):
    d = _tables(tmp_path)
    out = tmp_path / "new"
    F.write_tables(d, out)
    (out / "pairs.tsv").write_text("pair_id\ta\tb\tsplit\n")
    assert any("pairs.tsv" in p for p in F.verify(d, out))


def test_link_to_dropped_row_stops(tmp_path):
    d = _tables(tmp_path)
    cols, rows = F.read_tsv_text((d / "measurements.tsv").read_text())
    rows.append(_row("T3.pooled.uniform.base", "H3K4me1", "broad_histone", "C01",
                     ctl="CITED.pooled.uniform.base", parent="UNCITED.pooled.uniform.base"))
    (d / "measurements.tsv").write_text(F.tsv_text(cols, rows))
    with pytest.raises(SystemExit):
        F.write_tables(d, tmp_path / "new")
