"""t406 PF1a: the PE fold rules on synthetic tables (plan amendment "PE fold round"), and the
committed fold products when present."""
import csv
import json
from pathlib import Path

import pytest

from tools.t406 import pe_fold as P

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "cruxvault/results/t406/pefold"
COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "eic_track", "in_eic",
        "unit", "layer", "arm_knob", "run_type", "depth_reads"]


def _row(e, a, cls, cell, track, ie="train", unit="pooled", knob="", rt="single-ended",
         layer="uniform", mid=None):
    v = knob or "base"
    return {"measurement_id": mid or f"{e}.{unit}.{layer}.{v}", "experiment": e, "assay": a,
            "assay_class": cls, "cell": cell, "eic_track": track, "in_eic": ie, "unit": unit,
            "layer": layer, "arm_knob": knob, "run_type": rt, "depth_reads": "1000"}


def _tables(tmp, rows):
    d = tmp / "base"
    d.mkdir()
    with open(d / "measurements.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(d / "covariates_fill.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["measurement_id", "experiment", "in_eic", "note"])
        for r in rows:
            w.writerow([r["measurement_id"], r["experiment"], r["in_eic"], "x y"])
    (d / "pairs.tsv").write_text("pair_id\ta\tb\tsplit\np1\tE1.pooled.uniform.base\tq\ttrain\n")
    (d / "covariates.json").write_text('{"v": 1}\n')
    (d / "build_info.json").write_text('{"old": 1}\n')
    return d


def _world():
    rows = [
        # C25: two fold experiments (broad and narrow), inputs H3K27ac, H3K4me1, control
        _row("EF1", "H3K27me3", "broad_histone", "C25", "C25M17", rt="mixed"),
        _row("EF1", "H3K27me3", "broad_histone", "C25", "C25M17", unit="br1", rt="paired-ended"),
        _row("EF1", "H3K27me3", "broad_histone", "C25", "C25M17", knob="se"),
        _row("EF2", "H3K4me3", "narrow_histone", "C25", "C25M22"),
        _row("EK27", "H3K27ac", "narrow_histone", "C25", "C25M01"),
        _row("EK41", "H3K4me1", "broad_histone", "C25", "C25M02"),
        _row("ECT", "chipseq-control", "control", "C25", ""),
        # a validation fold experiment with no pooled base row
        _row("EV", "H3K9ac", "narrow_histone", "C25", "C25M26", ie="val", unit="br1",
             rt="paired-ended"),
        # C38: control only
        _row("EF3", "H3K27ac", "narrow_histone", "C38", "C38M01", rt="paired-ended"),
        _row("ECT38", "chipseq-control", "control", "C38", ""),
        # the k-fold pool
        *[_row(f"P{a}{i}", a, "broad_histone", f"C{40 + i}", f"C{40 + i}M1")
          for a in ("H3K36me3", "H3K9me3") for i in range(6)],
        _row("PN", "H3K36me3", "broad_histone", "C60", "C60M1", layer="native"),
        _row("PX", "H3K36me3", "broad_histone", "C61", "C61M1", knob="depth"),  # not base
    ]
    holdout = [{"experiment": "EF1", "cell": "C25", "assay": "H3K27me3", "role": "train"},
               {"experiment": "EF2", "cell": "C25", "assay": "H3K4me3", "role": "train"},
               {"experiment": "EF3", "cell": "C38", "assay": "H3K27ac", "role": "train"},
               {"experiment": "EV", "cell": "C25", "assay": "H3K9ac",
                "role": "validation(C25M26)"}]
    return rows, holdout


def test_kfold_rule():
    rows, holdout = _world()
    pool = P.pool_experiments(rows)
    assert "PX" not in pool and "PN" in pool and "ECT" not in pool and "EV" not in pool
    k = P.kfold(rows, {h["experiment"] for h in holdout})
    assert not {r["experiment"] for r in k} & {"EF1", "EF2", "EF3"}
    by = {r["experiment"]: r["fold"] for r in k}
    # sorted by (assay, experiment): H3K36me3 PH3K36me30..5 then PN; fold = 1 + index mod 4
    assert [by[f"PH3K36me3{i}"] for i in range(6)] == [1, 2, 3, 4, 1, 2]
    assert by["PN"] == 3
    assert [by[f"PH3K9me3{i}"] for i in range(6)] == [1, 2, 3, 4, 1, 2]


def test_tables_change_only_in_eic(tmp_path):
    rows, holdout = _world()
    base = _tables(tmp_path, rows)
    k = P.kfold(rows, {h["experiment"] for h in holdout})
    for j in (0, 2):
        exps = P.val_experiments(holdout, k, j)
        out = tmp_path / f"pf{j}"
        bi = P.write_tables(base, out, exps, j)
        new = P.read_tsv(out / "measurements.tsv")
        old = P.read_tsv(base / "measurements.tsv")
        assert len(new) == len(old)                                  # no row deleted
        for a, b in zip(old, new):
            want = "val" if a["experiment"] in exps else a["in_eic"]
            assert b == dict(a, in_eic=want)
        cf = P.read_tsv(out / "covariates_fill.tsv")
        assert all(r["in_eic"] == "val" for r in cf if r["experiment"] in exps)
        for f in ("pairs.tsv", "covariates.json"):
            assert (out / f).read_bytes() == (base / f).read_bytes()
        assert bi["lines_changed"]["measurements.tsv"] == sum(
            r["experiment"] in exps and r["in_eic"] == "train" for r in old)
        assert P.verify_tables(base, out, exps, j) == []
        if j == 2:
            assert {r["experiment"] for r in k if r["fold"] == 2} <= exps
    (tmp_path / "pf0" / "pairs.tsv").write_text("tampered\n")
    assert P.verify_tables(base, tmp_path / "pf0", P.val_experiments(holdout, k, 0), 0)


def test_members_rule():
    rows, holdout = _world()
    dense = {"imputation_targets": [{"target": "EV.br1.uniform.base", "inputs": [],
                                     "regime": "leave_one_assay_out", "split": "val"}]}
    m = {r["experiment"]: r for r in P.members(rows, holdout, dense)}
    assert m["EF1"]["kept_assays"] == "H3K27ac,chipseq-control"           # C25 broad
    assert m["EF1"]["kept_inputs"] == "EK27.pooled.uniform.base,ECT.pooled.uniform.base"
    assert (m["EF1"]["n_inputs"], m["EF1"]["n_same"]) == (2, 0)
    assert m["EF2"]["kept_assays"] == "H3K4me1,chipseq-control"           # C25 narrow
    assert m["EF3"]["kept_assays"] == "chipseq-control"                   # C38
    assert m["EV"]["target_measurement_id"] == "EV.br1.uniform.base"
    assert m["EV"]["in_eic_v132"] == "val"
    assert m["EF1"]["has_pe_row_v132"] == 1 and m["EF2"]["has_pe_row_v132"] == 0
    assert m["EF1"]["se_view"] == "EF1.pooled.uniform.se"
    assert m["EF2"]["se_view"] == "EF2.pooled.uniform.base"               # single-ended base
    assert m["EF3"]["se_view"] == ""                                      # paired, no se view
    assert all(r["scored"] == 1 for r in m.values())


def test_members_refuses_wrong_list():
    rows, holdout = _world()
    bad = [dict(holdout[0], assay="H3K4me1")]
    with pytest.raises(SystemExit):
        P.members(rows, bad, {"imputation_targets": []})


def test_pefold_evalset():
    rows, holdout = _world()
    dense_v = {"imputation_targets": [{"target": "EV.br1.uniform.base", "inputs": [],
                                       "regime": "leave_one_assay_out", "split": "val"}]}
    mem = P.members(rows, holdout, dense_v)
    for r in mem:
        r["scored"] = str(r["scored"])
    ins = ["EK27.pooled.uniform.base", "EK41.pooled.uniform.base", "ECT.pooled.uniform.base"]
    dense = {"x": 1, "control_targets": [{"target": "c"}], "imputation_targets": [
        {"target": r["target_measurement_id"], "inputs": ins if r["cell"] == "C25"
         else ["ECT38.pooled.uniform.base"], "regime": "leave_one_assay_out", "split": "val",
         "cell": r["cell"]} for r in mem]}
    ev = P.pefold_evalset(dense, mem)
    assert ev["x"] == 1 and ev["control_targets"] == []
    got = {t["target"]: t["inputs"] for t in ev["imputation_targets"]}
    assert got["EF1.pooled.uniform.base"] == ["EK27.pooled.uniform.base",
                                              "ECT.pooled.uniform.base"]
    assert got["EF3.pooled.uniform.base"] == ["ECT38.pooled.uniform.base"]
    mem[0]["scored"] = "0"
    assert len(P.pefold_evalset(dense, mem)["imputation_targets"]) == len(mem) - 1
    dense["imputation_targets"][1]["inputs"] = ["ECT.pooled.uniform.base"]   # H3K4me1 missing
    with pytest.raises(SystemExit):
        P.pefold_evalset(dense, mem)


def test_sparse_pf0():
    stored = {"tables": "eic_v1_3_2", "tables_dir": "/t/eic_v1_3_2", "tables_sha256": "a",
              "regions": [1, 2], "imputation_targets": [
                  {"target": "T1.pooled.uniform.base",
                   "inputs": ["EF1.pooled.uniform.base", "ECT.pooled.uniform.base",
                              "EF2.pooled.uniform.base"]},
                  {"target": "T2.pooled.uniform.base", "inputs": ["EK27.pooled.uniform.base"]}]}
    fields = {"tables": "pf0", "tables_dir": "/s/pf0", "tables_sha256": "b", "regions": [9]}
    ev, rows = P.sparse_pf0(stored, {"EF1", "EF2"}, fields)
    assert (ev["tables"], ev["tables_dir"], ev["tables_sha256"]) == ("pf0", "/s/pf0", "b")
    assert ev["regions"] == [1, 2]                                # only the three fields change
    assert ev["imputation_targets"][0]["inputs"] == ["ECT.pooled.uniform.base"]
    assert rows[0]["n_inputs_pf0"] == 1 and rows[0]["n_inputs_stored"] == 3
    assert rows[0]["removed_inputs"] == "EF1.pooled.uniform.base,EF2.pooled.uniform.base"
    assert rows[1]["n_inputs_pf0"] == rows[1]["n_inputs_stored"] == 1
    assert stored["imputation_targets"][0]["inputs"][0] == "EF1.pooled.uniform.base"


def test_set_val_text_keeps_bytes():
    text = "measurement_id\texperiment\tin_eic\tx\na\tE\ttrain\t\nb\tF\ttrain\t1\n"
    new, n = P.set_val_text(text, {"E"})
    assert n == 1 and new == text.replace("a\tE\ttrain", "a\tE\tval")
    with pytest.raises(SystemExit):
        P.set_val_text(text.replace("b\tF\ttrain", "b\tE\tblind"), {"E"})


def _committed(name):
    p = R / name
    if not p.exists():
        pytest.skip(f"{name} not built yet")
    return P.read_tsv(p)


def test_committed_members():
    m = _committed("fold_members.tsv")
    assert [c for c in m[0]] == P.MEMBER_COLS
    hold = P.read_holdout(R / "HOLDOUT_EXPERIMENTS.txt")
    assert sorted(r["experiment"] for r in m) == sorted(h["experiment"] for h in hold)
    assert len(m) == 15 and sum(int(r["scored"]) for r in m) == 14
    assert all(1 <= int(r["n_inputs"]) <= 3 for r in m)
    assert [r["experiment"] for r in m if r["scored"] == "0"] == ["ENCSR536SZD"]


def test_committed_kfold():
    k = _committed("kfold_assignment.tsv")
    assert len(k) == 236 and {r["fold"] for r in k} == {"1", "2", "3", "4"}
    fold = {h["experiment"] for h in P.read_holdout(R / "HOLDOUT_EXPERIMENTS.txt")}
    assert not fold & {r["experiment"] for r in k}


def test_committed_sparse_changes():
    c = _committed("sparse_pf0_changes.tsv")
    assert len(c) == 43
    changed = [r for r in c if r["n_inputs_pf0"] != r["n_inputs_stored"]]
    assert [(r["track"], r["n_inputs_pf0"], r["n_inputs_stored"]) for r in changed] == [
        ("C31M25", "2", "5")]
