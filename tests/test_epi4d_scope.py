"""Tests for tools/epi4d/scope.py: the greedy cap on a synthetic unit table, and the tracked tables."""
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from epi4d import scope  # noqa: E402

CFG = ROOT / "configs" / "epi4d_v1"


def _units(rows):
    base = dict(status="bam", candidate="True", project="P", read_length="50.0")
    out = []
    for r in rows:
        d = {**base, **r}
        d.setdefault("component", d["uid"])
        d.setdefault("assay_group", scope.assay_group(d["assay"]))
        out.append(d)
    return pd.DataFrame(out)


def _row(uid, cell, assay, lab="L1", layout="SE", rl_bin="37-50", donor="D1", source="ENCODE"):
    return dict(uid=uid, cell_key=cell, assay=assay, lab=lab, layout=layout, rl_bin=rl_bin,
                donor=donor, source=source)


def test_cap_prefers_new_lab_then_run_type():
    rows = [_row("u1", "c", "H3K27ac"),
            _row("u2", "c", "H3K27ac"),                      # duplicate of u1 in every key
            _row("u3", "c", "H3K27ac", lab="L2"),            # new lab
            _row("u4", "c", "H3K27ac", layout="PE"),         # new run type only
            _row("u5", "c", "H3K27ac", donor="D2")]          # new donor only
    S = _units(rows)
    S["a"] = S.assay
    K = scope.greedy_cap(S, cap=3)
    # u1 first (lowest uid, all keys new), then u3 (new lab), then u4 (new run type beats new donor).
    assert sorted(K.uid) == ["u1", "u3", "u4"]


def test_cap_prefers_new_read_length_over_new_donor():
    rows = [_row("u1", "c", "H3K27ac"),
            _row("u2", "c", "H3K27ac", donor="D2", source="EpiATLAS"),   # new donor and source
            _row("u3", "c", "H3K27ac", rl_bin="76-100"),                 # new read length bin only
            _row("u4", "c", "H3K27ac")]
    S = _units(rows)
    S["a"] = S.assay
    # Round 2: u3 (new rl_bin) beats u2 (new donor + new source), because rl_bin ranks above donor.
    K = scope.greedy_cap(S, cap=2)
    assert sorted(K.uid) == ["u1", "u3"]


def test_cap_prefers_new_donor_over_new_source():
    rows = [_row("u1", "c", "H3K27ac"),
            _row("u2", "c", "H3K27ac", source="EpiATLAS"),   # new source only
            _row("u3", "c", "H3K27ac", donor="D2"),          # new donor only
            _row("u4", "c", "H3K27ac")]
    S = _units(rows)
    S["a"] = S.assay
    K = scope.greedy_cap(S, cap=2)
    assert sorted(K.uid) == ["u1", "u3"]


def test_cap_ties_broken_by_uid():
    rows = [_row(u, "c", "H3K4me3") for u in ["b", "d", "a", "c", "e"]]
    S = _units(rows)
    S["a"] = S.assay
    K = scope.greedy_cap(S, cap=3)
    assert sorted(K.uid) == ["a", "b", "c"]
    # Input row order does not change the pick.
    K2 = scope.greedy_cap(S.iloc[::-1], cap=3)
    assert set(K2.uid) == set(K.uid)


def test_cap_keeps_small_pairs_and_counts_per_pair():
    rows = [_row(f"x{i}", "c", "H3K27me3", lab=f"L{i}") for i in range(5)]
    rows += [_row("y1", "c", "control"), _row("y2", "d", "control")]
    S = _units(rows)
    S["a"] = S.assay
    K = scope.greedy_cap(S, cap=3)
    assert K.groupby(["cell_key", "a"]).size().to_dict() == {("c", "H3K27me3"): 3, ("c", "control"): 1,
                                                              ("d", "control"): 1}


def test_select_needs_three_noncontrol_assays_and_one_row_per_component():
    rows = [_row("e1", "c3", "H3K4me1"), _row("e2", "c3", "H3K4me3"), _row("e3", "c3", "CTCF"),
            _row("e4", "c3", "control"),
            _row("p1", "c3", "H3K4me1", source="EpiATLAS"),
            _row("f1", "c2", "H3K4me1"), _row("f2", "c2", "H3K4me3"), _row("f3", "c2", "control"),
            _row("g1", "c3", "H3K4me5")]                     # not a panel mark
    U = _units(rows)
    U.loc[U.uid == "p1", "component"] = "e1"                 # shares reads with e1
    S = scope.select(U)
    assert set(S.cell_key) == {"c3"}
    assert sorted(S.uid) == ["e1", "e2", "e3", "e4"]          # ENCODE kept over EpiATLAS
    assert S.set_index("uid").a["e4"] == "control"


def test_select_and_cap_ignore_row_order():
    # Same-source rows share a component, and one component spans two cell types: the kept row
    # must not depend on input order (decision A22).
    rows = []
    for c in ["c1", "c2"]:
        for i, m in enumerate(["H3K4me1", "H3K4me3", "H3K27ac", "H3K36me3"]):
            for j in range(4):
                rows.append(_row(f"{c}-{m}-{j}", c, m, lab=f"L{j % 2}", donor=f"D{i}{j}"))
    rows += [_row("z-dup-a", "c1", "control"), _row("z-dup-b", "c2", "control"),
             _row("z-dup-c", "c1", "control", source="EpiATLAS")]
    U = _units(rows)
    U.loc[U.uid.str.startswith("z-dup"), "component"] = "comp-z"
    U.loc[U.uid.isin(["c1-H3K4me1-0", "c1-H3K4me1-1", "c2-H3K4me1-0"]), "component"] = "comp-m"
    ref = set(scope.greedy_cap(scope.select(U)).uid)
    assert "z-dup-a" in ref and "c1-H3K4me1-0" in ref
    for seed in range(20):
        sh = U.sample(frac=1, random_state=seed).reset_index(drop=True)
        assert set(scope.greedy_cap(scope.select(sh)).uid) == ref


def test_measurement_id_rule():
    assert scope.measurement_id("ENCODE|ENCSR141UTI") == "ENCODE.ENCSR141UTI.pooled"
    assert scope.measurement_id("EpiATLAS|IHECRE1.1:ab-c") == "EpiATLAS.IHECRE1.1_ab-c.pooled"


def test_pin_mismatch_refuses(tmp_path):
    (tmp_path / "work").mkdir()
    (tmp_path / "work" / "units.tsv").write_text("x\n")
    pin = tmp_path / "inputs_pin.tsv"
    pin.write_text("path\tbytes\tsha256\tauthority\nwork/units.tsv\t2\t" + "0" * 64 + "\tnibi:/x\n")
    with pytest.raises(SystemExit, match="refuse"):
        scope.check_pins(tmp_path, pin)


def test_pin_row_missing_refuses(tmp_path):
    (tmp_path / "work").mkdir()
    f = tmp_path / "work" / "units.tsv"
    f.write_text("x\n")
    pin = tmp_path / "inputs_pin.tsv"
    pin.write_text("path\tbytes\tsha256\tauthority\nwork/units.tsv\t2\t"
                   + scope.sha256_file(f) + "\tnibi:/x\n")   # scope_capped.tsv row missing
    with pytest.raises(SystemExit, match="no pin row"):
        scope.check_pins(tmp_path, pin)


def test_count_gate_exits_nonzero():
    with pytest.raises(SystemExit, match="gate failed"):
        scope._gate(False, "x")


def test_tracked_measurements_table():
    M = pd.read_csv(CFG / "measurements.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(M.columns) == scope.MEAS_COLS
    assert len(M) == 5421 and M.measurement_id.is_unique
    assert M.cell_key.nunique() == 330
    assert M.assay.nunique() == 16
    assert M.groupby(["cell_key", "assay"]).size().max() <= 3
    assert M.groupby(["cell_key", "assay"]).ngroups == 2829
    assert (M.measurement_id == M.uid.map(scope.measurement_id)).all()
    assert list(M.measurement_id) == sorted(M.measurement_id)
    assert set(M.run_type) <= {"SE", "PE", "mixed", "unknown"}
    assert (M != "").all().all()


def test_tracked_assays_table():
    A = pd.read_csv(CFG / "assays.tsv", sep="\t", dtype=str, keep_default_na=False)
    M = pd.read_csv(CFG / "measurements.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(A.columns) == scope.ASSAY_COLS
    assert len(A) == 16 and set(A.assay) == set(M.assay)
    assert set(A.ext_extsize) <= {"fraglen", "150"}
    cls = dict(zip(A.assay, A.assay_class))
    assert (M.assay.map(cls) == M.assay_class).all()


def test_inputs_pin_columns():
    P = pd.read_csv(CFG / "inputs_pin.tsv", sep="\t", dtype=str)
    assert list(P.columns) == scope.PIN_COLS
    assert "work/units.tsv" in set(P.path)
    assert P.sha256.str.fullmatch(r"[0-9a-f]{64}").all()
