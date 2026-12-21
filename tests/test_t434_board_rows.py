"""t434 C4b: the row builders of tools/t434/board_rows.py and the first stamped rows."""
import copy
import csv
import json
from pathlib import Path

import pytest

from tools.t434 import board_rows as BR

LB = BR.LB
REPO = BR.REPO
T408 = REPO / "cruxvault/results/t408"
ROWS = REPO / "leaderboard/schema_rows"


def _scores(arm):
    return [T408 / f"scores/{arm}_seed{k}.json" for k in (0, 1, 2)]


@pytest.mark.parametrize("arm", ["minicandi", "mm_head"])
def test_icc_values_equal_summary_json(arm):
    """Every seed value is summarize.py's value; mean and sample SD follow."""
    row = BR.build_icc(_scores(arm), "m", "model")
    summ = json.loads((T408 / "summary.json").read_text())["metrics"]
    assert row["missing_metrics"] == []
    assert set(row["metrics"]) == set(summ) == set(BR.icc_keys())
    for k, cell in row["metrics"].items():
        assert cell["values"] == pytest.approx(summ[k][arm], abs=1e-12)
    assert row["provenance"]["evalset_sha256"].startswith("4ece1ab3")


def _tmp_score(tmp_path, **patch):
    s = json.loads(_scores("mm_head")[0].read_text())
    s.update(patch)
    p = tmp_path / "s.json"
    p.write_text(json.dumps(s))
    return p


def test_icc_refuses_other_evalset(tmp_path):
    with pytest.raises(SystemExit, match="eval-set hash"):
        BR.build_icc([_tmp_score(tmp_path, evalset_sha256="0" * 64)], "m", "rival")


def test_icc_refuses_other_tables(tmp_path):
    with pytest.raises(SystemExit, match="tables hash"):
        BR.build_icc([_tmp_score(tmp_path, tables_sha256="0" * 64)], "m", "rival")


def test_icc_refuses_mixed_seeds(tmp_path):
    bad = _tmp_score(tmp_path, evalset_sha256="0" * 64)
    with pytest.raises(SystemExit, match="more than one eval set"):
        BR.build_icc([_scores("mm_head")[1], bad], "m", "model")


def _v17_hashes():
    fz = BR.board_spec(BR.ICC_BOARD_V1_7)["frozen"]
    return {"evalset_sha256": fz["regime_sha256"], "tables_sha256": fz["store_manifest_hash"]}


def test_icc_board_default_is_the_old_version():
    """No --board: the row is gated against icc.p256, as before the new version existed."""
    assert BR.ICC_BOARD == "icc.p256"
    assert BR.icc_boards() == ["icc.p256", "icc.p256.v1_7"]
    row = BR.build_icc(_scores("mm_head"), "m", "model")
    assert row == BR.build_icc(_scores("mm_head"), "m", "model", board="icc.p256")
    assert row["provenance"]["evalset_sha256"].startswith("4ece1ab3")


def test_icc_v1_7_board_takes_scores_of_the_new_tables(tmp_path):
    row = BR.build_icc([_tmp_score(tmp_path, **_v17_hashes())], "m", "model",
                       board=BR.ICC_BOARD_V1_7)
    assert row["provenance"]["evalset_sha256"].startswith("f2b197f2")
    assert row["provenance"]["tables_sha256"].startswith("00b1d61e")
    assert set(row["metrics"]) == set(BR.icc_keys()) and row["n_seeds"] == 1


def test_icc_versions_refuse_each_other_s_scores(tmp_path):
    with pytest.raises(SystemExit, match="eval-set hash"):      # new scores, old board
        BR.build_icc([_tmp_score(tmp_path, **_v17_hashes())], "m", "model")
    with pytest.raises(SystemExit, match="eval-set hash"):      # old scores, new board
        BR.build_icc(_scores("mm_head"), "m", "model", board=BR.ICC_BOARD_V1_7)
    with pytest.raises(SystemExit, match="not an icc_v1 board"):
        BR.build_icc(_scores("mm_head"), "m", "model", board="eic.challenge")


def test_icc_cli_board_flag(tmp_path):
    s = _tmp_score(tmp_path, **_v17_hashes())
    out = tmp_path / "row.json"
    assert BR.main(["icc", "--scores", str(s), "--method", "m", "--kind", "model",
                    "--board", BR.ICC_BOARD_V1_7, "--out", str(out)]) == 0
    assert json.loads(out.read_text())["provenance"]["tables_sha256"].startswith("00b1d61e")
    with pytest.raises(SystemExit, match="eval-set hash"):
        BR.main(["icc", "--scores", str(s), "--method", "m", "--kind", "model",
                 "--out", str(out)])


def test_icc_one_seed_has_null_sd(tmp_path):
    row = BR.build_icc([_tmp_score(tmp_path)], "m", "rival")
    assert row["n_seeds"] == 1
    assert all(c["sd"] is None for c in row["metrics"].values())


# ------------------------------------------------------------------------------- eic builder
@pytest.fixture
def fake_pub(tmp_path, monkeypatch):
    """A stand-in published table whose sha256 the board's frozen block is patched to name."""
    pub = tmp_path / "pub.csv"
    pub.write_text("x\n")
    sha = BR.sha256_file(pub)
    real = BR.board_spec

    def spec(bid):
        s = copy.deepcopy(real(bid))
        if bid == BR.EIC_BOARD:
            s["frozen"]["store_manifest_hash"] = {v: sha for v in s["views"]}
        return s
    monkeypatch.setattr(BR, "board_spec", spec)
    return pub


TM = REPO / "cruxvault/results/t406/truthmatched"


def test_eic_blind_needs_a_registered_look(fake_pub):
    for look in (None, "no_such_look"):
        with pytest.raises(SystemExit, match="look"):
            BR.build_eic("moesm2", TM / "board_stats.tsv", TM / "board_moesm2.tsv", fake_pub, "m",
                         look)


def test_eic_blind_look_of_the_other_view_refused(fake_pub):
    with pytest.raises(SystemExit, match="registered for moesm4"):
        BR.build_eic("moesm2", TM / "board_stats.tsv", TM / "board_moesm2.tsv", fake_pub, "m",
                     "t406_truthmatched_moesm4")


def test_eic_refuses_unpinned_published_table(tmp_path):
    other = tmp_path / "other.csv"
    other.write_text("y\n")
    with pytest.raises(SystemExit, match="published table"):
        BR.build_eic("moesm2", TM / "board_stats.tsv", TM / "board_moesm2.tsv", other, "m",
                     "t406_truthmatched_moesm2")


@pytest.mark.parametrize("view,pos,n,stats,tsv,look", [
    ("validation", 1, 11, BR.VAL45, BR.VAL45, None),
    ("moesm2", 11, 26, TM / "board_stats.tsv", TM / "board_moesm2.tsv", "t406_truthmatched_moesm2"),
    ("moesm4", 9, 26, TM / "board_stats.tsv", TM / "board_moesm4.tsv", "t406_truthmatched_moesm4"),
])
def test_eic_our_entries_reproduce_past_positions(fake_pub, view, pos, n, stats, tsv, look):
    row = BR.build_eic(view, stats, tsv, fake_pub, "m", look)
    assert (row["position"], row["n_entries"]) == (pos, n)
    assert row["look_id"] == look
    assert row["provenance"]["n_experiments"] == (45 if view == "validation" else 51)


# --------------------------------------------------------------------------------- entrants
def _moesm6_like(path, teams, exps):
    import random
    rnd = random.Random(0)
    E = BR._eic()
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["team", "cell_id", "assay_id", "bootstraip_id"] + E.MEASURES9)
        for t, skill in teams.items():
            for e in exps:
                for b in range(10):
                    noise = rnd.random() * 0.2
                    vals = [skill + noise if m in E.HIGHER_IS_BETTER else 1 - skill + noise
                            for m in E.MEASURES9]
                    w.writerow([t, e[:3], e[3:], b] + vals)


def test_entrants_ranked_alone_with_ranges(tmp_path, monkeypatch):
    pub = tmp_path / "moesm6.csv"
    teams = {"t1": 0.95, "t2": 0.8, "t3": 0.65, "t4": 0.5, "t5": 0.35, "t6": 0.2}
    _moesm6_like(pub, teams, ["C01M01", "C02M02"])
    sha = BR.sha256_file(pub)
    real = BR.board_spec

    def spec(bid):
        s = copy.deepcopy(real(bid))
        s["frozen"]["store_manifest_hash"]["validation"] = sha
        return s
    monkeypatch.setattr(BR, "board_spec", spec)
    rows = BR.build_entrants("validation", pub)
    by = {r["team_id"]: r for r in rows}
    # the organizers' squash min(0.5, r / (n + 1)) ties every rank past (n + 1) / 2, so only
    # the top three of six are ordered by skill
    assert [by[t]["position"] for t in ("t1", "t2", "t3")] == [1, 2, 3]
    for r in rows:
        lo, hi = r["position_range"]
        assert lo <= r["position"] <= hi and r["n_entries"] == 6 and r["kind"] == "entrant"
        assert LB.SLUG.match(r["method"])
    assert by["t1"]["mse1obs_median_rank"] == 1


# ------------------------------------------------------------------------- the stamped rows
def _stamped(board):
    return [json.loads(p.read_text()) for p in sorted((ROWS / board).glob("*/*.json"))]


def test_stamped_rows_match_frozen_hashes():
    boards = LB.load_json(LB.DEFAULT_ROOT / "boards.json")
    sb = LB.schema_boards(boards)
    icc = _stamped("icc.p256")
    # the first two stamped methods must still be present; later chunks add rows, so this is a
    # superset check and the frozen-hash loop below is what covers every stamped row
    assert {m for m, *_ in BR.FIRST_ICC} <= {r["method"] for r in icc}
    for r in icc:
        assert r["provenance"]["evalset_sha256"] == sb["icc.p256"]["frozen"]["regime_sha256"]
        assert r["provenance"]["tables_sha256"] == sb["icc.p256"]["frozen"]["store_manifest_hash"]
    eic = _stamped("eic.challenge")
    fz = sb["eic.challenge"]["frozen"]
    for r in eic:
        assert r["provenance"]["published_sha256"] == fz["store_manifest_hash"][r["view"]]
        assert r["provenance"]["board_stats_py_sha256"] == fz["regime_sha256"]
    counts = {v: sum(1 for r in eic if r["view"] == v and r["kind"] == "entrant")
              for v in ("validation", "moesm2", "moesm4")}
    assert counts == {"validation": 10, "moesm2": 25, "moesm4": 25}


@pytest.mark.parametrize("view,method,want", [
    ("validation", "minicandi-seed0-chip-depthcap-20m", "1"),
    ("moesm2", "minicandi-t401-seed0-cap50m-truthmatched", "11"),
    ("moesm4", "minicandi-t401-seed0-cap50m-truthmatched", "9"),
])
def test_position_of_past_entries(capsys, view, method, want):
    assert LB.main(["position", "--board", "eic.challenge", "--view", view, "--method", method]) == 0
    assert capsys.readouterr().out.strip() == want


def test_position_icc_prints_an_integer(capsys):
    LB.main(["position", "--board", "icc.p256", "--method",
             "max-head-on-minicandi-unet-train-only"])
    assert capsys.readouterr().out.strip().isdigit()
