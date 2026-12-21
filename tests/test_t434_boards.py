"""t434-C4a (plan I8, A4-A8): the two schema boards of the leaderboard, icc.p256 and eic.challenge.

Synthetic rows only; every rank below is arithmetic a reader can redo. The candi_bench regimes are
covered by tests/test_leaderboard.py; here they appear only to show they are unchanged.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import shutil
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
_spec = importlib.util.spec_from_file_location("leaderboard_tool_t434",
                                               REPO / "tools" / "leaderboard.py")
lb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(lb)

BOARDS = json.loads((REPO / "leaderboard" / "boards.json").read_text(encoding="utf-8"))
ICC = BOARDS["schema_boards"]["icc.p256"]
EIC = BOARDS["schema_boards"]["eic.challenge"]
REG = json.loads((REPO / "leaderboard" / "registry.json").read_text(encoding="utf-8"))
ICC_SPECS = REG["schema_metrics"]["icc_v1"]
ICC_VIEW = "store.V_confirm.p256_same_view"
LOOKS_HEAD = ("look_id\tdate_utc\tboard\tentry\trecipe_sha256\tprereg_commit\tjob_ids\t"
              "result_path\tstatus\tgate_open_utc\n")


@pytest.fixture
def root(tmp_path: Path) -> Path:
    """A leaderboard root with the committed registry, boards and site, a private LOOKS.tsv and a
    private SKIP path, and no rows."""
    r = tmp_path / "leaderboard"
    r.mkdir()
    for name in ("registry.json",):
        shutil.copy(REPO / "leaderboard" / name, r / name)
    shutil.copytree(REPO / "leaderboard" / "site", r / "site")
    boards = json.loads((REPO / "leaderboard" / "boards.json").read_text(encoding="utf-8"))
    looks = tmp_path / "LOOKS.tsv"
    looks.write_text(LOOKS_HEAD + "look1\t2026-12-14T00:00:00Z\tmoesm2\te\tx\tabc\t-\t-\t"
                     "registered\t-\n", encoding="utf-8")
    eic = boards["schema_boards"]["eic.challenge"]
    eic["looks_tsv"] = str(looks)
    eic["views"]["moesm4"]["skip_file"] = str(tmp_path / "SKIP.md")
    (r / "boards.json").write_text(json.dumps(boards), encoding="utf-8")
    return r


def edit(root: Path, fn) -> None:
    b = json.loads((root / "boards.json").read_text(encoding="utf-8"))
    fn(b)
    (root / "boards.json").write_text(json.dumps(b), encoding="utf-8")


def icc_row(means: dict | float, sd: float | None = 0.01, n: int = 3, *,
            evalset: str | None = None, drop: tuple = ()) -> dict:
    """One icc_v1 row json. `means` is one number for every key, or a {key: mean} override on 0.5."""
    metrics = {}
    for m in ICC_SPECS:
        if m["key"] in drop:
            continue
        mu = means if isinstance(means, float) else means.get(m["key"], 0.5)
        # n = 3 values mu - sd, mu, mu + sd have mean mu and sample SD sd (the gate checks both)
        vals = [mu - sd, mu, mu + sd] if n == 3 else [mu] * n
        metrics[m["key"]] = {"mean": sum(vals) / n, "sd": sd if n > 1 else None, "values": vals}
    return {"row_schema": "icc_v1", "kind": "model", "n_seeds": n, "metrics": metrics,
            "missing_metrics": [], "provenance": {
                "score_jsons": [f"s{i}.json" for i in range(n)],
                "evalset_sha256": evalset or ICC["frozen"]["regime_sha256"],
                "tables_sha256": ICC["frozen"]["store_manifest_hash"]}}


def eic_row(view: str, position: int, *, look: str | None = None, kind: str = "model",
            rng: list | None = None, team: str | None = None) -> dict:
    row = {"row_schema": "eic_position_v1", "kind": kind, "view": view, "position": position,
           "n_entries": 26, "combined_rank": float(position), "median_gwcorr": 0.6,
           "median_nmse": 0.5, "mse1obs_median_rank": 3.0, "floored_mean_raw_r2": None,
           "look_id": look, "provenance": {
               "board_stats": "board_stats.tsv",
               "published_sha256": EIC["frozen"]["store_manifest_hash"][view],
               "board_stats_py_sha256": EIC["frozen"]["regime_sha256"]}}
    if rng:
        row["position_range"] = rng
    if team:
        row["team_id"] = team
    return row


def add(root: Path, board: str, row: dict, method: str, version: str = "v1", *extra: str) -> int:
    p = root.parent / f"{board}.{method}.{version}.row.json"
    p.write_text(json.dumps(row), encoding="utf-8")
    return lb.main(["--root", str(root), "add", str(p), "--board", board, "--method", method,
                    "--version", version, "--date", "2026-12-13", *extra])


def position(root: Path, capsys, *args: str) -> tuple[int, list[str]]:
    capsys.readouterr()
    code = lb.main(["--root", str(root), "position", *args])
    return code, capsys.readouterr().out.split("\n")


# ---------------------------------------------------------------- the committed boards ---

def test_four_regimes_and_the_old_two_untouched() -> None:
    boards = lb.load_boards(REPO / "leaderboard")
    assert set(boards["boards"]) == {"eic.19", "eic.pilot"}
    assert set(lb.schema_boards(boards)) == {"icc.p256", "icc.p256.v1_7", "eic.challenge"}
    for b in boards["boards"].values():
        assert b["row_schema"] == "candi_bench"
    compiled = lb.compile_leaderboard(REPO / "leaderboard")
    for b in compiled["boards"].values():
        assert "row_schema" not in b["meta"]
    assert "schema_metrics" not in compiled["registry"]
    assert len([m for m in ICC_SPECS]) == 15


def test_frozen_hashes_digest_what_they_claim() -> None:
    assert EIC["frozen"]["regime_sha256"] == hashlib.sha256(
        (REPO / "tools" / "t399" / "board_stats.py").read_bytes()).hexdigest()
    score = REPO / "cruxvault" / "results" / "t408" / "scores" / "mm_head_seed0.json"
    if score.exists():
        d = json.loads(score.read_text(encoding="utf-8"))
        assert ICC["frozen"]["regime_sha256"] == d["evalset_sha256"]
        assert ICC["frozen"]["store_manifest_hash"] == d["tables_sha256"]
    # the 15 ICC keys are summarize.py's METRICS, in order
    text = (REPO / "cruxvault" / "results" / "t408" / "summarize.py").read_text(encoding="utf-8")
    for m in ICC_SPECS:
        assert f'"{m["key"]}"' in text, m["key"]


# ---------------------------------------------------------------- icc.p256 ---

def test_icc_row_round_trips_and_check_passes(root: Path) -> None:
    add(root, "icc.p256", icc_row(0.5), "miniCANDI")
    p = root / "schema_rows" / "icc.p256" / ICC_VIEW / "miniCANDI@v1.json"
    row = json.loads(p.read_text(encoding="utf-8"))
    assert row["address"] == {"regime": "icc.p256", "truth": "store", "panel": "V_confirm",
                              "scope": "p256_same_view"}
    assert lb.main(["--root", str(root), "check"]) == 0


def test_icc_row_with_a_wrong_eval_set_hash_is_refused(root: Path) -> None:
    with pytest.raises(SystemExit, match="eval-set hash"):
        add(root, "icc.p256", icc_row(0.5, evalset="0" * 64), "miniCANDI")


# icc.p256.v1_7: the same board on tables eic_v1_7_acc34of34 (t434 final). Each version takes
# only rows scored on its own eval set and tables; the old version's gate is unchanged.
ICC17 = BOARDS["schema_boards"]["icc.p256.v1_7"]


def icc17_row() -> dict:
    row = icc_row(0.5)
    row["provenance"].update(evalset_sha256=ICC17["frozen"]["regime_sha256"],
                             tables_sha256=ICC17["frozen"]["store_manifest_hash"])
    return row


def test_icc_v1_7_differs_from_the_old_version_in_its_eval_set_only() -> None:
    assert ICC17["frozen"]["regime_sha256"] != ICC["frozen"]["regime_sha256"]
    assert ICC17["frozen"]["store_manifest_hash"] != ICC["frozen"]["store_manifest_hash"]
    same = ("row_schema", "truths", "scopes", "kinds", "noise_floor")
    assert {k: ICC17[k] for k in same} == {k: ICC[k] for k in same}
    assert set(ICC17["panels"]) == set(ICC["panels"])
    assert ICC17["regime_id"] == "icc.p256.v1_7" and "eic_v1_7_acc34of34" in ICC17["eval_set"]["id"]


def test_icc_v1_7_takes_its_own_rows_and_refuses_the_old_version_s(root: Path) -> None:
    add(root, "icc.p256.v1_7", icc17_row(), "miniCANDI")
    p = root / "schema_rows" / "icc.p256.v1_7" / ICC_VIEW / "miniCANDI@v1.json"
    row = json.loads(p.read_text(encoding="utf-8"))
    assert row["address"] == {"regime": "icc.p256.v1_7", "truth": "store", "panel": "V_confirm",
                              "scope": "p256_same_view"}
    with pytest.raises(SystemExit, match="eval-set hash"):
        add(root, "icc.p256.v1_7", icc_row(0.5), "old-tables-row")
    assert lb.main(["--root", str(root), "check"]) == 0


def test_icc_old_version_refuses_a_v1_7_row_and_holds_no_v1_7_row(root: Path) -> None:
    with pytest.raises(SystemExit, match="eval-set hash"):
        add(root, "icc.p256", icc17_row(), "miniCANDI")
    add(root, "icc.p256", icc_row(0.5), "miniCANDI")
    add(root, "icc.p256.v1_7", icc17_row(), "miniCANDI")
    compiled = lb.compile_schema_boards(root)["boards"]
    for bid in ("icc.p256", "icc.p256.v1_7"):       # one row each: the versions never mix
        assert [r["id"] for r in compiled[bid]["views"][ICC_VIEW]["rows"]] == ["miniCANDI@v1"]


def test_icc_count_crps_without_its_split_is_refused(root: Path) -> None:
    row = icc_row(0.5, drop=("count_crps_scale_error",))
    with pytest.raises(SystemExit, match="never silently absent"):
        add(root, "icc.p256", row, "miniCANDI")
    row["missing_metrics"] = ["count_crps_scale_error"]       # declared, still refused
    with pytest.raises(SystemExit, match="companion"):
        add(root, "icc.p256", row, "miniCANDI")


def test_two_rows_inside_2x_seed_sd_tie(root: Path) -> None:
    # gap 0.03 on every metric; floor 2 x 0.02 = 0.04 -> tied everywhere
    add(root, "icc.p256", icc_row(0.50, sd=0.02), "a")
    add(root, "icc.p256", icc_row(0.53, sd=0.01), "b")
    view = lb.compile_schema_boards(root)["boards"]["icc.p256"]["views"][ICC_VIEW]
    ranks = {r["method"]: r["rank"] for r in view["rows"]}
    assert ranks == {"a": [1, 2], "b": [1, 2]}
    for r in view["rows"]:
        assert set(map(tuple, r["metric_ranks"].values())) == {(1, 2)}


def test_rows_outside_the_floor_do_not_tie_and_a_rival_takes_the_other_sd(root: Path) -> None:
    add(root, "icc.p256", icc_row(0.50, sd=0.01), "a")          # floor 0.02
    rival = icc_row(0.55, n=1)                                    # sd null: takes a's 0.01
    rival["kind"] = "rival"
    add(root, "icc.p256", rival, "r")
    assert lb.pair_floor(0.01, None) == 0.02 and lb.pair_floor(None, None) == 0.0
    view = lb.compile_schema_boards(root)["boards"]["icc.p256"]["views"][ICC_VIEW]
    ranks = {r["method"]: r["rank"] for r in view["rows"]}
    assert ranks["a"] != ranks["r"]


def _higher_is_better(key: str) -> bool:
    return next(m for m in ICC_SPECS if m["key"] == key)["direction"] in ("higher", "ge1")


def test_position_prints_an_integer_and_strict_follows_A8(root: Path, capsys) -> None:
    best = {m["key"]: (0.9 if _higher_is_better(m["key"]) else 0.1) for m in ICC_SPECS}
    add(root, "icc.p256", icc_row(best), "miniCANDI")
    add(root, "icc.p256", icc_row(0.5), "Average")
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI")
    assert (code, out[0]) == (0, "1")
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "Average")
    assert (code, out[0]) == (0, "2")
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI", "--strict")
    assert (code, out[0]) == (0, "1")
    assert out[1].startswith("leads 11 of 11 headline metrics")


def test_strict_refuses_a_first_place_that_loses_one_headline_metric(root: Path,
                                                                     capsys) -> None:
    best = {m["key"]: (0.9 if _higher_is_better(m["key"]) else 0.1) for m in ICC_SPECS}
    best["pit_deviation_pooled"] = 0.9          # lower is better: now worse than 0.5 by 0.4
    add(root, "icc.p256", icc_row(best), "miniCANDI")
    add(root, "icc.p256", icc_row(0.5), "Average")
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI")
    assert (code, out[0]) == (0, "1")            # composite rank 1 ...
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI", "--strict")
    assert (code, out[0]) == (1, "2")            # ... but not strictly first
    assert out[1].startswith("leads 10 of 11")


def test_position_refuses_an_incomplete_row(root: Path) -> None:
    row = icc_row(0.5, drop=("subset_pairs_gap_closed",))
    row["missing_metrics"] = ["subset_pairs_gap_closed"]
    add(root, "icc.p256", row, "miniCANDI")
    with pytest.raises(SystemExit, match="incomplete"):
        lb.main(["--root", str(root), "position", "--board", "icc.p256", "--method", "miniCANDI"])


# ---------------------------------------------------------------- eic.challenge ---

def test_blind_row_without_a_registered_look_is_refused(root: Path) -> None:
    with pytest.raises(SystemExit, match="registered look"):
        add(root, "eic.challenge", eic_row("moesm2", 3), "miniCANDI")
    with pytest.raises(SystemExit, match="registered look"):
        add(root, "eic.challenge", eic_row("moesm2", 3, look="nope"), "miniCANDI")
    with pytest.raises(SystemExit, match="registered for board"):
        add(root, "eic.challenge", eic_row("moesm4", 3, look="look1"), "miniCANDI")
    add(root, "eic.challenge", eic_row("moesm2", 3, look="look1"), "miniCANDI")
    # a published entrant is not our look, and a validation row is not blind
    add(root, "eic.challenge", eic_row("moesm2", 1, kind="entrant", team="3393574"),
        "Lavawizard")
    add(root, "eic.challenge", eic_row("validation", 2), "miniCANDI")
    assert lb.main(["--root", str(root), "check"]) == 0


def test_eic_row_with_a_wrong_published_table_hash_is_refused(root: Path) -> None:
    row = eic_row("validation", 2)
    row["provenance"]["published_sha256"] = EIC["frozen"]["store_manifest_hash"]["moesm2"]
    with pytest.raises(SystemExit, match="published table hash"):
        add(root, "eic.challenge", row, "miniCANDI")


def test_eic_position_waits_for_the_floor_then_prints_the_best(root: Path, capsys) -> None:
    """The floor of a view is measured once every entrant row there carries position_range."""
    add(root, "eic.challenge", eic_row("validation", 3, rng=[2, 5]), "miniCANDI")
    argv = ["--root", str(root), "position", "--board", "eic.challenge", "--view", "validation",
            "--method", "miniCANDI"]
    with pytest.raises(SystemExit, match="does not rank yet"):      # no entrant row yet
        lb.main(argv)
    add(root, "eic.challenge", eic_row("validation", 1, kind="entrant"), "Average")
    with pytest.raises(SystemExit, match="does not rank yet"):      # an entrant without a range
        lb.main(argv)
    add(root, "eic.challenge", eic_row("validation", 1, kind="entrant", rng=[1, 2]), "Average",
        "v1", "--force")
    code, out = position(root, capsys, "--board", "eic.challenge", "--view", "validation",
                         "--method", "miniCANDI")
    assert (code, out[0]) == (0, "2")


def test_eic_moesm4_prints_skipped_under_the_skip_file(root: Path, capsys) -> None:
    skip = Path(json.loads((root / "boards.json").read_text())["schema_boards"]["eic.challenge"]
                ["views"]["moesm4"]["skip_file"])
    skip.write_text("skip\n", encoding="utf-8")
    code, out = position(root, capsys, "--board", "eic.challenge", "--view", "moesm4",
                         "--method", "miniCANDI")
    assert (code, out[0]) == (0, "skipped")


# ---------------------------------------------------------------- the old path ---

def test_schema_rows_leave_leaderboard_json_byte_identical(root: Path, tmp_path: Path) -> None:
    lb.main(["--root", str(root), "build", "--out", str(tmp_path / "a")])
    add(root, "icc.p256", icc_row(0.5), "miniCANDI")
    add(root, "eic.challenge", eic_row("validation", 2), "miniCANDI")
    lb.main(["--root", str(root), "build", "--out", str(tmp_path / "b")])
    assert (tmp_path / "a" / "leaderboard.json").read_bytes() == \
        (tmp_path / "b" / "leaderboard.json").read_bytes()
    assert sorted(q.name for q in (tmp_path / "b").iterdir()) == sorted(
        q.name for q in (tmp_path / "a").iterdir())
    sb = lb.compile_schema_boards(root)
    assert set(sb["boards"]) == {"icc.p256", "icc.p256.v1_7", "eic.challenge"}


def test_the_bench_path_still_requires_its_address_flags(root: Path) -> None:
    p = root.parent / "x.json"
    p.write_text("{}", encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        lb.main(["--root", str(root), "add", str(p), "--board", "eic.19", "--method", "m",
                 "--version", "v1", "--date", "2026-12-13"])
    assert e.value.code == 2


# ---------------------------------------------------------------- send-back 1 fixtures ---

def test_blind_entrant_row_names_a_team_of_the_published_table(root: Path) -> None:
    with pytest.raises(SystemExit, match="team_id"):
        add(root, "eic.challenge", eic_row("moesm2", 1, kind="entrant"), "Lavawizard")
    with pytest.raises(SystemExit, match="team_id"):
        add(root, "eic.challenge", eic_row("moesm4", 1, kind="entrant", team="999"), "Nobody")
    add(root, "eic.challenge", eic_row("moesm4", 1, kind="entrant", team="0"), "Avocado")


def test_a_look_that_is_neither_registered_nor_reported_is_refused(root: Path) -> None:
    looks = Path(json.loads((root / "boards.json").read_text())["schema_boards"]
                 ["eic.challenge"]["looks_tsv"])
    looks.write_text(looks.read_text() + "look2\t2026-12-14T00:00:00Z\tmoesm2\te\tx\tabc\t-\t-\t"
                     "planned\t-\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="status `planned`"):
        add(root, "eic.challenge", eic_row("moesm2", 3, look="look2"), "miniCANDI")


def test_mean_and_sd_must_be_those_of_the_seed_values(root: Path) -> None:
    row = icc_row(0.5, sd=0.01)
    row["metrics"]["r_spec"]["mean"] = 0.5 + 1e-9
    with pytest.raises(SystemExit, match="is not the mean"):
        add(root, "icc.p256", row, "miniCANDI")
    row = icc_row(0.5, sd=0.01)
    row["metrics"]["r_spec"]["sd"] = 0.02
    with pytest.raises(SystemExit, match="sample SD"):
        add(root, "icc.p256", row, "miniCANDI")


def test_a_row_missing_score_jsons_is_refused(root: Path) -> None:
    row = icc_row(0.5)
    del row["provenance"]["score_jsons"]
    with pytest.raises(SystemExit, match="score_jsons"):
        add(root, "icc.p256", row, "miniCANDI")
    row = icc_row(0.5)
    row["provenance"]["score_jsons"] = ["s0.json"]               # 3 seeds, 1 file
    with pytest.raises(SystemExit, match="score_jsons"):
        add(root, "icc.p256", row, "miniCANDI")


def test_strict_ranks_against_the_best_other_method(root: Path, capsys) -> None:
    """An ablation of miniCANDI that beats it, and another miniCANDI version, leave the view under
    --strict; rank and guard are then against the best other method (here the Average)."""
    good = {m["key"]: (0.9 if _higher_is_better(m["key"]) else 0.1) for m in ICC_SPECS}
    better = {m["key"]: (0.95 if _higher_is_better(m["key"]) else 0.05) for m in ICC_SPECS}
    add(root, "icc.p256", icc_row(good), "miniCANDI", "v1")
    add(root, "icc.p256", icc_row(better), "miniCANDI", "v0")
    abl = icc_row(better)
    abl["kind"] = "ablation"
    with pytest.raises(SystemExit, match="family"):
        add(root, "icc.p256", abl, "miniCANDI-nocap")
    abl["family"] = "miniCANDI"
    add(root, "icc.p256", abl, "miniCANDI-nocap")
    add(root, "icc.p256", icc_row(0.5), "Average")
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI")
    assert (code, out[0]) == (0, "1")            # v0 is the method's best row
    # drop v0, so v1 is the only miniCANDI row:
    (root / "schema_rows" / "icc.p256" / ICC_VIEW / "miniCANDI@v0.json").unlink()
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI")
    assert (code, out[0]) == (0, "2")            # the ablation beats it on the full board
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI", "--strict")
    assert (code, out[0]) == (0, "1")
    assert "over Average@v1" in out[1]


def test_build_writes_the_schema_payload_apart_from_the_site(root: Path, tmp_path: Path) -> None:
    add(root, "icc.p256", icc_row(0.5), "miniCANDI")
    lb.main(["--root", str(root), "build", "--out", str(tmp_path / "site_out")])
    payload = json.loads((root / "build" / "schema_boards.json").read_text(encoding="utf-8"))
    assert payload["boards"]["icc.p256"]["views"][ICC_VIEW]["rows"][0]["method"] == "miniCANDI"
    assert not (tmp_path / "site_out" / "schema_boards.json").exists()
