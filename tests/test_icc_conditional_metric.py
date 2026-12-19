"""t434-C26: `depth_law_abs_log2_error_never_trained` is reported-only for a method that cannot
correct (PI ruling 2026-12-15).

A rival with no covariate-conditioned decoder has its correction output defined as the depth-only
rescaling reference, so its deviation from that law is ~0 by construction. The registry names the
condition (`counts_when: corrects_depth`) and the row declares the capability. Synthetic rows only;
every rank below is arithmetic a reader can redo.
"""
from __future__ import annotations

import pytest

from tests.test_t434_boards import (ICC_SPECS, ICC_VIEW, add, icc_row, lb, position,  # noqa: F401
                                    root)

DEPTH_LAW = "depth_law_abs_log2_error_never_trained"


def _higher_is_better(key: str) -> bool:
    return next(m for m in ICC_SPECS if m["key"] == key)["direction"] in ("higher", "ge1")


def _good() -> dict:
    """Best on every headline metric: 0.9 where higher wins, 0.1 where lower wins."""
    return {m["key"]: (0.9 if _higher_is_better(m["key"]) else 0.1) for m in ICC_SPECS}


def _compile(root) -> dict:
    """The compiled icc.p256 view of whatever rows the root holds."""
    registry = lb.load_registry(root)
    by_view = lb.read_schema_rows(root, lb.load_boards(root), registry, "icc.p256")
    return lb.compile_icc_view(by_view[ICC_VIEW],
                               lb.schema_metric_specs(registry, lb.ROW_SCHEMA_ICC), True, "")


def test_registry_names_the_condition_on_the_depth_law_metric() -> None:
    spec = next(m for m in ICC_SPECS if m["key"] == DEPTH_LAW)
    assert spec["counts_when"] == "corrects_depth"


def test_a_non_correcting_row_does_not_deny_first_place(root, capsys) -> None:
    """The rival posts ~0 on the depth law because its correction IS the depth law. With
    `corrects_depth: false` that cell no longer denies CANDI a strict first place."""
    mine = _good()
    mine[DEPTH_LAW] = 0.1489                       # our measured deviation
    rival = {m["key"]: 0.5 for m in ICC_SPECS}     # worse than us on all the rest
    rival[DEPTH_LAW] = 0.0004                      # ~0 by construction
    rival_row = icc_row(rival)
    rival_row["capabilities"] = {"corrects_depth": False}
    add(root, "icc.p256", icc_row(mine), "miniCANDI")
    add(root, "icc.p256", rival_row, "ChromImpute")

    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI", "--strict")
    assert (code, out[0]) == (0, "1")
    # 11 headline metrics, the depth law not compared: we lead on the other 10
    assert out[1].startswith("leads 10 of 10 headline metrics")

    view = _compile(root)
    ranks = {r["id"]: r["metric_ranks"] for r in view["rows"]}
    assert DEPTH_LAW not in ranks["ChromImpute@v1"]   # reported, not ranked
    assert ranks["miniCANDI@v1"][DEPTH_LAW] == [1, 1]  # the only row ranked on it
    # the cell is still reported on the rival row
    rival_out = next(r for r in view["rows"] if r["id"] == "ChromImpute@v1")
    assert rival_out["metrics"][DEPTH_LAW]["mean"] == pytest.approx(0.0004)
    assert rival_out["capabilities"] == {"corrects_depth": False}


def test_among_two_correcting_rows_the_measure_still_gates(root, capsys) -> None:
    """Both rows declare `corrects_depth: true`, so the depth law gates exactly as it does today:
    losing it by more than the floor (2 x 0.01 = 0.02) costs a strict first place."""
    assert next(m for m in ICC_SPECS if m["key"] == DEPTH_LAW)["counts_when"] == "corrects_depth"
    mine = _good()
    mine[DEPTH_LAW] = 0.9                          # lower is better: now worse than 0.5 by 0.4
    mine_row = icc_row(mine)
    mine_row["capabilities"] = {"corrects_depth": True}
    other = icc_row(0.5)
    other["capabilities"] = {"corrects_depth": True}
    add(root, "icc.p256", mine_row, "miniCANDI")
    add(root, "icc.p256", other, "Average")

    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI")
    assert (code, out[0]) == (0, "1")              # composite rank 1 ...
    code, out = position(root, capsys, "--board", "icc.p256", "--method", "miniCANDI", "--strict")
    assert (code, out[0]) == (1, "2")              # ... but not strictly first
    assert out[1].startswith("leads 10 of 11 headline metrics")

    view = _compile(root)
    ranks = {r["id"]: r["metric_ranks"] for r in view["rows"]}
    assert ranks["miniCANDI@v1"][DEPTH_LAW] == [2, 2]
    assert ranks["Average@v1"][DEPTH_LAW] == [1, 1]


def test_a_row_with_no_capability_flag_keeps_todays_behaviour(root) -> None:
    """The same two rows, the rival once with no `capabilities` block and once declaring
    `corrects_depth: false`. With no block the depth law still ranks the rival first on that
    metric and still pulls our correction axis down; the two composites therefore differ."""
    mine = _good()
    mine[DEPTH_LAW] = 0.1489
    rival = {m["key"]: 0.5 for m in ICC_SPECS}
    rival[DEPTH_LAW] = 0.0004

    add(root, "icc.p256", icc_row(mine), "miniCANDI")
    add(root, "icc.p256", icc_row(rival), "ChromImpute")
    no_flag = _compile(root)
    ours = next(r for r in no_flag["rows"] if r["id"] == "miniCANDI@v1")
    theirs = next(r for r in no_flag["rows"] if r["id"] == "ChromImpute@v1")

    # today's arithmetic, unchanged: 4 correction-axis headline metrics, we win 3 and lose the
    # depth law, so our correction subscore is (1 + 1 + 1 + 2) / 4 = 1.25
    assert ours["metric_ranks"][DEPTH_LAW] == [2, 2]
    assert theirs["metric_ranks"][DEPTH_LAW] == [1, 1]
    assert ours["axis_subscores"]["correction"] == [1.25, 1.25]
    assert "capabilities" not in ours and "capabilities" not in theirs

    # now the same rival, declaring it cannot correct
    flagged = icc_row(rival)
    flagged["capabilities"] = {"corrects_depth": False}
    add(root, "icc.p256", flagged, "ChromImpute", "v1", "--force")
    with_flag = _compile(root)
    ours2 = next(r for r in with_flag["rows"] if r["id"] == "miniCANDI@v1")
    assert ours2["axis_subscores"]["correction"] == [1.0, 1.0]
    assert ours2["composite"] != ours["composite"]


def test_a_capability_no_metric_names_is_refused(root) -> None:
    bad = icc_row(0.5)
    bad["capabilities"] = {"corrects_the_weather": False}
    with pytest.raises(SystemExit, match="counts_when"):
        add(root, "icc.p256", bad, "miniCANDI")
    worse = icc_row(0.5)
    worse["capabilities"] = {"corrects_depth": "no"}
    with pytest.raises(SystemExit, match="dict of booleans"):
        add(root, "icc.p256", worse, "miniCANDI")


def test_check_still_passes_on_the_committed_rows() -> None:
    """Every committed row predates the mechanism and declares nothing, so `check` stays green."""
    assert lb.main(["check"]) == 0
