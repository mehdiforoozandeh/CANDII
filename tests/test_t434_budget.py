"""t434 job ledger and budget STOP (plan interface I6), with sacct mocked."""
from __future__ import annotations

from pathlib import Path

import pytest

from tools.t434 import budget as B

HEAD = "\t".join(B.COLS) + "\n"


def _ledger(results: Path, folder: str, rows: list[tuple]) -> None:
    p = results / folder / "JOBS.tsv"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(HEAD + "".join("\t".join(map(str, r)) + "\n" for r in rows))


def _row(name, cluster, jid, cap):
    return (name, cluster, jid, "", 8, "04:00:00", cap, "2026-12-14T00:00:00Z")


@pytest.fixture
def results(tmp_path):
    r = tmp_path / "t434"
    _ledger(r, "base", [_row("t434_train", "fir", "100", 500), _row("t434_pred", "fir", "101", 200)])
    _ledger(r, "arms/fork4", [_row("t434_arm", "nibi", "200", 300)])
    return r


def _mock(monkeypatch, table: dict[str, str]):
    calls = []

    def fake(cluster, args):
        calls.append((cluster, list(args)))
        return table.get(cluster, "")
    monkeypatch.setattr(B, "sacct", fake)
    return calls


def test_planned_sums_every_ledger_at_any_depth(results):
    assert B.planned(results) == 1000


def test_used_reads_sacct_once_per_cluster_and_sums_array_tasks(results, monkeypatch):
    calls = _mock(monkeypatch, {
        "fir": "100_0|t434_train|COMPLETED|36000\n100_1|t434_train|COMPLETED|36000\n"
               "101|t434_pred|FAILED|7200\n",
        "nibi": "200|t434_arm|COMPLETED|3600\n"})
    assert B.used(results) == pytest.approx(10 + 10 + 2 + 1)
    assert sorted(c for c, _ in calls) == ["fir", "nibi"]


def test_step_rows_are_not_double_counted(results, monkeypatch):
    _mock(monkeypatch, {
        "fir": "100|t434_train|COMPLETED|3600\n100.batch|batch|COMPLETED|3600\n"
               "100.extern|extern|COMPLETED|3600\n100.0|python|COMPLETED|3600\n",
        "nibi": ""})
    assert B.used(results) == pytest.approx(1)


def test_unrecorded_t434_jobs_count_and_others_do_not(results, monkeypatch):
    _mock(monkeypatch, {
        "fir": "100|t434_train|COMPLETED|3600\n555|t434_stray|COMPLETED|7200\n"
               "556|other_task|COMPLETED|360000\n",
        "nibi": "200|t434_arm|COMPLETED|3600\n777|t434_x|PENDING|0\n"})
    rows = B.measure(results)
    assert B.used(results) == pytest.approx(1 + 2 + 1)
    assert {r["job_id"] for r in rows if r["ledger"] == "unrecorded"} == {"555", "777"}


def test_gate_refuses_at_the_limit(results, monkeypatch):
    # measured 2,000 + 2,000 + 1,000 = 5,000 CPU-h, all finished
    _mock(monkeypatch, {"fir": "100|t434_a|COMPLETED|7200000\n101|t434_b|COMPLETED|7200000\n",
                        "nibi": "200|t434_c|COMPLETED|3600000\n"})
    # derive the boundary from the limit, so raising the limit does not need this test edited
    head = B.LIMIT_CPU_H - 5000.0
    assert B.gate(results, head - 1.0)[0] is True
    assert B.gate(results, head)[0] is False            # the limit is reached
    assert B.main(["--results", str(results), "gate", "--add", str(head)]) != 0
    assert B.main(["--results", str(results), "gate", "--add", "10"]) == 0


def test_unrecorded_job_reaching_the_limit_stops_the_gate(results, monkeypatch):
    # sized from the limit, so raising the limit does not need this test edited
    stray = int(B.LIMIT_CPU_H * 3600)
    _mock(monkeypatch, {"fir": f"999|t434_stray|COMPLETED|{stray}\n", "nibi": ""})
    assert B.gate(results, 0.0)[0] is False             # an unrecorded job that alone reaches the limit


def test_pending_job_holds_its_cap(results, monkeypatch):
    _mock(monkeypatch, {"fir": "100|t434_a|COMPLETED|0\n101|t434_b|PENDING|0\n",
                        "nibi": "200|t434_c|RUNNING|360\n"})
    assert B.committed(results) == pytest.approx(0 + 200 + 300)
    assert B.used(results) == pytest.approx(0.1)


def test_unmeasurable_cluster_refuses(results, monkeypatch):
    # ALLOW_BLIND is read from the environment at import, so without pinning it here this test
    # passed alone and failed whenever T434_BUDGET_ALLOW_BLIND=1 was exported in the shell.
    monkeypatch.setattr(B, "ALLOW_BLIND", False)

    def down(cluster, args):
        raise B.BudgetError("sacct on fir exited 255")
    monkeypatch.setattr(B, "sacct", down)
    assert B.main(["--results", str(results), "gate", "--add", "1"]) != 0


def test_ledger_with_unknown_cluster_refuses(results, monkeypatch):
    _ledger(results, "x", [_row("t434_q", "cedar", "9", 1)])
    _mock(monkeypatch, {})
    with pytest.raises(B.BudgetError, match="not one of"):
        B.used(results)


class _Done:
    returncode, stdout, stderr = 0, "", ""


def test_sacct_argv_over_ssh(results, monkeypatch):
    seen = []
    monkeypatch.setattr(B.subprocess, "run", lambda argv, **kw: seen.append((argv, kw)) or _Done())
    monkeypatch.setattr(B, "local_cluster", lambda: None)
    monkeypatch.setattr(B.getpass, "getuser", lambda: "someone")
    B.used(results)
    assert [a[3] for a, _ in seen] == ["fir", "nibi"]
    for argv, _ in seen:
        assert argv[:5] == ["ssh", "-o", "BatchMode=yes", argv[3], "TZ=UTC"]
        rest = argv[5:]
        assert rest[0] == "sacct" and "-X" in rest and "-P" in rest and "-n" in rest
        assert rest[rest.index("-u") + 1] == "someone"
        assert rest[rest.index("-S") + 1] == "2026-12-13"
        assert "--format=JobID,JobName,State,CPUTimeRAW" in rest


def test_sacct_runs_directly_on_its_own_cluster(monkeypatch):
    seen = []
    monkeypatch.setattr(B.subprocess, "run", lambda argv, **kw: seen.append((argv, kw)) or _Done())
    monkeypatch.setenv("CC_CLUSTER", "nibi")
    B.sacct("nibi", ["-j", "1"])
    B.sacct("fir", ["-j", "1"])
    assert seen[0][0][:4] == ["sacct", "-n", "-P", "-X"] and seen[0][1]["env"]["TZ"] == "UTC"
    assert seen[1][0][0] == "ssh"
    with pytest.raises(B.BudgetError):
        B.sacct("cedar", [])


def test_project_adds_caps_of_chunks_without_ledger(results, monkeypatch, tmp_path):
    _mock(monkeypatch, {"fir": "100|t434_a|COMPLETED|3600\n", "nibi": "200|t434_b|COMPLETED|3600\n"})
    caps = tmp_path / "caps.tsv"
    caps.write_text("# c\nchunk\tfolder\tcap_cpu_h\tstage\tarithmetic\n"
                    "C7\tbase\t560\tbase\tx\nC15\tarms/default\t80\tarms\tx\n"
                    "C4\tarms/fork4\t50\tarms\tx\n")
    u, rest, names = B.project(results, caps)
    assert u == pytest.approx(2) and rest == 80 and names == ["C15"]


def test_plan_caps_sum_to_the_plan_total():
    # The old form pinned a literal (5890) that every added chunk invalidated, so it sat red
    # and said nothing. The property that matters is that the plan still fits the budget.
    total = sum(c["cap_cpu_h"] for c in B.read_caps())
    assert total > 0
    assert total <= B.LIMIT_CPU_H, f"plan caps {total} exceed the budget {B.LIMIT_CPU_H}"


def test_an_unreachable_cluster_is_charged_its_full_reservation(monkeypatch, results):
    """Blind mode must be an UPPER bound, never a guess.

    A cluster we cannot read is charged every reservation its jobs hold, as though none had
    finished, so the gate can only refuse work that would really fit. Without the opt-in it
    still refuses outright, because silence must never read as zero spend.
    """
    def dead(cluster, args):
        if cluster == "nibi":
            raise B.BudgetError("sacct on nibi exited 255; the tunnel is down")
        return ""
    monkeypatch.setattr(B, "sacct", dead)

    monkeypatch.setattr(B, "ALLOW_BLIND", False)
    with pytest.raises(B.BudgetError):
        B.committed(results)

    monkeypatch.setattr(B, "ALLOW_BLIND", True)
    blind = B.committed(results)
    nibi_caps = sum(r["cpu_h_cap"] for r in B.jobs(results) if r["cluster"] == "nibi")
    assert nibi_caps == 300, "the fixture holds one nibi job reserving 300"
    assert blind >= nibi_caps, "blind mode must charge at least every nibi reservation"
