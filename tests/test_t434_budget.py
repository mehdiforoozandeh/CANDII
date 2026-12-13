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

    def fake(cluster, ids):
        calls.append((cluster, tuple(ids)))
        return table[cluster]
    monkeypatch.setattr(B, "run_sacct", fake)
    return calls


def test_planned_sums_every_ledger_at_any_depth(results):
    assert B.planned(results) == 1000


def test_used_reads_sacct_once_per_cluster_and_sums_array_tasks(results, monkeypatch):
    calls = _mock(monkeypatch, {
        "fir": "100_0|COMPLETED|36000\n100_1|COMPLETED|36000\n101|FAILED|7200\n",
        "nibi": "200|COMPLETED|3600\n"})
    assert B.used(results) == pytest.approx(10 + 10 + 2 + 1)
    assert sorted(c for c, _ in calls) == ["fir", "nibi"]


def test_gate_refuses_at_the_limit(results, monkeypatch):
    # measured 2,000 + 2,000 + 1,000 = 5,000 CPU-h, all finished
    _mock(monkeypatch, {"fir": "100|COMPLETED|7200000\n101|COMPLETED|7200000\n",
                        "nibi": "200|COMPLETED|3600000\n"})
    assert B.gate(results, 999.0)[0] is True
    assert B.gate(results, 1000.0)[0] is False          # 6,000 reached
    assert B.main(["--results", str(results), "gate", "--add", "1000"]) != 0
    assert B.main(["--results", str(results), "gate", "--add", "10"]) == 0


def test_pending_job_holds_its_cap(results, monkeypatch):
    _mock(monkeypatch, {"fir": "100|COMPLETED|0\n101|PENDING|0\n", "nibi": "200|RUNNING|360\n"})
    assert B.committed(results) == pytest.approx(0 + 200 + 300)
    assert B.used(results) == pytest.approx(0.1)


def test_unmeasurable_cluster_refuses(results, monkeypatch):
    def down(cluster, ids):
        raise B.BudgetError("sacct on fir exited 255")
    monkeypatch.setattr(B, "run_sacct", down)
    assert B.main(["--results", str(results), "gate", "--add", "1"]) != 0


def test_project_adds_caps_of_chunks_without_ledger(results, monkeypatch, tmp_path):
    _mock(monkeypatch, {"fir": "100|COMPLETED|3600\n", "nibi": "200|COMPLETED|3600\n"})
    caps = tmp_path / "caps.tsv"
    caps.write_text("# c\nchunk\tfolder\tcap_cpu_h\tstage\tarithmetic\n"
                    "C7\tbase\t560\tbase\tx\nC15\tarms/default\t80\tarms\tx\n"
                    "C4\tarms/fork4\t50\tarms\tx\n")
    u, rest, names = B.project(results, caps)
    assert u == pytest.approx(2) and rest == 80 and names == ["C15"]


def test_plan_caps_sum_to_the_plan_total():
    assert sum(c["cap_cpu_h"] for c in B.read_caps()) == 5890
