"""t434 registration gate (plan interface I5) and the runall tree of cruxvault/results/t434."""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

from tools.t434 import prereg as P

ROOT = Path(__file__).resolve().parent.parent
R = ROOT / "cruxvault/results/t434"
RECIPE = "a" * 64
JOB_HEAD = "name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n"


def git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True,
                          text=True).stdout


@pytest.fixture
def repo(tmp_path, monkeypatch):
    for k in ("AUTHOR", "COMMITTER"):
        monkeypatch.setenv(f"GIT_{k}_NAME", "t")
        monkeypatch.setenv(f"GIT_{k}_EMAIL", "t@example.invalid")
    origin = tmp_path / "origin.git"
    subprocess.run(["git", "init", "-q", "--bare", str(origin)], check=True)
    work = tmp_path / "work"
    subprocess.run(["git", "init", "-q", "-b", P.BRANCH, str(work)], check=True)
    git(work, "remote", "add", "origin", str(origin))
    (work / P.LOOKS_REL).parent.mkdir(parents=True)
    (work / P.PREREG_REL).write_text("# registry\n")
    (work / P.LOOKS_REL).write_text("\t".join(P.COLS) + "\n")
    git(work, "add", ".")
    git(work, "commit", "-q", "-m", "init")
    git(work, "push", "-q", "origin", P.BRANCH)
    return work


def _register(repo: Path, look: str = "blind1_moesm2") -> None:
    P.register(repo, look, "moesm2", "entry", RECIPE, "t406 truth-matched 11 of 26", "position")


def _jobs(repo: Path, rows: list[str]) -> None:
    p = repo / P.RESULTS_REL / "blind1" / "JOBS.tsv"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(JOB_HEAD + "".join(r + "\n" for r in rows))


def test_gate_refuses_unregistered_look(repo):
    assert P.main(["--repo", str(repo), "gate", "--look", "nope"]) != 0


def test_gate_refuses_unpushed_then_opens_after_push(repo):
    _register(repo)
    assert P.main(["--repo", str(repo), "gate", "--look", "blind1_moesm2"]) != 0
    git(repo, "push", "-q", "origin", P.BRANCH)
    assert P.main(["--repo", str(repo), "gate", "--look", "blind1_moesm2"]) == 0


def test_gate_refuses_when_registration_is_only_local_after_push_of_older_commit(repo):
    git(repo, "push", "-q", "origin", P.BRANCH)
    _register(repo, "blind1_moesm4")
    with pytest.raises(P.PreregError, match="not on origin"):
        P.gate(repo, "blind1_moesm4")


def test_register_refuses_duplicate(repo):
    _register(repo)
    with pytest.raises(P.PreregError, match="already registered"):
        _register(repo)


def test_check_fails_when_job_submitted_before_registration(repo):
    _register(repo)
    git(repo, "push", "-q", "origin", P.BRANCH)
    P.update(repo, "blind1_moesm2", "nibi:111", None, "submitted", "auto")
    _jobs(repo, ["t434_blind\tnibi\t111\t\t8\t01:00:00\t10\t2000-01-01T00:00:00Z"])
    problems = P.check(repo)
    assert any("not after its registration commit" in p for p in problems)
    assert P.main(["--repo", str(repo), "check"]) == 1


def test_check_passes_when_jobs_follow_registration(repo):
    _register(repo)
    git(repo, "push", "-q", "origin", P.BRANCH)
    P.update(repo, "blind1_moesm2", "nibi:111", None, "submitted", None)
    _jobs(repo, ["t434_blind\tnibi\t111\t\t8\t01:00:00\t10\t2100-01-01T00:00:00Z"])
    assert P.check(repo) == []
    assert P.count(repo) == 1


def test_check_fails_on_job_missing_from_every_ledger(repo):
    _register(repo)
    git(repo, "push", "-q", "origin", P.BRANCH)
    P.update(repo, "blind1_moesm2", "nibi:222", None, "submitted", None)
    assert any("in no JOBS.tsv" in p for p in P.check(repo))


def test_status_cannot_go_back(repo):
    _register(repo)
    P.update(repo, "blind1_moesm2", None, None, "reported", None)
    with pytest.raises(P.PreregError):
        P.update(repo, "blind1_moesm2", None, None, "submitted", None)


def test_seeded_looks_are_the_t406_blind_looks():
    rows = P.read_looks(ROOT)
    assert len(rows) == 6 and all(r["prereg_commit"] == "legacy" for r in rows)
    assert P.count(ROOT) == 6
    assert P.check(ROOT, fetch=False) == []
    for r in rows:
        board = (ROOT / r["result_path"]).read_text().splitlines()
        hit = [ln.split("\t") for ln in board if ln.startswith(f"{r['board']}\tall_published\t")]
        assert len(hit) == 1, r["look_id"]
    pos = {r["look_id"]: next(ln.split("\t")[2] for ln in (ROOT / r["result_path"]).read_text()
                              .splitlines() if ln.startswith(f"{r['board']}\tall_published\t"))
           for r in rows}
    assert pos == {"t406_fair_moesm2": "16", "t406_fair_moesm4": "15",
                   "t406_fair_shrink_moesm2": "16", "t406_fair_shrink_moesm4": "15",
                   "t406_truthmatched_moesm2": "11", "t406_truthmatched_moesm4": "9"}


def test_runall_reaches_a_script_two_levels_down(tmp_path):
    top = tmp_path / "t434"
    for rel in ("runall.sh", "arms/runall.sh", "rivals/runall.sh", "MANIFEST.tsv"):
        (top / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(R / rel, top / rel)
    for sub in ("arms/fork4", "rivals/avocado"):
        (top / sub).mkdir(parents=True)
        (top / sub / "runall.sh").write_text('#!/bin/bash\ntouch "$(dirname "$0")/REACHED"\n')
    out = subprocess.run(["bash", str(top / "runall.sh")], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert (top / "arms/fork4/REACHED").exists() and (top / "rivals/avocado/REACHED").exists()


def test_runall_fails_on_manifest_mismatch(tmp_path):
    top = tmp_path / "t434"
    top.mkdir()
    shutil.copy(R / "runall.sh", top / "runall.sh")
    (top / "x.tsv").write_text("a\n")
    (top / "MANIFEST.tsv").write_text("path\tbytes\tsha256\twhere\nx.tsv\t2\t" + "0" * 64 + "\tgit\n")
    out = subprocess.run(["bash", str(top / "runall.sh")], capture_output=True, text=True)
    assert out.returncode == 1 and "MISMATCH x.tsv" in out.stdout
