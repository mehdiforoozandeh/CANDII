"""t434 registration gate (plan interface I5) and the runall tree of cruxvault/results/t434."""
from __future__ import annotations

import datetime as dt
import shutil
import subprocess
from pathlib import Path

import pytest

from tools.t434 import budget as B
from tools.t434 import prereg as P

ROOT = Path(__file__).resolve().parent.parent
R = ROOT / "cruxvault/results/t434"
RECIPE = "a" * 64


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


def _register(repo: Path, look: str = "blind1_moesm2", now: dt.datetime | None = None) -> None:
    P.register(repo, look, "moesm2", "entry", RECIPE, "t406 truth-matched 11 of 26", "position",
               now=now)


def _sacct(monkeypatch, submits: dict[str, str]):
    """Mock sacct: job id -> Submit (UTC). Adds .batch/.extern step rows that must be ignored."""
    calls = []

    def fake(cluster, args):
        calls.append((cluster, list(args)))
        lines = []
        for jid, t in submits.items():
            lines += [f"{jid}|{t}", f"{jid}.batch|1999-01-01T00:00:00", f"{jid}.extern|1999-01-01T00:00:00"]
        return "\n".join(lines) + "\n"
    monkeypatch.setattr(B, "sacct", fake)
    return calls


def _row(repo: Path, look: str) -> dict:
    return next(r for r in P.read_looks(repo) if r["look_id"] == look)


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


def test_gate_writes_gate_open_once(repo):
    _register(repo)
    git(repo, "push", "-q", "origin", P.BRANCH)
    t0 = dt.datetime(2030, 1, 1, tzinfo=dt.timezone.utc)
    P.gate(repo, "blind1_moesm2", now=t0)
    P.gate(repo, "blind1_moesm2", now=t0 + dt.timedelta(days=1))
    assert _row(repo, "blind1_moesm2")["gate_open_utc"] == "2030-01-01T00:00:00Z"


def test_check_fails_when_submit_precedes_gate_open_even_if_after_date_utc(repo, monkeypatch):
    # registered (date_utc) in 2001; commit and gate are now; Submit in 2010 lies between
    _register(repo, now=dt.datetime(2001, 1, 1, tzinfo=dt.timezone.utc))
    git(repo, "push", "-q", "origin", P.BRANCH)
    P.gate(repo, "blind1_moesm2")
    P.update(repo, "blind1_moesm2", "nibi:111", None, "submitted", "auto")
    calls = _sacct(monkeypatch, {"111": "2010-01-01T00:00:00"})
    problems = P.check(repo)
    assert any("precedes gate open" in p for p in problems), problems
    assert calls and calls[0][0] == "nibi" and "-j" in calls[0][1] and "111" in calls[0][1]
    assert any(a.startswith("--format=") and "Submit" in a for a in calls[0][1])
    assert P.main(["--repo", str(repo), "check"]) == 1


def test_check_passes_when_jobs_follow_gate_open(repo, monkeypatch):
    _register(repo)
    git(repo, "push", "-q", "origin", P.BRANCH)
    P.gate(repo, "blind1_moesm2")
    P.update(repo, "blind1_moesm2", "nibi:111", None, "submitted", None)
    _sacct(monkeypatch, {"111": "2100-01-01T00:00:00"})
    assert P.check(repo) == []
    assert P.count(repo) == 1


def test_check_fails_when_gate_open_precedes_registration_commit(repo, monkeypatch):
    _register(repo)
    git(repo, "push", "-q", "origin", P.BRANCH)
    P.gate(repo, "blind1_moesm2", now=dt.datetime(2000, 1, 1, tzinfo=dt.timezone.utc))
    P.update(repo, "blind1_moesm2", "nibi:111", None, "submitted", None)
    _sacct(monkeypatch, {"111": "2100-01-01T00:00:00"})
    assert any("precedes the push" in p for p in P.check(repo))


def test_check_fails_on_job_without_sacct_record(repo, monkeypatch):
    _register(repo)
    git(repo, "push", "-q", "origin", P.BRANCH)
    P.gate(repo, "blind1_moesm2")
    P.update(repo, "blind1_moesm2", "nibi:222", None, "submitted", None)
    _sacct(monkeypatch, {})
    assert any("no sacct record" in p for p in P.check(repo))


def test_update_refuses_a_commit_that_does_not_add_the_marker(repo):
    _register(repo)
    git(repo, "push", "-q", "origin", P.BRANCH)
    init = git(repo, "rev-list", "--max-parents=0", "HEAD").strip()
    with pytest.raises(P.PreregError, match="does not add"):
        P.update(repo, "blind1_moesm2", None, None, None, init)
    P.update(repo, "blind1_moesm2", None, None, None, "auto")
    assert _row(repo, "blind1_moesm2")["prereg_commit"] == git(repo, "rev-parse", "HEAD").strip()


def test_update_refuses_an_unpushed_registration_commit(repo):
    _register(repo)
    with pytest.raises(P.PreregError, match="not on origin"):
        P.update(repo, "blind1_moesm2", None, None, None, "auto")


def test_status_cannot_go_back(repo):
    _register(repo)
    P.update(repo, "blind1_moesm2", None, None, "reported", None)
    with pytest.raises(P.PreregError):
        P.update(repo, "blind1_moesm2", None, None, "submitted", None)


def test_seeded_looks_are_every_earlier_blind_look():
    rows = P.read_looks(ROOT)
    # The frozen seed is the 30 legacy looks. Later work registers further looks, so pinning the
    # total made every legitimate registration a failure. What must hold is that the seed is
    # intact and that NO new look can claim "legacy", which is the integrity the seed protects.
    legacy = [r for r in rows if r["prereg_commit"] == "legacy"]
    assert len(legacy) == 30, f"the legacy seed is {len(legacy)} looks, not 30"
    assert P.count(ROOT) >= 30
    assert P.check(ROOT, fetch=False) == []
    pos = {}
    for r in legacy:
        hit = [ln.split("\t")[2] for ln in (ROOT / r["result_path"]).read_text().splitlines()
               if ln.startswith(f"{r['board']}\tall_published\t")]
        assert len(hit) == 1, r["look_id"]
        pos[r["look_id"]] = hit[0]
    assert pos["t399_t401_seed0_cap50M_moesm2"] == pos["t399_t401_seed0_cap50M_moesm4"] == "17"
    assert (pos["t399_floor_moesm2"], pos["t404_floor_cap50M_moesm2"]) == ("17", "1")
    assert (pos["t399_floor_moesm4"], pos["t404_floor_cap50M_moesm4"]) == ("2", "1")
    assert (pos["t406_truthmatched_moesm2"], pos["t406_truthmatched_moesm4"]) == ("11", "9")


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
