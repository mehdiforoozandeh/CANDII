"""t434 C23: blind entry 1 runs only after its registration (slurm/t434/submit_blind.sh,
cruxvault/results/t434/blind1/order.py), and the look check works on a compute node through the
gate stamp (tools/t434/core.py stamp, check_look, read_stamp).

The submitter is run in a sandbox copy of the repository with a bare git origin and stub `ssh` and
`rsync` that only log their calls: a refusal must come before any ssh call."""
from __future__ import annotations

import datetime as dt
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.t434 import core as CORE  # noqa: E402
from tools.t434 import prereg as PR  # noqa: E402

LOOKS = ("blind1_moesm2", "blind1_moesm4")
COPY = ("slurm/t434/submit_blind.sh", "tools/t434/__init__.py", "tools/t434/prereg.py",
        "tools/t434/budget.py", "tools/t434/budget_caps.tsv", "tools/t434/core.py",
        "cruxvault/results/t434/blind1/order.py", "cruxvault/results/t434/blind1/targets.tsv",
        "cruxvault/results/t434/recipe/recipe_v1.json")
LEDGER_HEAD = "name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n"


def git(repo, *a, check=True):
    return subprocess.run(["git", "-C", str(repo), *a], check=check, capture_output=True, text=True)


@pytest.fixture
def box(tmp_path):
    """A sandbox repo on the umbrella branch, pushed to a bare origin, no look registered."""
    origin, repo = tmp_path / "origin.git", tmp_path / "repo"
    subprocess.run(["git", "init", "-q", "--bare", str(origin)], check=True)
    subprocess.run(["git", "init", "-q", "-b", PR.BRANCH, str(repo)], check=True)
    git(repo, "config", "user.email", "t@t")
    git(repo, "config", "user.name", "t")
    git(repo, "remote", "add", "origin", str(origin))
    for rel in COPY:
        (repo / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / rel, repo / rel)
    (repo / PR.PREREG_REL).parent.mkdir(parents=True, exist_ok=True)
    (repo / PR.PREREG_REL).write_text("# Registrations\n")
    PR.write_looks(repo, [])
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "base")
    git(repo, "push", "-q", "origin", PR.BRANCH)
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    log = tmp_path / "ssh.log"
    for tool in ("ssh", "rsync"):     # log the call; `test` and anything else fail, nothing runs
        (bin_ / tool).write_text(f"#!/bin/bash\necho \"{tool} $*\" >> {log}\nexit 1\n")
        (bin_ / tool).chmod(0o755)
    env = {**os.environ, "PATH": f"{bin_}:{os.environ['PATH']}", "PY": sys.executable}
    env.pop("DRY_RUN", None)
    return {"repo": repo, "log": log, "env": env}


def run(box, *args, **extra):
    return subprocess.run(["bash", str(box["repo"] / "slurm/t434/submit_blind.sh"), "blind1", *args],
                          capture_output=True, text=True, env={**box["env"], **extra})


def register(box, recipe=None, push=True):
    repo = box["repo"]
    rec = recipe or str(repo / "cruxvault/results/t434/recipe/recipe_v1.json")
    for look in LOOKS:
        PR.register(repo, look, "eic.challenge", "recipe v1", rec, "11 of 26", "reported either way")
    if push:
        git(repo, "push", "-q", "origin", PR.BRANCH)


def commit_time(box) -> dt.datetime:
    t = int(git(box["repo"], "show", "-s", "--format=%ct", "HEAD").stdout.strip())
    return dt.datetime.fromtimestamp(t, dt.timezone.utc)


def ledger(box, rows):
    p = box["repo"] / "cruxvault/results/t434/blind1/JOBS.tsv"
    p.write_text(LEDGER_HEAD + "".join(
        f"{n}\t{c}\t{j}\t\t2\t1:00:00\t2\t{t.strftime('%Y-%m-%dT%H:%M:%SZ')}\n" for n, c, j, t in rows))


BLIND_MODES = ("probe", "cores", "mean", "blend", "entry", "collect")


@pytest.mark.parametrize("mode", BLIND_MODES + ("gate", "stamp"))
def test_refused_when_the_registration_commit_is_missing(box, mode):
    p = run(box, mode)
    assert p.returncode == 2, p.stdout + p.stderr
    assert "registration commit missing" in p.stderr and "blind1_moesm4" in p.stderr
    assert not box["log"].exists(), "a refusal must come before any ssh call"
    assert PR.read_looks(box["repo"]) == []                     # nothing written, no gate opened


@pytest.mark.parametrize("mode", BLIND_MODES)
def test_refused_when_the_registration_is_unpushed(box, mode):
    register(box, push=False)
    p = run(box, mode)
    assert p.returncode == 2
    assert "registration unpushed" in p.stderr and "push it first" in p.stderr
    assert not box["log"].exists()
    assert all(r["gate_open_utc"] == "" for r in PR.read_looks(box["repo"]))


@pytest.mark.parametrize("mode", BLIND_MODES)
def test_refused_when_the_registration_is_newer_than_the_job_ledger(box, mode):
    register(box)
    t = commit_time(box)
    ledger(box, [("t434_b1_ridge", "fir", "1", t - dt.timedelta(hours=5)),     # exempt: no blind row
                 ("t434_core_base_mm_nd_trainval_blindavg_s0_blind_probe", "nibi", "7",
                  t - dt.timedelta(minutes=1))])
    p = run(box, mode)
    assert p.returncode == 2
    assert "newer than the job ledger" in p.stderr and "nibi:7" in p.stderr
    assert "t434_b1_ridge" not in p.stderr
    assert not box["log"].exists()


def test_refused_when_the_look_registers_another_recipe(box, tmp_path):
    other = tmp_path / "recipe_v2.json"
    other.write_text("{}\n")
    register(box, recipe=str(other))
    p = run(box, "probe")
    assert p.returncode == 2 and "registers recipe" in p.stderr
    assert not box["log"].exists()


def test_passes_once_registered_pushed_and_older_than_the_ledger(box):
    register(box)
    t = commit_time(box)
    ledger(box, [("t434_b1_ridge", "fir", "1", t - dt.timedelta(hours=5)),
                 ("t434_core_base_mm_nd_trainval_blindavg_s0_blind_probe", "nibi", "7",
                  t + dt.timedelta(minutes=5))])
    p = run(box, "order")
    assert p.returncode == 0, p.stdout + p.stderr
    assert [ln.split()[1] for ln in p.stdout.splitlines() if ln.startswith("ok ")] == list(LOOKS)
    # a blind mode now passes the order check and goes on to ask Nibi for the gate stamps
    p = run(box, "blend")
    assert p.returncode == 2 and "no gate stamp" in p.stderr
    assert "ssh -o BatchMode=yes nibi test -s /scratch/mforooz/t434/gate/blind1_moesm2.json" \
        in box["log"].read_text()


def test_dry_run_plan_submits_nothing_and_reports_the_refusal(box):
    p = run(box, DRY_RUN="1")
    assert p.returncode == 0, p.stderr
    assert "order: REFUSED" in p.stdout and "would: budget gate" in p.stdout
    assert not box["log"].exists()
    assert not (box["repo"] / "cruxvault/results/t434/blind1/JOBS.tsv").exists()


def test_gate_mode_opens_both_gates_after_the_push(box):
    register(box)
    p = run(box, "gate")
    assert p.returncode == 0, p.stderr
    rows = PR.read_looks(box["repo"])
    assert [r["gate_open_utc"] != "" for r in rows] == [True, True]
    assert not box["log"].exists()


# ---------------------------------------------------------------------------- gate stamp
def gated(box):
    """Both looks registered, gates open, LOOKS.tsv with the gate rows pushed."""
    register(box)
    for look in LOOKS:
        PR.gate(box["repo"], look)
    git(box["repo"], "commit", "-q", "-am", "gates")
    git(box["repo"], "push", "-q", "origin", PR.BRANCH)
    return box["repo"]


def test_stamp_replaces_the_git_check_on_a_node_without_origin(box, tmp_path, monkeypatch):
    repo = gated(box)
    gate_dir = tmp_path / "gate"
    monkeypatch.setenv(CORE.GATE_DIR_ENV, str(gate_dir))
    d = CORE.write_stamp(LOOKS[0], CORE.stamp_path(LOOKS[0]), repo)
    assert d["row"]["status"] == "registered" and len(d["registration_commit"]) == 40
    node = tmp_path / "kit"                 # a kit copy: no .git, a stale LOOKS.tsv
    (node / PR.LOOKS_REL).parent.mkdir(parents=True)
    PR.write_looks(node, [])
    assert CORE.check_look(LOOKS[0], node, fetch=True)["look_id"] == LOOKS[0]
    with pytest.raises(CORE.CoreRefused):   # no stamp for the other look: the git check, no origin
        CORE.check_look(LOOKS[1], node)
    p = subprocess.run([sys.executable, "-m", "tools.t434.core", "check-look", "--look", LOOKS[0]],
                       cwd=ROOT, capture_output=True, text=True,
                       env={**os.environ, CORE.GATE_DIR_ENV: str(gate_dir)})
    assert p.returncode == 0 and "accepted" in p.stdout, p.stderr


def test_stamp_is_refused_before_the_gate_row_is_on_origin(box, tmp_path):
    repo = box["repo"]
    register(box)
    PR.gate(repo, LOOKS[0])                 # gate open locally, LOOKS.tsv not pushed
    with pytest.raises(CORE.CoreRefused, match="not on origin"):
        CORE.write_stamp(LOOKS[0], tmp_path / "s.json", repo)
    assert not (tmp_path / "s.json").exists()


@pytest.mark.parametrize("tamper,match", [
    (lambda d: d["row"].update(status="submitted"), "sha256"),
    (lambda d: d.update(look_id="blind1_moesm4"), "sha256"),
    (lambda d: d.pop("verified_on"), "keys"),
])
def test_a_tampered_stamp_is_refused(box, tmp_path, monkeypatch, tamper, match):
    repo = gated(box)
    monkeypatch.setenv(CORE.GATE_DIR_ENV, str(tmp_path))
    path = CORE.stamp_path(LOOKS[0])
    d = CORE.write_stamp(LOOKS[0], path, repo)
    tamper(d)
    path.write_text(json.dumps(d))
    with pytest.raises(CORE.CoreRefused, match=match):
        CORE.check_look(LOOKS[0], tmp_path / "nowhere")


@pytest.mark.parametrize("field,value,match", [
    ("status", "submitted", "status submitted"),
    ("gate_open_utc", "", "gate had not opened"),
    ("gate_open_utc", "2099-01-01T00:00:00Z", "before the gate"),
])
def test_a_resealed_stamp_still_needs_an_open_gate(box, tmp_path, monkeypatch, field, value, match):
    """A stamp whose sha256 is recomputed still fails the row checks."""
    repo = gated(box)
    monkeypatch.setenv(CORE.GATE_DIR_ENV, str(tmp_path))
    path = CORE.stamp_path(LOOKS[0])
    d = CORE.write_stamp(LOOKS[0], path, repo)
    d["row"][field] = value
    d["sha256"] = CORE._stamp_sha(d)
    path.write_text(json.dumps(d))
    with pytest.raises(CORE.CoreRefused, match=match):
        CORE.check_look(LOOKS[0], tmp_path / "nowhere")


def test_a_stamp_for_another_look_is_refused(box, tmp_path, monkeypatch):
    repo = gated(box)
    monkeypatch.setenv(CORE.GATE_DIR_ENV, str(tmp_path))
    CORE.write_stamp(LOOKS[0], CORE.stamp_path(LOOKS[1]), repo)   # look 0's stamp, look 1's name
    with pytest.raises(CORE.CoreRefused, match="is for look blind1_moesm2"):
        CORE.check_look(LOOKS[1], tmp_path / "nowhere")


def test_blind_targets_file_is_the_fusion_builder_output():
    """51 blind targets (C16 builder), recorded-metadata columns only, C05M17 first."""
    rows = (ROOT / "cruxvault/results/t434/blind1/targets.tsv").read_text().splitlines()
    head = rows[0].split("\t")
    assert head == ["track", "measurement_id", "cell", "assay", "assay_class", "experiment",
                    "d_xcor_encode"]
    assert len(rows) == 52 and rows[1].startswith("C05M17\t")
    assert len({r.split("\t")[0] for r in rows[1:]}) == 51
