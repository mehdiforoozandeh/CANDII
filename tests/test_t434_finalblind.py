"""slurm/t434/submit_finalblind.sh: the final blind entry refuses until its looks are registered.

The script may not open an ssh session, submit a job or start a Globus transfer before
cruxvault/results/t434/blind2/order.py passes: both looks registered with recipe v2's sha256, and
the registration commit on origin. `ssh` and `rsync` are replaced by stubs that log the call and
fail, so a test never reaches a cluster.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.t434 import prereg as PR  # noqa: E402

LOOKS = ("blind2_moesm2", "blind2_moesm4")
RECIPE = "cruxvault/results/t434/recipe/recipe_v2.json"
COPY = ("slurm/t434/submit_finalblind.sh", "slurm/t434/submit_blind.sh", "slurm/t434/submit_final.sh",
        "tools/t434/__init__.py", "tools/t434/prereg.py", "tools/t434/budget.py",
        "tools/t434/budget_caps.tsv", "tools/t434/core.py",
        "cruxvault/results/t434/blind2/order.py", "cruxvault/results/t434/blind2/runall.sh",
        "cruxvault/results/t434/blind2/targets.tsv", RECIPE)


def git(repo, *a):
    return subprocess.run(["git", "-C", str(repo), *a], check=True, capture_output=True, text=True)


@pytest.fixture
def box(tmp_path):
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
    for tool in ("ssh", "rsync"):
        (bin_ / tool).write_text(f"#!/bin/bash\necho \"{tool} $*\" >> {log}\nexit 1\n")
        (bin_ / tool).chmod(0o755)
    env = {**os.environ, "PATH": f"{bin_}:{os.environ['PATH']}", "PY": sys.executable}
    env.pop("DRY_RUN", None)
    return {"repo": repo, "log": log, "env": env}


def run(box, *args):
    return subprocess.run(["bash", str(box["repo"] / "slurm/t434/submit_finalblind.sh"), *args],
                          capture_output=True, text=True, env=box["env"])


def register(box, recipe=None, push=True):
    repo = box["repo"]
    for look in LOOKS:
        PR.register(repo, look, "eic.challenge", "recipe v2, final models", recipe or str(repo / RECIPE),
                    "11 of 26", "reported either way")
    if push:
        git(repo, "push", "-q", "origin", PR.BRANCH)


def untouched(box):
    assert not box["log"].exists(), "a refusal must come before any ssh or rsync call"
    assert not (box["repo"] / "cruxvault/results/t434/blind2/JOBS.tsv").exists()
    assert not (box["repo"] / "cruxvault/results/t434/blind2/GLOBUS.tsv").exists()


def test_run_refuses_while_no_look_is_registered(box):
    p = run(box, "run")
    assert p.returncode == 2, p.stdout + p.stderr
    assert "registration commit missing" in p.stderr and "blind2_moesm4" in p.stderr
    assert "nothing was done" in p.stderr
    untouched(box)
    assert PR.read_looks(box["repo"]) == []


def test_run_refuses_an_unpushed_registration(box):
    register(box, push=False)
    p = run(box, "run")
    assert p.returncode == 2 and "registration unpushed" in p.stderr
    untouched(box)


def test_run_refuses_a_look_that_registers_another_recipe(box, tmp_path):
    other = tmp_path / "other.json"
    other.write_text("{}\n")
    register(box, recipe=str(other))
    p = run(box, "run")
    assert p.returncode == 2 and "registers recipe" in p.stderr
    untouched(box)


def test_plan_reports_the_refusal_and_touches_nothing(box):
    p = run(box)
    assert p.returncode == 0, p.stderr
    assert "order: REFUSED" in p.stdout
    assert "fir T434AUDITFIX (existing)" in p.stdout
    ridge = next(ln for ln in p.stdout.splitlines() if "STEPS=ridge" in ln)
    assert "KIT=/project/def-maxwl/mforooz/onion_kit/T434AUDITFIX " in ridge
    assert "TABLES=/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34 " in ridge
    assert "--time=2:00:00" in ridge
    core = next(ln for ln in p.stdout.splitlines() if "submit_core.sh" in ln)
    assert "STATS_TABLES=/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34 " in core
    assert core.rstrip().endswith("submit_core.sh final_mm_nd_trainval_blindavg 0 blind all nibi blind2")
    entry = next(ln for ln in p.stdout.splitlines() if "blind_job.sh" in ln and " entry " in ln)
    assert "AVGCTL=/scratch/mforooz/t434/final/avg_control_v17.h5 sbatch" in entry
    untouched(box)


def test_runall_moves_the_rebuilt_control_with_globus():
    text = (ROOT / "cruxvault/results/t434/blind2/runall.sh").read_text()
    assert "export AVGCTL=${AVGCTL:-/scratch/mforooz/t434/final/avg_control_v17.h5}" in text
    assert 'globus_move avg_control "$AVGCTL"' in text
    assert "t406/F3/avg_control.h5" not in text


def test_run_goes_to_the_cluster_only_once_registered_and_pushed(box):
    (box["repo"] / "cruxvault/results/t434/final").mkdir(parents=True)
    (box["repo"] / "cruxvault/results/t434/final/JOBS.tsv").write_text(
        "name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n"
        + "".join(f"t434_final_tv_s{s}\tfir\t{70 + s}\t\t8\t16:00:00\t128\t2026-12-21T20:00:00Z\n" for s in range(3)))
    register(box)
    p = run(box, "run")
    assert p.returncode == 0, p.stdout + p.stderr           # the stub ssh answers nothing
    assert "PENDING training seed 0" in p.stdout            # a seed counts by DONE in its run folder
    assert box["log"].read_text().startswith("ssh -o BatchMode=yes fir test -s ")
    assert not (box["repo"] / "cruxvault/results/t434/blind2/JOBS.tsv").exists()
