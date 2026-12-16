"""t434 C8: slurm/t434/submit_core.sh, the one submitter of core stores (plan I2), in DRY_RUN mode.
A blind split must be refused (exit nonzero, no sbatch line) without a registered look; a
validation call must print one throttled array per seed with the cluster rules, then the two
`core mean` jobs on the live arrays and one progress check. DRY_RUN never sshes, gates or records."""
from __future__ import annotations

import os
import shutil
import tempfile
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SUB = ROOT / "slurm/t434/submit_core.sh"
LEDGER = ROOT / "cruxvault/results/t434/valpilot/JOBS.tsv"
NT = sum(1 for _ in open(ROOT / "cruxvault/results/t434/valpilot/targets.tsv")) - 1


def run(*args, keep_ledger=False, **env):
    """Dry-run the submitter against a COPY of the result folder.

    The submitter refuses a job name already in the folder's ledger. Running against the repo's
    live ledger made these tests pass only until the real job was submitted, which is a property
    of the run history and not of the code under test. The copy carries the folder's inputs and
    an empty ledger, so the test checks the sbatch lines the submitter prints.
    """
    e = {k: v for k, v in os.environ.items()
         if k not in ("LOOK", "FREEZE", "EVALSET", "CAP_PER_SEED", "TASKS", "NO_MEAN",
                      "NO_PROGRESS", "NAME_SUFFIX")}
    e.update(DRY_RUN="1", **env)
    args = list(args)
    with tempfile.TemporaryDirectory() as td:
        if args and args[-1] == "valpilot" and not keep_ledger:
            dst = Path(td) / "valpilot_copy"
            shutil.copytree(LEDGER.parent, dst)
            (dst / "JOBS.tsv").unlink(missing_ok=True)
            rel = dst.relative_to(ROOT) if dst.is_relative_to(ROOT) else None
            if rel is None:                       # outside the repo: stage it inside instead
                dst = ROOT / "cruxvault/results/t434" / f"_dryrun_{os.getpid()}"
                shutil.copytree(LEDGER.parent, dst)
                (dst / "JOBS.tsv").unlink(missing_ok=True)
            args[-1] = dst.name
        before = LEDGER.read_bytes() if LEDGER.exists() else None
        try:
            r = subprocess.run(["bash", str(SUB), *args], capture_output=True, text=True, env=e,
                               timeout=120)
        finally:
            if args and args[-1].startswith("_dryrun_"):
                shutil.rmtree(ROOT / "cruxvault/results/t434" / args[-1], ignore_errors=True)
        after = LEDGER.read_bytes() if LEDGER.exists() else None
        assert before == after, "DRY_RUN wrote the ledger"
        return r


BLIND = ("base_mm_nd_trainval", "0,1,2", "blind", "all", "nibi", "valpilot")


def test_blind_without_a_look_is_refused():
    r = run(*BLIND)
    assert r.returncode != 0 and "sbatch" not in r.stdout + r.stderr
    assert "LOOK" in r.stderr


@pytest.mark.parametrize("look", ["no_such_look", "t390_raw_moesm2"])
def test_blind_with_an_unregistered_or_reported_look_is_refused(look):
    """An unknown id, and a legacy look whose status is `reported` (a look is scored once)."""
    r = run(*BLIND, LOOK=look, FREEZE="/x/FREEZE.md", EVALSET="/x/evalset.json")
    assert r.returncode != 0 and "sbatch" not in r.stdout + r.stderr
    assert "prereg gate refused" in r.stderr


def test_blind_needs_freeze_and_evalset_too():
    for env in ({"LOOK": "x", "EVALSET": "/e"}, {"LOOK": "x", "FREEZE": "/f"}):
        r = run(*BLIND, **env)
        assert r.returncode != 0 and "sbatch" not in r.stdout + r.stderr


def test_validation_dry_run_prints_the_arrays_means_and_progress():
    r = run("base_mm_nd_trainonly", "0,1,2", "val", "chr1,chr8,chr21", "fir", "valpilot")
    assert r.returncode == 0, r.stderr
    lines = [ln for ln in r.stderr.splitlines() if "sbatch" in ln]
    arrays = [ln for ln in lines if " predict " in ln]
    assert len(arrays) == 3
    for s, ln in enumerate(arrays):
        assert f"--job-name=t434_core_base_mm_nd_trainonly_s{s}_val " in ln
        assert f"--array=0-{NT - 1}%12" in ln
        for flag in ("--account=def-maxwl", "--gres=none", "--export=ALL", "--cpus-per-task=8",
                     "--mem=32000M", "--time=3:00:00"):
            assert flag in ln
        assert f"runs_t434/base_mm_nd_trainonly/seed{s} val chr1,chr8,chr21 " in ln
        assert "--allow-blind" not in ln
    means = [ln for ln in lines if " mean " in ln]
    assert {re.search(r"(arithmetic|geometric)$", ln).group(1) for ln in means} == \
        {"arithmetic", "geometric"}
    for ln in means:
        assert "--dependency=afterany:" + ":".join(
            f"DRYRUN_t434_core_base_mm_nd_trainonly_s{s}_val" for s in range(3)) in ln
    prog = [ln for ln in lines if " progress " in ln]
    assert len(prog) == 1 and "--dependency=after:DRYRUN_t434_core_base_mm_nd_trainonly_s0_val_0" \
        in prog[0]


def test_a_probe_is_one_task_with_its_own_name_and_a_run_outside_runs_t434():
    r = run("runs_t408/rcp_combo_w2x_unet_ext_mm", "0", "val", "chr21", "fir", "valpilot",
            TASKS="0", NAME_SUFFIX="testprobe", NO_PROGRESS="1")
    assert r.returncode == 0, r.stderr
    lines = [ln for ln in r.stderr.splitlines() if "sbatch" in ln]
    assert len(lines) == 1                                  # one seed: no mean
    assert "--array=0 " in lines[0]
    assert "--job-name=t434_core_rcp_combo_w2x_unet_ext_mm_s0_val_testprobe " in lines[0]
    assert "ONION/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0 " in lines[0]


@pytest.mark.parametrize("args,env", [
    (("r", "0", "test", "all", "fir", "valpilot"), {}),          # split
    (("r", "0", "val", "all", "solar", "valpilot"), {}),         # cluster
    (("r", "0", "val", "all", "fir", "../proxy"), {}),           # folder escapes R
    (("r", "0", "val", "all", "fir", "no_such_folder"), {}),     # no targets.tsv
    (("r", "0", "val", "all", "fir", "valpilot"), {"MEM": "40000M"}),   # > 4000 MB per core
    (("r", "a", "val", "all", "fir", "valpilot"), {}),           # seeds
])
def test_bad_arguments_are_refused(args, env):
    r = run(*args, **env)
    assert r.returncode != 0 and "sbatch" not in r.stdout + r.stderr


def test_a_real_call_needs_a_cap():
    e = {k: v for k, v in os.environ.items() if k not in ("DRY_RUN", "CAP_PER_SEED")}
    r = subprocess.run(["bash", str(SUB), "r", "0", "val", "all", "fir", "valpilot"],
                       capture_output=True, text=True, env=e, timeout=60)
    assert r.returncode != 0 and "CAP_PER_SEED" in r.stderr


def test_a_name_already_in_the_ledger_is_refused():
    # This test is ABOUT the ledger, so it runs against the real one (keep_ledger) instead of the
    # copy the other dry runs use. It still skips when the probe was never recorded.
    if not LEDGER.exists() or "t434_core_rcp_combo_w2x_unet_ext_mm_s0_val_probe8" not in \
            LEDGER.read_text():
        pytest.skip("probe not recorded")
    r = run("runs_t408/rcp_combo_w2x_unet_ext_mm", "0", "val", "chr1,chr8,chr21", "fir",
            "valpilot", keep_ledger=True, TASKS="0", NAME_SUFFIX="probe8", NO_PROGRESS="1")
    assert r.returncode != 0 and "already in" in r.stderr
