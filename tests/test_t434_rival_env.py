"""The rival submitters (slurm/t434/rival_*.sh) take the table version from T434_RIVAL_*.

With no variable set, the printed sbatch line is the eic_v1_3 one (old kit, old names). With the
variables of cruxvault/results/t434/final/rivals/runall.sh, every path and job name is the new
one and no /project kit or eic_v1_3 path remains. DRY_RUN=1: nothing is submitted, no ssh."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
NEW = {"T434_RIVAL_KITDIR": "/scratch/k/kit", "T434_RIVAL_EV": "/scratch/e/evalset.json",
       "T434_RIVAL_BASE": "/scratch/e/baselines", "T434_RIVAL_RUN": "/scratch/r/seed0",
       "T434_RIVAL_ROOT": "/scratch/out/rivals", "T434_RIVAL_PREFIX": "t434_frival_"}
CALLS = [("rival_score.sh", ["store", "average", "--average"], "average_store"),
         ("rival_score.sh", ["metrics", "average"], "average_metrics"),
         ("rival_chromimpute.sh", ["probe"], "chromimpute_probe"),
         ("rival_avocado.sh", ["probe"], "avocado_probe"),
         ("rival_edice.sh", ["probe"], "edice_probe"),
         ("rival_gpu.sh", ["probe", "edice"], "gpu_edice_probe"),
         ("rival_gpu.sh", ["train", "avocado", "60", "17"], "gpu_avocado_train"),
         ("rival_gpu.sh", ["metrics", "edice"], "gpu_edice_metrics")]


def run(script, args, tmp_path, **env):
    e = {k: v for k, v in os.environ.items() if not k.startswith("T434_")}
    e.update(DRY_RUN="1", T434_RIVAL_LEDGERS=str(tmp_path.relative_to(tmp_path.anchor)), **env)
    p = subprocess.run(["bash", str(ROOT / "slurm/t434" / script), *args], capture_output=True, text=True, env=e)
    assert p.returncode == 0, p.stderr
    return p.stdout + p.stderr


@pytest.mark.parametrize("script,args,name", CALLS)
def test_defaults_are_the_eic_v1_3_board(script, args, name, tmp_path):
    out = run(script, args, tmp_path)
    assert f"--job-name=t434_{name} " in out and f"DRY_t434_{name}" in out
    assert "/project/def-maxwl/mforooz/onion_kit/T434C1" in out
    assert "/scratch/mforooz/t434/rivals/" in out and "frival" not in out


@pytest.mark.parametrize("script,args,name", CALLS)
def test_the_variables_move_every_path_and_name(script, args, name, tmp_path):
    out = run(script, args, tmp_path, **NEW)
    assert f"--job-name=t434_frival_{name} " in out
    assert "/scratch/k/kit/slurm/" in out and "/scratch/out/rivals/" in out
    for old in ("onion_kit/T434C1", "eic_v1_3", "runs_t408", "/scratch/mforooz/t434/rivals/"):
        assert old not in out, old
