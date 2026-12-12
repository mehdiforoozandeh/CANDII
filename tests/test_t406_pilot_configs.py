"""t406 F4: the two retrain-arm configs pass train.py's config checks and differ from the t401
base in exactly one key each (plan chunk F4)."""
import json
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))
pytest.importorskip("torch")
from minicandi import train as T  # noqa: E402
from minicandi.losses import check_config as check_loss_config  # noqa: E402

CFG = _ROOT / "tools" / "minicandi" / "configs" / "t406"

# tools/minicandi/configs/recipe/t401/combo_w2x_ext.json at
# origin/implementation/t401-retrain-extended-counts (4f69cf35), sha256 d9c062ad...; the same bytes
# as Fir /project/def-maxwl/mforooz/onion_kit/T401/tools/minicandi/configs/recipe/t401/.
BASE = {
    "rung": 4, "context_bins": 1024, "skip_source": "both", "covariate_injection": "film",
    "mask_mode": "token", "dna": "own", "scramble_covariates": False, "scramble_all": False,
    "count_transform": "pearson", "qc_on_input": False, "two_step": False,
    "base_depth": "native", "average_input": True, "control_input": True,
    "predict_control": True, "param_budget": 1000000.0, "windows_seen": 160000, "lr": 0.001,
    "batch_size": 8, "simpler_than_base": None, "heldout_loss": {"batches": 16, "every": 20},
    "train_halves": "pairs", "average_h5": "/scratch/mforooz/onion/aux/eic_v1_3_average.h5",
}
ARMS = {"long": ("windows_seen", 640000), "bin_equal": ("loss_bin_equal", True)}


@pytest.mark.parametrize("arm", sorted(ARMS))
def test_arm_config(arm):
    cfg = json.loads((CFG / f"combo_w2x_ext_{arm}.json").read_text())
    full = T.full_config(cfg)
    T.check_config_keys(full)
    check_loss_config(full)
    diff = sorted(k for k in set(cfg) | set(BASE) if cfg.get(k, "<absent>") != BASE.get(k, "<absent>"))
    key, value = ARMS[arm]
    assert diff == [key]
    assert cfg[key] == value and type(cfg[key]) is type(value)
