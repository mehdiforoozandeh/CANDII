"""t406 PF2: the five PE fold configs pass train.py's config checks and equal the t401 base except
`average_h5`, which names PF1a's count-space Average of the same fold (plan chunk PF2)."""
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
from tests.test_t406_pilot_configs import BASE  # noqa: E402

CFG = _ROOT / "tools" / "minicandi" / "configs" / "t406"
AVG = "/scratch/mforooz/t406/pefold/aux/eic_v1_3_2_pf{j}_average.h5"


@pytest.mark.parametrize("j", range(5))
def test_fold_config(j):
    cfg = json.loads((CFG / f"combo_w2x_ext_pf{j}.json").read_text())
    full = T.full_config(cfg)
    T.check_config_keys(full)
    check_loss_config(full)
    diff = sorted(k for k in set(cfg) | set(BASE) if cfg.get(k, "<absent>") != BASE.get(k, "<absent>"))
    assert diff == ["average_h5"]
    assert cfg["average_h5"] == AVG.format(j=j)


def test_base_is_t401_recipe():
    """Guard against an edited BASE: the budget and the Average input of the t401 recipe."""
    assert BASE["windows_seen"] == 160000 and BASE["batch_size"] == 8
    assert BASE["average_input"] is True and BASE["count_transform"] == "pearson"
