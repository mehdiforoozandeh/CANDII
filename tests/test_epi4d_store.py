"""Tests for the control fraglen dependency of tools/epi4d/store.py (t405, chunk C17, decision
A42): a control's count reads the prep meta.json of every ChIP-seq user and fails, naming each
user at fault, when one is absent; the t400 rounded-mean rule and the 160 bp fallback (A32) stay."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from epi4d import store  # noqa: E402


def ctl(users, **kw):
    m = {"measurement_id": "K", "assay_class": "control", "assay": "control",
         "assay_row": {"ext_shift": "0", "ext_extsize": "fraglen"}, "users": list(users)}
    m.update(kw)
    return m


def prep(work, uid, **meta):
    (work / uid).mkdir(parents=True, exist_ok=True)
    (work / uid / "meta.json").write_text(json.dumps({"measurement_id": uid, **meta}))


def test_every_user_is_read_and_the_mean_rule_stays(tmp_path):
    for u, fl in (("U1", 145), ("U2", 175), ("U3", 210)):
        prep(tmp_path, u, fraglen=fl)
    cfg = {"work": str(tmp_path)}
    assert store.control_user_fraglens(ctl(["U1", "U2", "U3"]), cfg) == {
        "U1": 145, "U2": 175, "U3": 210}
    # rounded mean (chip.wdl, python3 round): (145 + 175 + 210) / 3 = 176.67 -> 177
    assert store.ext_for(ctl(["U1", "U2", "U3"]), cfg, {}) == (
        0, 177, "control_mean:U1=145,U2=175,U3=210")


def test_missing_user_preps_are_all_named(tmp_path):
    prep(tmp_path, "U1", fraglen=150)
    cfg = {"work": str(tmp_path)}
    with pytest.raises(FileNotFoundError, match=r"K: 2 of 3 control users .*: U8, U9$"):
        store.ext_for(ctl(["U1", "U8", "U9"]), cfg, {})


def test_user_prep_without_fraglen_is_named(tmp_path):
    prep(tmp_path, "U1", fraglen=150)
    prep(tmp_path, "U2", fraglen=None)
    with pytest.raises(ValueError, match=r"no fraglen .*: U2$"):
        store.ext_for(ctl(["U1", "U2"]), {"work": str(tmp_path)}, {})


def test_users_list_is_required_and_empty_means_fallback(tmp_path):
    m = ctl([])
    assert store.ext_for(m, {"work": str(tmp_path)}, {}) == (0, 160, "fallback_constant")
    del m["users"]
    with pytest.raises(KeyError, match="no users list"):
        store.ext_for(m, {"work": str(tmp_path)}, {})
