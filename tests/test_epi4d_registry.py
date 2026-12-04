"""Tests for the Epi4D crop applicability rule (t405, chunk C18; decision A44)."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from epi4d import catalogue, registry  # noqa: E402

CHIP = {"assay": "H3K27ac", "assay_class": "narrow_histone", "run_type": "SE"}


@pytest.mark.parametrize("rl,want", [
    ("20", []), ("36", []), ("37", ["crop36"]), ("50", ["crop36"]), ("51", ["crop36", "crop50"]),
    ("151", ["crop36", "crop50"]),
    # unknown read length: both crops stay; reads.prepare decides from the base reads
    ("unknown", ["crop36", "crop50"]), ("", ["crop36", "crop50"]), ("0", ["crop36", "crop50"]),
    ("x", ["crop36", "crop50"]),
])
def test_crop_only_when_read_longer_than_k(rl, want):
    v = registry.views_for(dict(CHIP, read_length=rl), False)
    assert [x for x in v if x.startswith("crop")] == want
    assert v[:4] == ["base", "depth50", "depth25", "depth10"]


def test_missing_read_length_keeps_crops():
    assert {"crop36", "crop50"} <= set(registry.views_for(CHIP, False))


def test_crop_applies_and_read_length_int():
    assert registry.crop_applies(36, 36) is False and registry.crop_applies("37", 36) is True
    assert registry.crop_applies(None, 50) is True
    assert registry.read_length_int(" 42 ") == 42
    assert registry.read_length_int("-5") is None and registry.read_length_int("42.0") is None


def test_views_tsv_states_the_rule():
    reg = {r["view"]: r for r in registry.recipes()}
    assert reg["crop36"]["applies_to"] == "read_length>36"
    assert reg["crop50"]["applies_to"] == "read_length>50"
    assert reg["crop36"]["version"] == "1" and reg["crop50"]["version"] == "1"


def test_tracked_build_spec_follows_the_crop_rule():
    """configs/epi4d_v1/build_spec.tsv: no crop k on a measurement whose catalogue read length is
    at most k; every measurement with a longer read length has it."""
    cat = catalogue.load(_ROOT / "configs" / "epi4d_v1")
    for mid, b in cat.build_spec.items():
        rl = registry.read_length_int(cat.measurements[mid]["read_length"])
        if rl is None:
            continue
        views = b["views"].split(",")
        for view, k in registry.CROP_K.items():
            assert (view in views) == (rl > k), (mid, rl, view)
