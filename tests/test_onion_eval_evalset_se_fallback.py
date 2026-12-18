"""The eval set option `se_fallback_targets`: a validation track whose base view was never built
takes its pooled single-end view (`arm_knob` se) as the imputation target. Off by default, and a
default build must be byte-identical to the builder before the option (read from git)."""
from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "tools") not in sys.path:
    sys.path.insert(0, str(REPO / "tools"))

from minicandi.synth import make_synthetic_tables  # noqa: E402
from onion_eval import evalset as E  # noqa: E402

#: the commit the option was cut from (the code before the option)
BASE = "3fd886f6"
VAL = ((0, "H3K4me3"), (1, "H3K4me3"), (2, "H3K27ac"), (3, "DNase-seq"))
KW = dict(n_regions=2, n_fit_regions=1, region_bins=256, seed=3)


def old_module(tmp: Path):
    try:
        src = subprocess.run(["git", "-C", str(REPO), "show", f"{BASE}:tools/onion_eval/evalset.py"],
                             check=True, capture_output=True, text=True, timeout=30).stdout
    except Exception as e:  # pragma: no cover - a kit copy without .git
        pytest.skip(f"git history of {BASE} not available: {e}")
    p = tmp / "evalset_before_se_fallback.py"
    p.write_text(src, encoding="utf-8")
    spec = importlib.util.spec_from_file_location(p.stem, p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _rows(t):
    with open(t / "measurements.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture()
def tables(tmp_path):
    """Synthetic tables in which the validation DNase-seq track of one cell has only a pooled
    single-end view: every view of that track is renamed to `arm_knob` se."""
    t = make_synthetic_tables(tmp_path / "tab", n_cells=5, val_tracks=VAL)
    rows = _rows(t)
    hit = [r for r in rows if r["in_eic"] == "val" and r["assay"] == "DNase-seq"]
    assert hit and len({r["cell"] for r in hit}) == 1
    for r in hit:
        r["arm_knob"], r["arm_value"] = "se", "1"
    with open(t / "measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return t


def test_default_build_is_byte_identical_to_before(tables, tmp_path):
    old = old_module(tmp_path)
    a, b, c = (tmp_path / d / "evalset.json" for d in ("old", "new", "explicit"))
    old.build(tables, a, **KW)
    E.build(tables, b, **KW)
    E.build(tables, c, se_fallback_targets=False, **KW)
    assert a.read_bytes() == b.read_bytes() == c.read_bytes()
    for f in ("scorable.tsv", "non_scorable_assays.tsv"):
        assert (a.parent / f).read_bytes() == (b.parent / f).read_bytes()


def test_se_view_is_no_target_by_default_and_a_target_with_the_option(tables, tmp_path):
    rows = {r["measurement_id"]: r for r in _rows(tables)}
    se = sorted(m for m, r in rows.items() if r["arm_knob"] == "se" and r["unit"] == "pooled"
                and r["in_eic"] == "val" and r["assay"] == "DNase-seq")
    assert se
    cell = rows[se[0]]["cell"]
    base = E.build(tables, tmp_path / "a" / "evalset.json", **KW)
    ev = E.build(tables, tmp_path / "b" / "evalset.json", se_fallback_targets=True, **KW)
    assert "se_fallback_targets" not in base
    assert not [t for t in base["imputation_targets"] if t["assay"] == "DNase-seq" and t["cell"] == cell]
    new = [t for t in ev["imputation_targets"] if t not in base["imputation_targets"]]
    assert [t for t in base["imputation_targets"] if t not in ev["imputation_targets"]] == []
    assert len(new) == 1 and new[0]["target"] in se and ev["se_fallback_targets"] == [new[0]["target"]]
    t = new[0]
    assert (t["regime"], t["split"], t["assay"], t["cell"]) == ("leave_one_assay_out", "val",
                                                                "DNase-seq", cell)
    # the inputs follow the builder's rule: training base views of the cell, every other assay
    assert t["inputs"] and all(rows[m]["in_eic"] == "train" and rows[m]["cell"] == cell
                               and rows[m]["assay"] != "DNase-seq"
                               and rows[m]["arm_knob"] in ("", "base") for m in t["inputs"])


def test_a_track_with_a_base_view_keeps_it(tmp_path):
    t = make_synthetic_tables(tmp_path / "tab", n_cells=5, val_tracks=VAL)
    a = E.build(t, tmp_path / "a" / "evalset.json", **KW)
    b = E.build(t, tmp_path / "b" / "evalset.json", se_fallback_targets=True, **KW)
    assert a["imputation_targets"] == b["imputation_targets"] and b["se_fallback_targets"] == []
