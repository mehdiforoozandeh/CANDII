"""t434 C27: the recipe steps that carry over to the count board (tools/t434/icc_recipe.py)."""
import json
import math
from pathlib import Path

import numpy as np
import pytest

from tools.t434 import icc_recipe as IR
from tools.t434 import recipe as R

REPO = Path(__file__).resolve().parents[1]
RECIPE = REPO / "cruxvault/results/t434/recipe/recipe_v1.json"
TARGETS = REPO / "cruxvault/results/t434/valboard/targets.tsv"


def _proc(**kw):
    d = dict(run_type="single", tags=2.0e7, frag_len=190.0, dedup=False, read_length=36.0,
             removal_reads=None, control="none", control_tags=None)
    d.update(kw)
    return R.Processing(**d)


def test_item_key_picks_both_imputation_regimes_and_nothing_else():
    assert IR.item_key("item/ENCSR234YIU.pooled.uniform.base/leave_one_assay_out") == (
        "ENCSR234YIU.pooled.uniform.base", "leave_one_assay_out")
    assert IR.item_key("item/X/accessibility_only") == ("X", "accessibility_only")
    assert IR.item_key("pair/X/0") is None
    assert IR.item_key("control/X/leave_one_assay_out") is None
    assert IR.item_key("item/X/some_other_regime") is None


def test_ceiling_in_counts_is_recipe_counts_of_the_constant_core():
    """The ceiling's count value must come from recipe.counts, not from a second copy of the
    conversion: mu0 = v T d / G_BP with no single-end deduplication."""
    proc = _proc()
    n = np.full(4, 10.0)
    got = IR.ceiling_counts(5.0, n, proc)
    want = 5.0 * proc.tags * proc.frag_len / R.G_BP
    assert np.allclose(got, want)
    assert np.allclose(got, R.counts(np.full(4, 5.0), n, proc))


def test_cap_clips_only_above_the_ceiling_and_keeps_n():
    proc = _proc()
    ceil_v = 5.0
    c = ceil_v * proc.tags * proc.frag_len / R.G_BP
    n = np.full(3, 10.0)
    mu = np.array([0.1 * c, c, 3.0 * c])
    out = IR.cap_arrays(ceil_v, n, mu, proc)
    assert out[0] == pytest.approx(mu[0])          # below the ceiling: untouched
    assert out[1] == pytest.approx(c)
    assert out[2] == pytest.approx(c)              # above: clipped to the ceiling
    assert np.all(out <= c + 1e-12)


def test_cap_with_dedup_follows_recipe_counts_per_bin():
    """Single-end deduplication makes the ceiling depend on the bin's n, so the clip must be
    per bin and must equal recipe.counts of the constant core."""
    proc = _proc(dedup=True, removal_reads=1.5e7)
    n = np.array([0.5, 10.0, 1000.0])
    got = IR.ceiling_counts(10.0, n, proc)
    assert np.allclose(got, R.counts(np.full(3, 10.0), n, proc))
    assert len(set(np.round(got, 12))) > 1          # genuinely per bin


def test_no_ceiling_for_an_assay_means_no_clip():
    recipe = json.loads(RECIPE.read_text())
    assert _cap(recipe, "H3K27me3") == 5.0
    assert _cap(recipe, "H3K4me1") == 10.0
    assert _cap(recipe, "H4K20me1") == 10.0
    assert math.isinf(_cap(recipe, "DNase-seq"))    # null in the recipe
    assert math.isinf(_cap(recipe, "H3K27ac"))


def _cap(recipe, assay):
    return IR._cap_of(recipe, assay)


def test_cap_rule_none_disables_every_ceiling():
    recipe = {"cap": {"rule": "none", "values": {"H3K27me3": 5.0}}}
    assert math.isinf(IR._cap_of(recipe, "H3K27me3"))


def test_the_frozen_recipe_is_refused_because_rho_does_not_carry_over():
    """The headline refusal: recipe v1's rho shrinks a -log10 p track, so it has no meaning for a
    count NB. The module must refuse rather than invent a count-space rho."""
    recipe = json.loads(RECIPE.read_text())
    with pytest.raises(ValueError, match="does not carry over"):
        IR.check_transferable(recipe)


def test_a_rho_of_one_is_a_no_op_and_is_allowed():
    recipe = {"height": {"rule": "rho", "rho": {"accessibility": 1.0}},
              "cross_cell": {"mode": "none", "weight": 1.0}}
    IR.check_transferable(recipe)


def test_late_fusion_is_refused_while_no_ridge_exists_at_this_board_s_bins():
    recipe = {"height": {"rule": "rho", "rho": {"accessibility": 1.0}},
              "cross_cell": {"mode": "late", "weight": 0.625}}
    with pytest.raises(ValueError, match="ridge"):
        IR.check_transferable(recipe)


def test_no_ridge_recipe_passes_the_cross_cell_check():
    recipe = {"height": {"rule": "rho", "rho": {"accessibility": 1.0}},
              "cross_cell": {"mode": "none", "weight": 0.625}}
    IR.check_transferable(recipe)


def test_targets_are_keyed_by_the_eval_set_s_target_name():
    """The eval set names a target by measurement_id, not by the C<k>M<k> board track."""
    rows = IR.read_targets(TARGETS)
    assert "ENCSR234YIU.pooled.uniform.base" in rows
    r = rows["ENCSR234YIU.pooled.uniform.base"]
    assert r["track"] == "C02M22" and r["assay"] == "H3K4me3"
    assert r["row_kind"] == "validation"
    assert len(rows) == 43


def test_every_targets_row_builds_a_processing():
    """recipe.processing_for must accept every row, or the cap job dies mid-store."""
    recipe = json.loads(RECIPE.read_text())
    for tgt, row in IR.read_targets(TARGETS).items():
        proc = R.processing_for(row, recipe["processing"]["validation"])
        assert proc.tags > 0 and proc.frag_len > 0
