"""t406 PF1b: the fold and pool lists (synthetic tables and the committed index), the quantile
normalization, the sampled reference and the .npy header reader."""
import csv
from pathlib import Path

import numpy as np
import pytest

from tools.t406 import pe_truth as P

R = Path(__file__).resolve().parents[1] / "cruxvault" / "results" / "t406"
COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "eic_track", "in_eic",
        "unit", "layer", "arm_knob", "run_type", "control_measurement_id", "counts_path",
        "depth_reads", "read_length"]


def _row(e, arm, assay="H3K4me3", cls="narrow_histone", cell="C01", track="C01M22",
         in_eic="train", run="single-ended", unit="pooled", layer="uniform"):
    knob = "" if arm == "base" else arm
    return {"measurement_id": f"{e}.{unit}.{layer}.{arm}", "experiment": e, "assay": assay,
            "assay_class": cls, "cell": cell, "eic_track": track, "in_eic": in_eic, "unit": unit,
            "layer": layer, "arm_knob": knob, "run_type": run, "control_measurement_id": "",
            "counts_path": "", "depth_reads": "1", "read_length": "36"}


def _rows():
    return [
        _row("E1", "base", run="paired-ended"), _row("E1", "se"),           # fold, has se view
        _row("E1", "nodedup"),                                              # an arm: not a base
        _row("E2", "base", assay="H3F3A", track="C01M11", run="mixed"),     # fold, assay emptied
        _row("E3", "se", assay="H3K9ac", track="C02M26", cell="C02", in_eic="val"),  # se only
        _row("E4", "base", track="C03M22", cell="C03"),                     # pool
        _row("E4", "base", track="C03M22", cell="C03", layer="native"),     # uniform wins
        _row("E4", "base", track="C03M22", cell="C03", unit="br1"),         # replicate: not pooled
        _row("E5", "base", assay="H3K9ac", track="C04M26", cell="C04"),     # pool
        _row("E6", "base", assay="ctl", cls="control", track=""),           # control: not pool
        _row("E7", "base", assay="DNase-seq", cls="accessibility_dnase", track="C05M02",
             cell="C05", in_eic="val"),                                     # validation: not pool
        _row("E8", "base", assay="H3K27ac", track="C06M16", cell="C06"),    # pool, 3-chrom assay
    ]


HOLD = [{"experiment": "E1", "cell": "C01", "assay": "H3K4me3", "role": "train"},
        {"experiment": "E2", "cell": "C01", "assay": "H3F3A", "role": "train"},
        {"experiment": "E3", "cell": "C02", "assay": "H3K9ac", "role": "validation(C02M26)"}]


def test_pool_is_pooled_base_noncontrol_training_outside_fold():
    p = P.pool(_rows(), {"E1", "E2", "E3"})
    assert [r["experiment"] for r in p] == ["E8", "E4", "E5"]     # sorted by (assay, experiment)
    assert next(r for r in p if r["experiment"] == "E4")["layer"] == "uniform"


def test_fold_targets_scored_and_se_view():
    rows = _rows()
    p = P.pool(rows, {h["experiment"] for h in HOLD})
    f = {x["experiment"]: x for x in P.fold_targets(rows, HOLD, {r["assay"] for r in p})}
    assert f["E1"]["scored"] == 1 and f["E1"]["se_view"] == "E1.pooled.uniform.se"
    assert f["E1"]["target_measurement_id"] == "E1.pooled.uniform.base"
    assert f["E2"]["scored"] == 0 and f["E2"]["se_view"] == ""        # mixed base, no se row
    assert f["E3"]["target_measurement_id"] == "E3.pooled.uniform.se"  # the se row is the target
    assert f["E3"]["split"] == "validation_data" and f["E1"]["split"] == "training_data"


def test_fold_target_single_ended_base_is_its_se_view():
    rows = [_row("E9", "base", run="single-ended"), _row("E4", "base", track="C03M22")]
    f = P.fold_targets(rows, [{"experiment": "E9", "cell": "C01", "assay": "H3K4me3",
                               "role": "train"}], {"H3K4me3"})
    assert f[0]["se_view"] == "E9.pooled.uniform.base"


def test_fold_target_mismatch_with_holdout_list_raises():
    with pytest.raises(ValueError):
        P.fold_targets(_rows(), [{"experiment": "E1", "cell": "C99", "assay": "H3K4me3",
                                  "role": "train"}], {"H3K4me3"})


def test_pavg_scope_genome_wide_for_fold_and_sparse_assays():
    rows = _rows()
    p = P.pool(rows, {h["experiment"] for h in HOLD})
    fold = P.fold_targets(rows, HOLD, {r["assay"] for r in p})
    s = P.pavg_scope(p, fold, {"H3K9ac"})
    assert s == {"H3K27ac": P.CHROMS3, "H3K4me3": P.CHROMS23, "H3K9ac": P.CHROMS23}


def test_committed_index_has_236_pool_and_15_fold_experiments():
    hold = P.read_holdout(R / "pefold" / "HOLDOUT_EXPERIMENTS.txt")
    assert len(hold) == 15
    with open(R / "pefold_truth" / "truth_index.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert tuple(rows[0]) == P.INDEX_COLS
    by = {}
    for r in rows:
        by.setdefault(r["set"], []).append(r)
    assert len(by["oof"]) == 236 and len({r["experiment"] for r in by["oof"]}) == 236
    assert len(by["pefold"]) == 14 and len(by["pefold_norm"]) == 14
    fold = {h["experiment"] for h in hold}
    assert {r["experiment"] for r in by["pefold"]} == fold - {"ENCSR536SZD"}
    assert not fold & {r["experiment"] for r in by["oof"]}
    assert all(r["chroms"] == "chr1,chr11,chr21" for r in by["oof"])


def test_qnorm_maps_ranks_onto_reference():
    ref = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    y = P.qnorm(np.array([10.0, 30.0, 20.0, 40.0, 50.0]), ref)
    assert np.allclose(y, [0.0, 2.0, 1.0, 3.0, 4.0])
    y = P.qnorm(np.array([0.0, 0.0, 5.0]), np.array([0.0, 1.0, 2.0]))   # ties share a mid-rank
    assert np.allclose(y, [0.5, 0.5, 2.0])


def test_reference_is_mean_of_sorted_samples():
    ref = P.reference([np.sort([3.0, 1.0, 2.0]), np.sort([6.0, 4.0, 5.0])])
    assert np.allclose(ref, [2.5, 3.5, 4.5])


def test_sample_index_fixed_and_sorted():
    a, b = P.sample_index(10_000, n=100), P.sample_index(10_000, n=100)
    assert np.array_equal(a, b) and np.all(np.diff(a) > 0) and a.shape == (100,)


def test_npy_len_reads_header(tmp_path):
    np.save(tmp_path / "x.npy", np.zeros(1234, np.float32))
    assert P._npy_len(tmp_path / "x.npy") == 1234
