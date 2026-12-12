"""t406 E5: the truth-matched render of the fair blind predictions (tools/t406/truthmatched.py)."""
import statistics
from pathlib import Path

import numpy as np
import pytest

from tools.t406 import pconv as P
from tools.t406 import truthmatched as T

RES = Path(__file__).resolve().parents[1] / "cruxvault" / "results" / "t406"

# fair covariates rows as in blind_t401_seed0_cap50M_fair/covariates.tsv (class-level values)
BROAD = {"track": "C05M17", "route": "chip", "assay_class": "broad_histone", "depth_reads": "50000000",
         "extsize": "178", "control_extsize": "178", "control_depth_reads": "50000000",
         "measurement_id": "ENCSR780XZD.pooled.uniform.base"}
NARROW = dict(BROAD, track="C06M16", assay_class="narrow_histone", extsize="150", control_extsize="154")
DNASE = {"track": "C12M02", "route": "dnase", "assay_class": "accessibility_dnase",
         "depth_reads": "50000000", "extsize": "150", "control_extsize": ""}
ATAC = dict(DNASE, track="C12M01", route="atac", assay_class="accessibility_atac")


def test_class_level_fragment_length():
    assert T.spec(NARROW)["cov"]["extsize"] == 210.0
    assert T.spec(BROAD)["cov"]["extsize"] == 180.0
    # PI-chosen class values (DECISIONS 2026-12-10, = pconv.TM_D). They sit near the class medians
    # of the diagnosed truth d in truth_depth.tsv (d_step_truth: narrow 220.5, broad 183.0); the
    # REPORT's 211.5 / 180.5 are not a median of a table column. Class level only either way.
    rows = P.read_tsv(RES / "blindtruth" / "truth_depth.tsv")
    for cls, key in (("narrow", "narrow_histone"), ("broad", "broad_histone")):
        med = statistics.median(float(r["d_step_truth"]) for r in rows if r["class"] == cls)
        assert abs(med - T.TM_D[key]) <= 15


def test_chip_depth_60M_and_pileup_rescale():
    s = T.spec(BROAD)
    assert s["cov"]["depth_reads"] == 60e6 and s["cov"]["control_depth_reads"] == 60e6
    assert s["kT"] == pytest.approx(60 / 50 * 180 / 178)
    assert s["kC"] == pytest.approx(60 / 50)
    assert s["control"] == "mix" and s["cov"]["control_extsize"] == P.AVG_EXT
    n = T.spec(NARROW)
    assert n["kT"] == pytest.approx(60 / 50 * 210 / 150)
    # identical to pconv's validated truth-matched setting tm_D60M_dtm_rescaled (treatment side)
    fair = {"extsize": 150.0, "control_extsize": 154.0}
    ref = next(x for x in P.truth_matched_specs(fair, "narrow_histone", True)
               if x["variant"] == "tm_D60M_dtm_rescaled")
    assert n["kT"] == pytest.approx(ref["kT"])
    assert n["cov"]["depth_reads"] == ref["cov"]["depth_reads"]
    assert n["cov"]["extsize"] == ref["cov"]["extsize"]


def test_accessibility_100M_73bp_window():
    for row in (DNASE, ATAC):
        s = T.spec(row)
        assert s["control"] is None
        assert s["cov"]["depth_reads"] == 100e6 and s["cov"]["extsize"] == 73.0
        assert s["kT"] == pytest.approx(100 / 50 * 73 / 150)
        ref = P.truth_matched_specs({"extsize": 150.0}, row["assay_class"], False)[0]
        assert ref["variant"] == "tm_D100M_w73" and s["kT"] == pytest.approx(ref["kT"])


def test_mixed_control():
    pred = np.array([1.0, 2.0, 4.0])
    avg = np.array([3.0, 3.0, 3.0])
    m = T.mixed_control(pred, avg, 178.0)
    np.testing.assert_allclose(m, 0.5 * (pred * 150 / 178 + avg))

    class F:                          # avg over all controls: no cell left out
        attrs = {"n": 4, "n_C05": 1}

        def __getitem__(self, k):
            return {"chr1": np.array([8.0, 4.0])}
    np.testing.assert_allclose(T.avg_all(F(), "chr1"), [2.0, 1.0])


def test_no_per_target_metadata_read():
    poisoned = dict(BROAD, measurement_id="X", track="C99M99", depth_reads="123",
                    control_depth_reads="7", frag_len="999", observed_counts="/x", layer="y")
    assert T.spec(poisoned) == T.spec(BROAD)
    only = {k: BROAD[k] for k in T.SPEC_FIELDS}
    assert T.spec(only) == T.spec(BROAD)
    # targets of one class get one setting
    assert T.spec(dict(BROAD, track="C51M29")) == T.spec(BROAD)


def test_fair_spec_is_the_stored_conversion():
    f = T.fair_spec(BROAD)
    assert f["kT"] == 1.0 and f["control"] == "pred"
    assert f["cov"] == {"depth_reads": 50e6, "extsize": 178.0, "control_depth_reads": 50e6,
                        "control_extsize": 178.0}


def test_verdict_rule():
    def cb(f2, t2, f4, t4):
        return [{"board": "moesm2", "stat": "position_all_published", "fair": f2, "tm": t2},
                {"board": "moesm4", "stat": "position_all_published", "fair": f4, "tm": t4}]
    assert T.verdict(cb(16, 14, 15, 15)) == "helps"
    assert T.verdict(cb(16, 14, 15, 16)) == "does not help"
    assert T.verdict(cb(16, 16, 15, 15)) == "does not help"


def test_annotate_adds_lambda_source_only(tmp_path):
    import json
    for tr, route in (("C05M17", "chip"), ("C12M02", "dnase")):
        d = tmp_path / "raw" / tr
        d.mkdir(parents=True)
        (d / f"{tr}.npy").write_bytes(b"x")
        (d / f"{tr}.npy.json").write_text(json.dumps({"track": tr, "route": route}))
    assert T.annotate(tmp_path) == 2
    assert T.annotate(tmp_path) == 0
    j = json.loads((tmp_path / "raw" / "C05M17" / "C05M17.npy.json").read_text())
    assert j == {"track": "C05M17", "route": "chip", "lambda_source": "mixed_control"}
    assert (tmp_path / "raw" / "C05M17" / "C05M17.npy").read_bytes() == b"x"
