"""Tests for the filtered-count check on `our_filter` bases (t405, chunk C16; decision A38).

No cluster and no image: the commands that need them are replaced by a runner that fails if
called. Pass rule (PILOT.md section 0, decision A8): our count equals ENCODE's exactly.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from epi4d import build as B  # noqa: E402
from epi4d import catalogue as C  # noqa: E402
from epi4d import gates as G  # noqa: E402

MID = "ENCODE.ENCSRTEST.pooled"


def _no_run(*a, **k):
    raise AssertionError("no command may run when our count is on disk")


_no_run.mem_gb = 14.0


def _samstats(n: int) -> str:
    return f"{n} + 0 in total (QC-passed reads + QC-failed reads)\n0 + 0 secondary\n"


def _case(tmp_path, reps, *, qc_in="meta", base_source="our_filter"):
    """reps: [(ours, encode_filtered_reads string or None for no column)]."""
    cfg = {"work": str(tmp_path / "work"), "store": str(tmp_path / "store"),
           "dl": str(tmp_path / "dl"), "chrsz": "x", "threads": 4}
    inputs, fq = [], {}
    for i, (ours, ref) in enumerate(reps, start=1):
        row = {"role": "unfiltered", "file": f"U{i}.bam", "replicate": str(i)}
        if ref is not None:
            row["encode_filtered_reads"] = ref
        inputs.append(row)
        if ours is None:
            continue
        d = (tmp_path / "qc") if qc_in == "meta" else (Path(cfg["work"]) / MID / f"rep{i}" / "base")
        d.mkdir(parents=True, exist_ok=True)
        q = d / f"U{i}.nodup.samstats.qc"
        q.write_text(_samstats(ours))
        if qc_in == "meta":
            fq[f"U{i}.bam"] = str(q)
    m = {"measurement_id": MID, "inputs": inputs, "base_source": base_source,
         "pipeline_version": "v1.7.0", "assay_row": {}}
    meta = {"paired_end": False, "filter_qc": fq, "released_flagstat": {}}
    return m, cfg, meta


def test_exact_counts_pass(tmp_path):
    m, cfg, meta = _case(tmp_path, [(3066857, "3066857"), (8041644, "8041644")])
    res = G.filtered_count(m, cfg, meta, runner=_no_run)
    assert res["pass"] is True and res["n_checked"] == 2 and res["n_exact"] == 2
    assert res["max_abs_diff"] == 0 and res["advisory"] is True
    assert [r["status"] for r in res["replicates"]] == ["checked", "checked"]


def test_off_by_one_fails(tmp_path):
    m, cfg, meta = _case(tmp_path, [(3066857, "3066858")])
    res = G.filtered_count(m, cfg, meta, runner=_no_run)
    assert res["pass"] is False and res["replicates"][0]["diff"] == -1


def test_empty_column_is_no_reference_not_failure(tmp_path):
    m, cfg, meta = _case(tmp_path, [(None, ""), (None, "")])
    res = G.filtered_count(m, cfg, meta, runner=_no_run)
    assert res["pass"] is None and res["n_checked"] == 0
    assert res["status"] == "no_reference" and res["n_no_reference"] == 2
    assert [r["status"] for r in res["replicates"]] == ["no_reference", "no_reference"]


def test_mixed_reference_checks_only_the_referenced_replicate(tmp_path):
    m, cfg, meta = _case(tmp_path, [(100, "100"), (None, "")])
    res = G.filtered_count(m, cfg, meta, runner=_no_run)
    assert res["pass"] is True and res["n_checked"] == 1 and res["n_no_reference"] == 1
    assert "status" not in res


def test_ours_read_from_prep_base_filter_dir(tmp_path):
    m, cfg, meta = _case(tmp_path, [(500, "500")], qc_in="prep")
    assert meta["filter_qc"] == {}
    res = G.filtered_count(m, cfg, meta, runner=_no_run)
    assert res["pass"] is True and res["replicates"][0]["ours"] == 500


def test_our_filter_ignores_filtered_rows(tmp_path):
    # a filtered inputs row must not trigger samtools flagstat on an undownloaded BAM
    m, cfg, meta = _case(tmp_path, [(7, "7")])
    m["inputs"].append({"role": "filtered", "file": "F1.bam", "replicate": "1"})
    res = G.filtered_count(m, cfg, meta, runner=_no_run)
    assert res["pass"] is True and res["replicates"][0]["theirs"] == 7


def test_run_gates_selection():
    both = {"base_source": "released_filtered",
            "inputs": [{"role": "filtered"}, {"role": "unfiltered"}]}
    ours = {"base_source": "our_filter",
            "inputs": [{"role": "unfiltered", "encode_filtered_reads": ""}]}
    old = {"base_source": "our_filter", "inputs": [{"role": "unfiltered"}]}
    noseq = {"base_source": "noseq_filter",
             "inputs": [{"role": "noseq", "encode_filtered_reads": "5"}]}
    assert B.has_both_bams(both) and not B.has_encode_count(both)
    assert B.has_encode_count(ours) and not B.has_both_bams(ours)
    assert not B.has_encode_count(old) and not B.has_encode_count(noseq)


def test_failed_gates_splits_advisory():
    res = {"reproduction": {"pass": True},
           "filtered_count": {"pass": False, "advisory": True}}
    assert B.failed_gates(res) == ([], ["filtered_count"])
    res["filtered_count"] = {"pass": False}
    assert B.failed_gates(res) == (["filtered_count"], [])


@pytest.mark.skipif(not (_ROOT / "configs" / "epi4d_v1" / "inputs.tsv").exists(),
                    reason="no epi4d_v1 catalogue")
def test_catalogue_delivers_encode_filtered_reads():
    cat = C.load(_ROOT / "configs" / "epi4d_v1")
    rows = cat.tables["inputs"]
    assert "encode_filtered_reads" in cat.headers["inputs"]
    mid = next(r["unit_id"] for r in rows
               if r["role"] == "unfiltered" and r["encode_filtered_reads"]
               and cat.build_spec.get(r["unit_id"], {}).get("base_source") == "our_filter")
    m = cat.measurement(mid)
    unf = [r for r in m["inputs"] if r["role"] == "unfiltered"]
    assert unf and all("encode_filtered_reads" in r for r in unf)
    assert B.has_encode_count(m)
