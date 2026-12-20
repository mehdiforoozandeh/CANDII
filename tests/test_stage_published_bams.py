"""stage_published_bams.run_type_verdict: which catalog/BAM run-type disagreements refuse.

DNase aligns every released run as sequenced, so any disagreement refuses. ENCODE4 ChIP aligns a
paired replicate single-end when its mates are cropped or archived (ENCSR539TKY), so only that one
direction is accepted on the ChIP route. A single-end catalog with a paired BAM refuses on both.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "onion_data"))
import stage_published_bams as S  # noqa: E402


def test_agreement_is_accepted_on_both_routes():
    for pipe in ("dnase", "chip"):
        for pe in (True, False):
            assert S.run_type_verdict(pipe, pe, pe) is None


def test_dnase_refuses_a_paired_catalog_with_a_single_end_bam():
    assert S.run_type_verdict("dnase", True, False) is not None


def test_chip_accepts_a_paired_catalog_with_a_single_end_bam():
    assert S.run_type_verdict("chip", True, False) is None


def test_both_routes_refuse_a_single_end_catalog_with_a_paired_bam():
    for pipe in ("dnase", "chip"):
        assert S.run_type_verdict(pipe, False, True) is not None


def test_pooled_frag_len_is_the_rounded_mean_of_the_published_values():
    reps = [{"published_qc": {"frag_len": "210"}}, {"published_qc": {"frag_len": "260"}}]
    assert S.pooled_frag_len(reps) == 235


def test_pooled_frag_len_is_none_when_a_replicate_has_no_published_value():
    reps = [{"published_qc": {"frag_len": "210"}}, {"published_qc": {"frag_len": ""}}]
    assert S.pooled_frag_len(reps) is None


def _cat_row(acc, ot, bio="1", fmt="bam", asm="GRCh38"):
    return {"file": acc, "file_format": fmt, "output_type": ot, "assembly": asm, "bio_reps": bio,
            "run_type": "", "read_length": "", "platform": "", "paired_end": "", "frag_len": "",
            "nsc": "", "rsc": "", "mapped_reads": ""}


def test_plan_explicit_keeps_both_unfiltered_parents_of_one_filtered_file():
    rows = [_cat_row("F1", "alignments"), _cat_row("U1", "unfiltered alignments"),
            _cat_row("U2", "unfiltered alignments"),
            dict(_cat_row("Q1", "reads", fmt="fastq"), run_type="paired-ended",
                 read_length="36", paired_end="1")]
    (r,) = S.plan_explicit(rows, "F1", ["U1", "U2"], "GRCh38")
    assert [u["file"] for u in r["unfiltered_parts"]] == ["U1", "U2"]
    assert r["filtered"]["file"] == "F1" and r["bio_rep"] == 1


def test_plan_explicit_refuses_a_file_of_the_wrong_output_type():
    rows = [_cat_row("F1", "alignments"), _cat_row("U1", "alignments")]
    try:
        S.plan_explicit(rows, "F1", ["U1"], "GRCh38")
    except SystemExit:
        return
    raise AssertionError("a filtered file named as an unfiltered parent was accepted")
