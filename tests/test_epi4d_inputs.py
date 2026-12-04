"""Tests for the Epi4D input resolver (t405, chunk C6).

Part 1 runs rules 1 to 5 of the plan on recorded API answers (ENCODE search rows and EpiATLAS
listings, in the shape the APIs return them) for 6 measurements of the core fixture catalogue:
ENCODE ChIP-seq single-end and paired-end, their control, ATAC-seq, DNase-seq and EpiATLAS
paired-end ChIP-seq. Part 2 checks the tracked tables in configs/epi4d_v1. No network.
"""
from __future__ import annotations

import csv
import hashlib
import re
import sys
from collections import Counter
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from epi4d import catalogue, ids, inputs, registry  # noqa: E402

FIX = _ROOT / "tests" / "fixtures" / "epi4d" / "catalogue"
CAT = _ROOT / "configs" / "epi4d_v1"
CHS, CHP, CTL = "ENCSR900CHS", "ENCSR900CHP", "ENCSR900CTL"
ATC, DNS, OOS = "ENCSR900ATC", "ENCSR900DNS", "ENCSR900OOS"
EPI_UUID = "0a1b2c3d-0000-4000-8000-000000000001"
EPI_MID = f"EpiATLAS.IHECRE00009001.1_{EPI_UUID}.pooled"
EGAR = "EGAR00009000001"


def mid(acc):
    return f"ENCODE.{acc}.pooled"


def _an(aid, title, ver):
    return [{"@id": f"/analyses/{aid}/", "title": title, "pipeline_version": ver, "status": "released"}]


def bam(acc, ds, otype, reps, an, rt="single-ended", size=10**9, date="2021-01-01"):
    return {"accession": acc, "md5sum": hashlib.md5(acc.encode()).hexdigest(), "file_size": size,
            "dataset": f"/experiments/{ds}/", "output_type": otype, "biological_replicates": reps,
            "analyses": an, "mapped_run_type": rt, "mapped_read_length": 36,
            "href": f"/files/{acc}/@@download/{acc}.bam", "date_created": date}


V161 = _an("ENCAN900A01", "ENCODE4 v1.6.1 GRCh38", "1.6.1")
V191 = _an("ENCAN900A02", "ENCODE4 v1.9.1 GRCh38", "1.9.1")
V200 = _an("ENCAN900A03", "ENCODE4 v2.0.0 GRCh38", "2.0.0")
DN3 = _an("ENCAN900A04", "ENCODE4 v3.0.0-alpha.2 GRCh38", "3.0.0-alpha.2")
OLD = _an("ENCAN900A05", "ENCODE3 GRCh38", None)
CTLAN = _an("ENCAN900A06", "ENCODE4 v1.6.1 GRCh38", "1.6.1")
OOSAN = _an("ENCAN900A07", "ENCODE4 v1.9.1 GRCh38", "1.9.1")

BAMS = [
    # ChIP-seq SE, 2 replicates, v1.6.1; an older ENCODE3 analysis must lose
    bam("ENCFF900C01", CHS, "alignments", [1], V161), bam("ENCFF900C02", CHS, "alignments", [2], V161),
    bam("ENCFF900C03", CHS, "unfiltered alignments", [1], V161),
    bam("ENCFF900C04", CHS, "unfiltered alignments", [2], V161),
    bam("ENCFF900C05", CHS, "alignments", [1, 2], OLD),
    # ChIP-seq PE, v1.9.1 and a newer v2.0.0 that only has an unfiltered BAM (no filtered: loses)
    bam("ENCFF900P01", CHP, "alignments", [1], V191, rt="paired-ended"),
    bam("ENCFF900P02", CHP, "unfiltered alignments", [1], V191, rt="paired-ended"),
    bam("ENCFF900P03", CHP, "unfiltered alignments", [1], V200, rt="paired-ended"),
    # control in scope (used by the SE ChIP) and one out of scope (used by the PE ChIP)
    bam("ENCFF900T01", CTL, "alignments", [1], CTLAN), bam("ENCFF900T02", CTL, "unfiltered alignments", [1], CTLAN),
    bam("ENCFF900O01", OOS, "alignments", [1], OOSAN, rt="paired-ended"),
    bam("ENCFF900O02", OOS, "unfiltered alignments", [1], OOSAN, rt="paired-ended"),
    # ATAC-seq: the measurement table says PE; the files say PE; version v1.9.1
    bam("ENCFF900A01", ATC, "alignments", [1], V191, rt="paired-ended"),
    bam("ENCFF900A02", ATC, "unfiltered alignments", [1], V191, rt="paired-ended"),
    # DNase-seq v3.0.0-alpha.2
    bam("ENCFF900D01", DNS, "alignments", [1], DN3), bam("ENCFF900D02", DNS, "unfiltered alignments", [1], DN3),
]
BIGWIGS = [
    {"dataset": f"/experiments/{CHS}/", "analyses": V161,
     "derived_from": ["/files/ENCFF900C01/", "/files/ENCFF900C02/", "/files/ENCFF900T01/"]},
    {"dataset": f"/experiments/{CHP}/", "analyses": V191,
     "derived_from": ["/files/ENCFF900P01/", "/files/ENCFF900O01/"]},
]
QC = [{"quality_metric_of": [f"/files/{a}/"], "total_reads": n} for a, n in
      (("ENCFF900C01", 10), ("ENCFF900C02", 12), ("ENCFF900P01", 40), ("ENCFF900T01", 30),
       ("ENCFF900A01", 50))]
FLAGSTAT = [{"quality_metric_of": ["/files/ENCFF900D01/"], "total": 70},
            {"quality_metric_of": ["/files/ENCFF900C01/"], "total": 999}]  # chip metric wins
FASTQS = [{"dataset": f"/experiments/{CHS}/", "platform": {"term_name": "Illumina HiSeq 2000"}}]

EPI_NAME = f"ihec.chipseq.ihec-chipseq-containerv1.1.4.IHECRE00009001.1.{EPI_UUID}.noseq.bam"
CTL_NAME = f"ihec.chipseq.ihec-chipseq-containerv1.1.4.IHECRE00009001.1.{EPI_UUID}.ctl_noseq.bam"
BASE = inputs.EPIATLAS
EPI_URL = f"{BASE}/IHECRE00009001/H3K27ac/{EPI_NAME}"
CTL_URL = f"{BASE}/IHECRE00009001/Input/{CTL_NAME}"


def epi_index():
    exps = [{"epirr_id": "IHECRE00009001.1", "epirr_id_without_version": "IHECRE00009001",
             "uuid": EPI_UUID, "data_generating_centre": "Centre Delta", "experiment_type": "H3K27ac",
             "inputs_ctl": EGAR, "software_version": "ihec-chipseq-containerv1.1.4", "paired_end": "true"}]
    qc = [{"uuid": EPI_UUID, "nodup_flagstat_qc:total": "45000000",
           "ctl_nodup_flagstat_qc:total": "33000000"}]
    listings = {("IHECRE00009001", "H3K27ac"): {EPI_NAME: "a" * 32},
                ("IHECRE00009001", "Input"): {CTL_NAME: "b" * 32}}
    return inputs.EpiIndex(exps, qc, [], listings, {EPI_URL: 2_500_000_000, CTL_URL: 2_300_000_000})


def encode_index():
    return inputs.EncodeIndex(BAMS, BIGWIGS, QC, FLAGSTAT, FASTQS, [])


def fixture_measurements():
    _, rows = catalogue.read_tsv(FIX / "measurements.tsv")
    keep = {mid(a) for a in (CHS, CHP, CTL, ATC, DNS)} | {EPI_MID}
    return [r for r in rows if r["measurement_id"] in keep]


def assays():
    _, rows = catalogue.read_tsv(FIX / "assays.tsv")
    return {r["assay"]: r for r in rows}


def run(sample=()):
    ms = fixture_measurements()
    assert len(ms) == 6
    inp, spec, unres, _ = inputs.build(ms, assays(), encode_index(), epi_index(), sample=set(sample))
    return {r["measurement_id"]: r for r in spec}, inp, unres


def files_of(inp, unit):
    return sorted((r["file"], r["role"], r["in_scope"]) for r in inp if r["unit_id"] == unit)


# ------------------------------------------------------------------------------- rule 1

def test_rule1_base_source():
    spec, _, unres = run()
    assert unres == []
    assert spec[mid(CHS)]["base_source"] == "released_filtered"
    assert spec[mid(CHS)]["pipeline_version"] == "v1.6.1"  # ENCODE4 beats ENCODE3
    assert spec[mid(CHP)]["base_source"] == "released_filtered"
    assert spec[mid(ATC)]["base_source"] == "released_filtered"
    assert spec[mid(DNS)]["base_source"] == "our_filter"
    assert spec[EPI_MID]["base_source"] == "noseq_filter"
    assert inputs.base_source_for("ENCODE", "chip-seq-pipeline2", "ENCODE4 v2.0.0 GRCh38") == "our_filter"
    assert inputs.base_source_for("ENCODE", "chip-seq-pipeline2", "ENCODE3 GRCh38") == "our_filter"
    assert inputs.base_source_for("ENCODE", "dnase-seq-pipeline", "ENCODE4 v1.6.1 GRCh38") == "our_filter"


# ------------------------------------------------------------------------------- rule 2

def test_rule2_files_per_measurement():
    spec, inp, _ = run()
    # SE ChIP, not sampled: filtered only, one per replicate
    assert files_of(inp, mid(CHS)) == [("ENCFF900C01.bam", "filtered", "1"),
                                       ("ENCFF900C02.bam", "filtered", "1")]
    # PE ChIP: filtered + unfiltered of the same analysis
    assert files_of(inp, mid(CHP)) == [("ENCFF900P01.bam", "filtered", "1"),
                                       ("ENCFF900P02.bam", "unfiltered", "1")]
    # accessibility: filtered + unfiltered
    assert [x[1] for x in files_of(inp, mid(ATC))] == ["filtered", "unfiltered"]
    # our_filter: the unfiltered BAM only
    assert files_of(inp, mid(DNS)) == [("ENCFF900D02.bam", "unfiltered", "1")]
    # EpiATLAS: the noseq.bam, md5 from the listing, bytes from HEAD
    (r,) = [r for r in inp if r["unit_id"] == EPI_MID]
    assert (r["file"], r["role"], r["md5"], r["bytes"]) == (EPI_NAME, "noseq", "a" * 32, 2_500_000_000)


def test_rule2_sample10_adds_unfiltered():
    _, inp, _ = run(sample={mid(CHS)})
    assert [x[1] for x in files_of(inp, mid(CHS))] == ["filtered", "filtered", "unfiltered", "unfiltered"]


def test_rule2_missing_unfiltered():
    bams = [b for b in BAMS if b["accession"] != "ENCFF900D02"]
    enc = inputs.EncodeIndex(bams, BIGWIGS, QC, FLAGSTAT, FASTQS, [])
    ms = fixture_measurements()
    _, spec, unres, _ = inputs.build(ms, assays(), enc, epi_index(), sample=set())
    assert mid(DNS) not in {r["measurement_id"] for r in spec}
    (u,) = [u for u in unres if u["measurement_id"] == mid(DNS)]
    assert u["in_build_spec"] == "0" and "unfiltered" in u["reason"]


# ------------------------------------------------------------------------------- rule 3

def test_rule3_sample10():
    ms = [{"measurement_id": f"X.m{i:04d}.pooled", "assay": a, "source": s, "run_type": rt}
          for i, (a, s, rt) in enumerate([("H3K4me3", "ENCODE", "SE")] * 125 + [("ATAC-seq", "ENCODE", "PE")] * 34
                                         + [("H3K27ac", "EpiATLAS", "PE")] * 15 + [("control", "ENCODE", "SE")] * 4)]
    got = inputs.draw_sample10(ms)
    assert len(got) == inputs.half_up(0.1 * len(ms)) == 18
    assert got == inputs.draw_sample10(list(reversed(ms)))  # order-independent
    # each stratum keeps its smallest seeds first: 13 + 3 + 2 + 0 = 18 (half-up of 12.5, 3.4, 1.5, 0.4)
    for a, k in (("H3K4me3", 13), ("ATAC-seq", 3), ("H3K27ac", 2)):
        stratum = sorted((m["measurement_id"] for m in ms if m["assay"] == a), key=ids.seed)
        assert set(stratum[:k]) <= got
        assert not set(stratum[k:]) & got
    assert inputs.half_up(0.1 * 5421) == 542


def test_rule3_sample10_tops_up_in_seed_order():
    ms = [{"measurement_id": f"Y.m{i}.pooled", "assay": f"a{i}", "source": "ENCODE", "run_type": "SE"}
          for i in range(30)]  # 30 strata of 1: each rounds to 0, the top-up adds 3
    got = inputs.draw_sample10(ms)
    assert got == set(sorted((m["measurement_id"] for m in ms), key=ids.seed)[:3])


# ------------------------------------------------------------------------------- rule 4

def test_rule4_views_and_pe2se_source():
    spec, _, _ = run(sample={mid(CHS)})
    assert spec[mid(CHP)]["pe2se_source"] == "unfiltered" and "pe2se" in spec[mid(CHP)]["views"]
    assert spec[EPI_MID]["pe2se_source"] == "filtered" and "pe2se" in spec[EPI_MID]["views"]
    assert spec[mid(CHS)]["pe2se_source"] == "" and "pe2se" not in spec[mid(CHS)]["views"]
    assert spec[mid(CHS)]["views"].split(",") == registry.views_for(
        {"assay_class": "narrow_histone", "run_type": "SE", "read_length": "76"}, True)
    assert spec[mid(CHS)]["sample10"] == "1" and spec[mid(CHP)]["sample10"] == "0"
    # 36 bp reads: no crop36, no crop50 (decision A44)
    assert spec[mid(DNS)]["views"].split(",") == ["base", "depth50", "depth25", "depth10", "nodedup"]


def test_a44_unknown_read_length_resolved_from_files():
    """An ENCODE measurement with an unknown catalogue read length takes the shortest
    mapped_read_length of its files (36 bp here), so it gets no crop."""
    ms = fixture_measurements()
    for m in ms:
        if m["measurement_id"] == mid(CHP):
            assert m["read_length"] == "100"
            m["read_length"] = "unknown"
    _, spec, _, _ = inputs.build(ms, assays(), encode_index(), epi_index(), sample=set())
    views = {r["measurement_id"]: r for r in spec}[mid(CHP)]["views"]
    assert "crop36" not in views and "crop50" not in views
    assert inputs.resolved_read_length("76", ["36"]) == "76"
    assert inputs.resolved_read_length("unknown", ["50", "36"]) == "36"
    assert inputs.resolved_read_length("", ["50", None]) == "unknown"
    assert inputs.resolved_read_length("unknown", []) == "unknown"


def test_rule4_run_type_resolved_from_files():
    ms = fixture_measurements()
    for m in ms:
        if m["measurement_id"] == mid(ATC):
            m["run_type"] = "unknown"
    _, spec, _, _ = inputs.build(ms, assays(), encode_index(), epi_index(), sample=set())
    row = {r["measurement_id"]: r for r in spec}[mid(ATC)]
    assert "pe2se" in row["views"].split(",") and row["pe2se_source"] == "unfiltered"
    assert inputs.resolved_run_type(["SE", "PE"], "mixed") == "mixed"
    assert inputs.resolved_run_type([], "unknown") == "unknown"


def test_rule6_covariates():
    spec, _, _ = run()
    assert spec[mid(CHS)]["depth_reads"] == "22"  # 10 + 12, the ChIP metric over flagstat
    assert spec[mid(DNS)]["depth_reads"] == "70"  # flagstat when no pipeline metric
    assert spec[mid(CHP)]["depth_reads"] == "40"
    assert spec[mid(CHS)]["platform"] == "Illumina HiSeq 2000"
    assert spec[mid(CHP)]["platform"] == "unknown"
    assert spec[mid(ATC)]["aligner"] == "bowtie2" and spec[mid(CHS)]["aligner"] == "bwa"
    assert spec[EPI_MID]["depth_reads"] == "45000000" and spec[EPI_MID]["centre"] == "Centre Delta"
    assert spec[EPI_MID]["pipeline_version"] == "v1.1.4"


# ------------------------------------------------------------------------------- rule 5

def test_rule5_controls():
    spec, inp, _ = run()
    assert spec[mid(CHS)]["control_unit"] == mid(CTL)  # in scope: no extra row
    assert spec[mid(CHP)]["control_unit"] == mid(OOS)
    assert files_of(inp, mid(OOS)) == [("ENCFF900O01.bam", "filtered", "0")]  # filtered only
    ctl_epi = ids.measurement_id(f"EpiATLAS|ctl:{EGAR}")
    assert spec[EPI_MID]["control_unit"] == ctl_epi
    assert files_of(inp, ctl_epi) == [(CTL_NAME, "noseq", "0")]
    assert spec[mid(ATC)]["control_unit"] == "" and spec[mid(CTL)]["control_unit"] == ""


def test_rule5_unresolved_control_drops_ctlmix():
    bams = [b for b in BAMS if b["dataset"] != f"/experiments/{OOS}/"]
    enc = inputs.EncodeIndex(bams, BIGWIGS, QC, FLAGSTAT, FASTQS, [])
    _, spec, unres, _ = inputs.build(fixture_measurements(), assays(), enc, epi_index(), sample=set())
    row = {r["measurement_id"]: r for r in spec}[mid(CHP)]
    assert row["control_unit"] == "" and "ctlmix25" not in row["views"]
    (u,) = [u for u in unres if u["measurement_id"] == mid(CHP)]
    assert u["in_build_spec"] == "1" and u["reason"].startswith("control")


def test_built_fixture_passes_catalogue_check(tmp_path):
    spec, inp, _ = run()
    ms = fixture_measurements()
    for name in ("assays", "views"):
        (tmp_path / f"{name}.tsv").write_text((FIX / f"{name}.tsv").read_text())
    inputs.write_tsv(tmp_path / "measurements.tsv", catalogue.TABLES["measurements"], ms)
    inputs.write_tsv(tmp_path / "inputs.tsv", catalogue.TABLES["inputs"], inp)
    inputs.write_tsv(tmp_path / "build_spec.tsv", catalogue.TABLES["build_spec"],
                     [spec[k] for k in sorted(spec)])
    err, _ = catalogue.load(tmp_path).check()
    assert [e for e in err if "cell_key" not in e] == []


def test_bytes_summary():
    _, inp, _ = run()
    rows = inputs.bytes_summary(inp, lambda r: r["unit_id"].split(".", 1)[0])
    assert rows[-1]["source"] == "total"
    assert rows[-1]["bytes"] == sum(int(r["bytes"]) for r in inp)
    assert rows[-1]["n_files"] == len(inp)


# ------------------------------------------------------------------------------- tracked tables

def _read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def tracked():
    if not (CAT / "build_spec.tsv").exists():
        pytest.fail("configs/epi4d_v1/build_spec.tsv is missing")
    return (_read(CAT / "measurements.tsv"), _read(CAT / "build_spec.tsv"), _read(CAT / "inputs.tsv"),
            _read(_ROOT / "cruxvault/results/t405/inputs/unresolved.tsv"))


def test_tracked_every_measurement_accounted(tracked):
    ms, spec, _, unres = tracked
    have = {r["measurement_id"] for r in spec} | {r["measurement_id"] for r in unres
                                                  if r["in_build_spec"] == "0"}
    assert {r["measurement_id"] for r in ms} <= have
    assert not {r["measurement_id"] for r in spec} & {r["measurement_id"] for r in unres
                                                       if r["in_build_spec"] == "0"}


def test_tracked_ids_md5_bytes(tracked):
    ms, spec, inp, _ = tracked
    assert all(r["measurement_id"] == ids.measurement_id(r["uid"]) for r in ms)
    hexre = re.compile(r"^[0-9a-f]{32}$")
    assert all(hexre.match(r["md5"]) for r in inp)
    assert all(r["bytes"].isdigit() and int(r["bytes"]) > 0 for r in inp)
    assert all(r["unit_id"] in {m["measurement_id"] for m in ms} for r in inp if r["in_scope"] == "1")


def test_tracked_sample10(tracked):
    ms, spec, _, unres = tracked
    target = inputs.draw_sample10(ms)
    assert len(target) == 542 and len(ms) == 5421
    gone = {r["measurement_id"] for r in unres if r["in_build_spec"] == "0"}
    marked = {r["measurement_id"] for r in spec if r["sample10"] == "1"}
    assert marked == target - gone
    assert Counter(r["sample10"] for r in spec)["1"] == 542 - len(target & gone)


def test_tracked_catalogue_check(tracked):
    err, _ = catalogue.load(CAT).check()
    assert [e for e in err if e.startswith(("inputs", "build_spec"))] == []


def test_rule1_analysis_fallback_for_our_filter():
    # newest analysis v1.7.0 (our_filter) has only a redacted filtered BAM: fall back to ENCODE3
    v170 = _an("ENCAN900A08", "ENCODE4 v1.7.0 GRCh38", "1.7.0")
    bams = [b for b in BAMS if b["dataset"] != f"/experiments/{CHS}/"] + [
        bam("ENCFF900R01", CHS, "redacted alignments", [1], v170),
        bam("ENCFF900R02", CHS, "redacted alignments", [1], OLD),
        bam("ENCFF900R03", CHS, "redacted unfiltered alignments", [1], OLD)]
    enc = inputs.EncodeIndex(bams, BIGWIGS, QC, FLAGSTAT, FASTQS, [])
    _, spec, unres, _ = inputs.build(fixture_measurements(), assays(), enc, epi_index(), sample=set())
    row = {r["measurement_id"]: r for r in spec}[mid(CHS)]
    assert (row["base_source"], row["pipeline_version"]) == ("our_filter", "ENCODE3 GRCh38")
    (u,) = [u for u in unres if u["measurement_id"] == mid(CHS)]
    assert u["in_build_spec"] == "1" and u["reason"].startswith("analysis fallback")


def test_rule5_in_scope_control_unresolved():
    bams = [b for b in BAMS if b["dataset"] != f"/experiments/{CTL}/"]
    enc = inputs.EncodeIndex(bams, BIGWIGS, QC, FLAGSTAT, FASTQS, [])
    _, spec, unres, _ = inputs.build(fixture_measurements(), assays(), enc, epi_index(), sample=set())
    row = {r["measurement_id"]: r for r in spec}[mid(CHS)]
    assert row["control_unit"] == "" and "ctlmix50" not in row["views"]
    assert {u["measurement_id"]: u["in_build_spec"] for u in unres} == {mid(CTL): "0", mid(CHS): "1"}


def test_a38_encode_filtered_reads():
    _, inp, _ = run(sample={mid(CHS)})
    by = {r["file"]: r for r in inp}
    assert by["ENCFF900D02.bam"]["encode_filtered_reads"] == "70"  # our_filter: DNase replicate 1
    assert by["ENCFF900C03.bam"].get("encode_filtered_reads", "") == ""  # released_filtered
    assert by["ENCFF900C01.bam"].get("encode_filtered_reads", "") == ""


def test_a38_tracked_column(tracked):
    _, spec, inp, _ = tracked
    our = {r["measurement_id"] for r in spec if r["base_source"] == "our_filter"
           and r["measurement_id"].startswith("ENCODE.")}
    for r in inp:
        v = r["encode_filtered_reads"]
        assert v == "" or v.isdigit()
        if v:
            assert r["unit_id"] in our and r["role"] == "unfiltered"
