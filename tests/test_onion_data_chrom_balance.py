"""t403: the truncated-mate single-end fallback, the chromosome-balance guard and the store scan."""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import pytest

for _p in (Path(__file__).resolve().parents[1] / "tools",):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from onion_data import chrom_balance as CB  # noqa: E402
from onion_data import fastq_uniform as F  # noqa: E402

SIZES = {**{f"chr{i}": 1000 for i in range(1, 23)}, "chrX": 1000, "chrY": 1000}


def _f(acc, bio, pe="", mate=""):
    return {"accession": acc, "md5": "0" * 32, "bytes": 10, "run_type": "x", "read_length": 76,
            "paired_end": pe, "paired_with": mate, "bio_rep": bio, "tech_rep": 1,
            "platform": "HiSeq", "flowcell": "", "lane": "", "status": "released", "url": ""}


#: ENCSR806XIU's shape: replicate 1 paired-end (read 2 truncated), replicate 2 single-end
FJ = {"experiment": "ENCSRTRU", "note": "", "files": [
    _f("ENCFFA1", 1, "1", "ENCFFA2"), _f("ENCFFA2", 1, "2", "ENCFFA1"),
    _f("ENCFFB1", 2), _f("ENCFFB2", 2)]}


def _scan(state):
    return lambda path: {"complete": state[Path(path).name.split(".")[0]], "records": 10,
                         "trailing_garbage_bytes": 0}


def test_truncated_mate_turns_its_replicate_single_end_from_the_complete_mate():
    reps = F.unit_reps(FJ, "pooled")
    state = {"ENCFFA1": True, "ENCFFA2": False, "ENCFFB1": True, "ENCFFB2": True}
    got = F.single_end_for_truncated_mates(reps, "/fq", "ENCSRTRU", scan=_scan(state))
    assert reps[0]["r1"] == ["ENCFFA1"] and reps[0]["r2"] == []
    assert reps[0]["mates_dropped"] == ["ENCFFA2"]
    assert got == {"rep1": {"kept": ["ENCFFA1"], "mates_dropped": ["ENCFFA2"],
                            "pairs": [{"truncated": "ENCFFA2", "kept": "ENCFFA1"}]}}
    assert reps[1]["r1"] == ["ENCFFB1", "ENCFFB2"]              # single-end replicate untouched
    arm = F.arm_settings(FJ, reps, "base")
    assert arm["paired_end_per_rep"] == [False, False]
    assert arm["run_type"] == "single-ended"
    d = F.build_input_json({"row": "1", "experiment": "ENCSRTRU", "assay": "H3K4me2",
                            "assay_class": "narrow_histone", "unit": "pooled", "arm": "base"},
                           FJ, "/g.tsv", "/fq", reps=reps)
    assert d["chip.paired_end"] is False
    assert d["chip.fastqs_rep1_R1"] == ["/fq/ENCSRTRU/ENCFFA1.fastq.gz"]
    assert not any(k.endswith("_R2") for k in d)
    with pytest.raises(F.NotApplicable):                          # se would repeat the base
        F.arm_settings(FJ, reps, "se")


def test_truncated_read_1_keeps_read_2_and_complete_or_both_truncated_pairs_are_left_alone():
    reps = F.unit_reps(FJ, "pooled")
    st = {"ENCFFA1": False, "ENCFFA2": True, "ENCFFB1": True, "ENCFFB2": True}
    F.single_end_for_truncated_mates(reps, "/fq", "ENCSRTRU", scan=_scan(st))
    assert reps[0]["r1"] == ["ENCFFA2"] and reps[0]["mates_dropped"] == ["ENCFFA1"]
    for st in ({"ENCFFA1": True, "ENCFFA2": True}, {"ENCFFA1": False, "ENCFFA2": False}):
        reps = F.unit_reps(FJ, "pooled")
        assert F.single_end_for_truncated_mates(
            reps, "/fq", "ENCSRTRU", scan=_scan({**st, "ENCFFB1": True, "ENCFFB2": True})) == {}
        assert reps[0]["r2"] == ["ENCFFA2"]


def test_balance_and_judge_fail_a_missing_chromosome_and_ignore_chry():
    depth = {c: 100 for c in SIZES}
    depth["chrY"] = 0                                             # female: never judged
    j = CB.judge(CB.balance(depth, SIZES))
    assert j["ok"] and j["failing"] == []
    depth.update(chr11=0, chr12=10)                               # a cut genome
    j = CB.judge(CB.balance(depth, SIZES))
    assert not j["ok"] and j["failing"] == ["chr11", "chr12"] and j["worst_chrom"] == "chr11"
    depth = {c: 100 for c in SIZES}
    depth["chrX"] = 50                                            # one X: passes
    assert CB.judge(CB.balance(depth, SIZES))["ok"]


def _ta(path, per_chrom):
    with gzip.open(path, "wt") as fh:
        for c, n in per_chrom.items():
            for i in range(n):
                fh.write(f"{c}\t{i}\t{i + 50}\tN\t1000\t+\n")


def test_guard_refuses_a_cut_replicate_and_passes_an_even_one(tmp_path):
    sizes = tmp_path / "sizes.json"
    sizes.write_text(json.dumps(SIZES))
    reps = [{"rep": 1}, {"rep": 2}]
    even = {c: 20 for c in SIZES}
    _ta(tmp_path / "rep2.tagAlign.gz", even)
    _ta(tmp_path / "rep1.tagAlign.gz", even)
    res = F.chrom_balance_guard(tmp_path, reps, sizes)
    assert res["rep1"]["ok"] and res["rep2"]["ok"]
    _ta(tmp_path / "rep1.tagAlign.gz", {c: (20 if c in ("chr1", "chr2", "chr3") else 0)
                                        for c in SIZES} | {f"chr{i}": 20 for i in range(1, 11)})
    with pytest.raises(SystemExit, match="chr11"):
        F.chrom_balance_guard(tmp_path, reps, sizes)
    refused = json.loads((tmp_path / F.REFUSED_BALANCE).read_text())
    assert not refused["rep1"]["ok"] and refused["rep2"]["ok"]


def test_scan_writes_one_line_per_row(tmp_path):
    h5py = pytest.importorskip("h5py")
    import numpy as np
    meas = tmp_path / "m"
    for name, cut in (("ok.pooled.uniform.base", False), ("cut.br1.uniform.base", True)):
        (meas / name).mkdir(parents=True)
        with h5py.File(meas / name / "counts.h5", "w") as f:
            for c in SIZES:
                v = 0 if (cut and c in ("chr15", "chr16")) else 3
                f[c] = np.full(SIZES[c] // 25, v, dtype=np.uint32)
    out = tmp_path / "scan.tsv"
    assert CB.scan(meas, out, tmp_path / "per.tsv", sizes=SIZES) == 1
    rows = {ln.split("\t")[0]: ln.split("\t") for ln in out.read_text().splitlines()[1:]}
    assert rows["ok.pooled.uniform.base"][1] == "1"
    assert rows["cut.br1.uniform.base"][1] == "0" and rows["cut.br1.uniform.base"][4] == "chr15,chr16"


def test_read_sizes_takes_the_store_layout_and_a_flat_map(tmp_path):
    store = tmp_path / "store.json"
    store.write_text(json.dumps({"schema": 1, "build": "GRCh38", "chrom_sizes": SIZES}))
    flat = tmp_path / "flat.json"
    flat.write_text(json.dumps(SIZES))
    assert CB.read_sizes(store) == SIZES == CB.read_sizes(flat)


def test_harvested_accepts_complete_outputs_and_rejects_a_short_file(tmp_path):
    _ta(tmp_path / "rep1.tagAlign.gz", {"chr1": 3})
    n = (tmp_path / "rep1.tagAlign.gz").stat().st_size
    (tmp_path / "HARVEST.tsv").write_text(f"name\tsrc\tbytes\tmd5\nrep1.tagAlign.gz\t/x\t{n}\tm\n")
    assert not F.harvested(tmp_path)                              # no metadata.json, arm.json yet
    (tmp_path / "metadata.json").write_text("{}")
    (tmp_path / "arm.json").write_text("{}")
    assert F.harvested(tmp_path) and F.harvest_names(tmp_path) == ["rep1.tagAlign.gz"]
    (tmp_path / "rep1.tagAlign.gz").write_bytes(b"x")
    assert not F.harvested(tmp_path)


def test_cut_score_fails_a_pooled_mix_of_a_cut_and_a_complete_replicate():
    depth = {c: 100 for c in SIZES}
    assert CB.judge(CB.balance(depth, SIZES))["cut_score"] == 1.0
    mixed = {c: (280 if int(c[3:] if c[3:].isdigit() else 99) <= 10 else 100) for c in SIZES}
    j = CB.judge(CB.balance(mixed, SIZES))
    assert j["failing"] == [] and not j["ok"]                      # passes the floor, fails the cut
    assert j["cut_score"] >= CB.MAX_CUT and j["cut_at"]          # a flat step ties: the first split
    noisy = {c: 100 * (1.4 if i % 2 else 0.7) for i, c in enumerate(SIZES)}
    assert CB.judge(CB.balance(noisy, SIZES))["ok"]                # uneven but not a cut


def test_an_archived_mate_makes_its_replicate_single_end_from_read_1():
    fj = {"experiment": "ENCSRARC", "note": "", "files": [
        _f("ENCFFC1", 2, "1", "ENCFFC9"), _f("ENCFFD1", 2, "1", "ENCFFD9")]}   # mates archived
    reps = F.unit_reps(fj, "pooled", ["ENCFFC1", "ENCFFD1"])
    assert reps == [{"rep": 1, "bio_rep": 2, "tech_reps": [1], "r1": ["ENCFFC1", "ENCFFD1"],
                     "r2": [], "mates_not_released": ["ENCFFC9", "ENCFFD9"]}]
    arm = F.arm_settings(fj, reps, "base")
    assert arm["run_type"] == "single-ended" and arm["mixed_run_types"] == ""
    with pytest.raises(F.NotApplicable):
        F.arm_settings(fj, reps, "se")
    assert F.arm_settings(fj, reps, "crop36")["crop_length"] == 36
