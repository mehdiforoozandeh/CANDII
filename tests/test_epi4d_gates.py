"""Tests for the Epi4D gates (t405, chunk C11).

No network, no cluster, no MACS2 and no image: the commands that need them are replaced by a fake
runner. The pinned rules (PILOT.md section 0, DESIGN.md section 4) are written out as literals.
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
for _p in (_ROOT / "tools",):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from epi4d import compare_bw as CB  # noqa: E402
from epi4d import gates as G  # noqa: E402

REFS = _ROOT / "cruxvault" / "results" / "t405" / "gates" / "emulation_refs.tsv"
PILOT = _ROOT / "cruxvault" / "results" / "t399" / "pilot" / "closeout"


# ------------------------------------------------------------------ emulation pass rule

def test_emulation_pass_inside_and_at_boundary():
    assert G.emulation_pass(0.95, 0.90, 0.05, 0.10)
    assert G.emulation_pass(0.90, 0.90, 0.10, 0.10)          # equal on both: pass
    assert G.emulation_pass(0.90, 0.90, -0.10, 0.10)         # the sign of lfc does not matter
    assert G.emulation_pass(0.90, 0.90, 0.10, -0.10)


def test_emulation_pass_just_outside_boundary():
    assert not G.emulation_pass(0.8999, 0.90, 0.05, 0.10)     # r one step worse
    assert not G.emulation_pass(0.95, 0.90, 0.1001, 0.10)     # |lfc| one step larger
    assert not G.emulation_pass(0.95, 0.90, -0.1001, 0.10)


def test_emulation_pass_nan_fails():
    assert not G.emulation_pass(float("nan"), 0.9, 0.0, 0.1)
    assert not G.emulation_pass(0.95, 0.9, float("nan"), 0.1)
    assert not G.emulation_pass(None, 0.9, 0.0, 0.1)


# ------------------------------------------------------------------ compare_views

def _view(path, arrays, grouped=True):
    with h5py.File(path, "w") as f:
        g = f.create_group("extended") if grouped else f
        for c, v in arrays.items():
            g.create_dataset(c, data=np.asarray(v, np.uint32))
        if grouped:
            s = f.create_group("starts")
            for c, v in arrays.items():
                s.create_dataset(c, data=np.zeros((len(v), 2), np.uint16))
    return path


def test_compare_views_identical_and_scaled(tmp_path):
    rng = np.random.default_rng(1)
    a = {"chr1": rng.poisson(5, 2000), "chr2": rng.poisson(3, 1000)}
    a["chr1"][100:120] += 200  # peaks: the top 1% of 3000 bins is 30 bins
    h_a = _view(tmp_path / "a.h5", a)
    same = G.compare_views(h_a, h_a, h_a)
    assert same["pearson_r"] == pytest.approx(1.0)
    assert same["peak_log2_ratio"] == pytest.approx(0.0)
    assert same["n_top_bins"] == 30 and same["n_bins"] == 3000
    h_b = _view(tmp_path / "b.h5", {c: 2 * v for c, v in a.items()}, grouped=False)  # t400 layout
    dbl = G.compare_views(h_b, h_a, h_a)
    assert dbl["pearson_r"] == pytest.approx(1.0)
    assert dbl["peak_log2_ratio"] == pytest.approx(1.0)


def test_compare_views_values_by_hand(tmp_path):
    x = np.array([0, 1, 2, 3, 100] + [0] * 95)  # 100 bins: the top 1% is bin 4
    y = np.array([0, 1, 2, 3, 50] + [0] * 95)
    h_x, h_y = _view(tmp_path / "x.h5", {"chr1": x}), _view(tmp_path / "y.h5", {"chr1": y})
    res = G.compare_views(h_x, h_y, h_x)
    assert res["peak_log2_ratio"] == pytest.approx(1.0)  # log2(100 / 50)
    assert res["pearson_r"] == pytest.approx(float(np.corrcoef(x, y)[0, 1]))


def test_compare_views_uses_shared_chromosomes_cut_to_shortest(tmp_path):
    h_a = _view(tmp_path / "a.h5", {"chr1": np.arange(10), "chrM": [5, 5], "chr2": [1, 2, 3]})
    h_b = _view(tmp_path / "b.h5", {"chr1": np.arange(12), "chr2": [1, 2, 3]})
    res = G.compare_views(h_a, h_b, h_a)
    assert res["n_bins"] == 13  # chr1 cut to 10, chr2 3, chrM not shared and not a main chrom


def test_emulation_gate_on_synthetic_views(tmp_path):
    rng = np.random.default_rng(7)
    lam = rng.gamma(0.5, 10, 4000)
    pr1, pr2 = rng.poisson(lam / 2), rng.poisson(lam / 2)
    base = pr1 + pr2
    paths = {k: _view(tmp_path / f"{k}.h5", {"chr1": v}) for k, v in
             {"base": base, "pr1": pr1, "pr2": pr2, "real": base,
              "good": base + rng.poisson(0.01, 4000), "bad": rng.poisson(lam * 0.3)}.items()}
    ok = G.emulation_gate(paths["good"], paths["real"], paths["base"], paths["pr1"], paths["pr2"])
    assert ok["pass"]
    bad = G.emulation_gate(paths["bad"], paths["real"], paths["base"], paths["pr1"], paths["pr2"])
    assert not bad["pass"]


# ------------------------------------------------------------------ gate (b)

def test_gate_b_on_small_bedgraph(tmp_path):
    # chr1: 4 bins (100 bp). MACS2 pileup: 0-30 = 2, 30-60 = 5, 60-100 = 1 (bin centres 12, 37,
    # 62, 87 read 2, 5, 1, 1). chr2: 2 bins, not in the bedGraph, so 0.
    bdg = tmp_path / "p.bdg"
    bdg.write_text("chr1\t0\t30\t2\nchr1\t30\t60\t5\nchr1\t60\t100\t1\n")
    good = _view(tmp_path / "good.h5", {"chr1": [2, 5, 1, 1], "chr2": [0, 0]})
    res = G.gate_b(good, bdg)
    assert res["pass"] and res["n_bins"] == 6 and res["n_differing"] == 0
    bad = _view(tmp_path / "bad.h5", {"chr1": [2, 5, 2, 1], "chr2": [0, 3]})
    res = G.gate_b(bad, bdg)
    assert not res["pass"] and res["n_differing"] == 2 and res["max_abs_diff"] == 3.0


# ------------------------------------------------------------------ gate (a)

def test_gate_a_verdict_threshold():
    cmp = {"signal p-value": {"pearson": 0.99}, "fold change over control": {"pearson": 0.995}}
    assert G.gate_a_verdict(cmp, "H3K27ac")["pass"] is True     # 0.99 is a pass (>=)
    cmp["signal p-value"]["pearson"] = 0.98999
    assert G.gate_a_verdict(cmp, "H3K27ac")["pass"] is False
    assert G.gate_a_verdict({"signal p-value": {"pearson": 1.0}}, "CTCF")["pass"] is False
    d = G.gate_a_verdict({"read-depth normalized signal": {"pearson": 0.9,
                                                            "spearman_2M_sample": 0.7}}, "DNase-seq")
    assert d["pass"] is None and d["diagnostic_spearman"] == 0.7


def test_pick_tracks_newest_encode4_widest_replicates():
    def f(acc, ot, title, ver, reps, **kw):
        d = dict(accession=acc, output_type=ot, file_format="bigWig", assembly="GRCh38",
                 status="released", href=f"/files/{acc}/@@download/{acc}.bigWig",
                 md5sum="m" + acc, biological_replicates=reps,
                 analyses=[{"title": title, "pipeline_version": ver}])
        d.update(kw)
        return d
    files = [f("A1", "signal p-value", "ENCODE3 GRCh38", "1.0", [1, 2]),
             f("A2", "signal p-value", "ENCODE4 v1.8.1 GRCh38", "1.8.1", [1]),
             f("A3", "signal p-value", "ENCODE4 v1.8.1 GRCh38", "1.8.1", [1, 2]),
             f("A4", "fold change over control", "ENCODE4 v1.8.1 GRCh38", "1.8.1", [1, 2]),
             f("A5", "fold change over control", "ENCODE4 v1.8.1 GRCh38", "1.8.1", [1, 2],
               status="archived")]
    got = G.pick_tracks(files, "H3K27ac")
    assert [(t["output_type"], t["accession"]) for t in got] == [
        ("signal p-value", "A3"), ("fold change over control", "A4")]
    assert got[0]["url"].endswith("/files/A3/@@download/A3.bigWig")
    assert G.pick_tracks(files, "DNase-seq") == []


def test_ctl_subsample_rule():
    assert G.ctl_subsample(10_000_000, 150_000_000) == 0
    assert G.ctl_subsample(10_000_000, 264_535_621) == 200_000_000   # ENCSR000AMI in the pilot
    assert G.ctl_subsample(50_000_000, 300_000_000) == 250_000_000


def test_bin_means_partial_cover():
    # one interval 10-40 value 2 over 2 bins: bin 0 covers 15 bases, bin 1 covers 15 bases
    got = CB.bin_means_from_intervals([(10, 40, 2.0)], 2)
    assert got.tolist() == pytest.approx([2 * 15 / 25, 2 * 15 / 25])
    assert CB.bin_means_from_intervals([], 3).tolist() == [0, 0, 0]


def test_spearman_matches_average_rank_definition():
    x = np.array([1, 2, 2, 3, 5.0])
    y = np.array([2, 1, 4, 4, 9.0])
    assert CB.spearman(x, y) == pytest.approx(float(np.corrcoef([1, 2.5, 2.5, 4, 5],
                                                                [2, 1, 3.5, 3.5, 5])[0, 1]))


# ------------------------------------------------------------------ filtered count

def _samstats(exp, bam, arm):
    """The recorded samstats.qc text of one pilot filter output (closeout/samstats_base.tsv)."""
    with open(PILOT / "samstats_base.tsv", newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["experiment"] == exp and r["bam"] == bam and r["arm"] == arm]
    return "\n".join(r["samstats_line"] for r in rows) + "\n"


def test_flagstat_total_on_recorded_samstats_and_flagstat():
    assert G.flagstat_total(_samstats("ENCSR000AMH", "ENCFF179LZK.bam", "base")) == 12001935
    assert G.flagstat_total(_samstats("ENCSR000AMH", "ENCFF179LZK.bam", "mapq0")) == 15201683
    fs = "11575032 + 0 in total (QC-passed reads + QC-failed reads)\n0 + 0 secondary\n"
    assert G.flagstat_total(fs) == 11575032
    with pytest.raises(ValueError):
        G.flagstat_total("0 + 0 secondary\n")


def _fc_case(tmp_path, exp, rep_bams, theirs):
    """m, cfg, meta for filtered_count with recorded samstats as ours and flagstat text as theirs."""
    inputs, fq, fs = [], {}, {}
    for i, ((unf, flt), n) in enumerate(zip(rep_bams, theirs), start=1):
        inputs += [{"role": "unfiltered", "file": f"{unf}.bam", "replicate": str(i)},
                   {"role": "filtered", "file": f"{flt}.bam", "replicate": str(i)}]
        q = tmp_path / f"{unf}.samstats.qc"
        q.write_text(_samstats(exp, f"{unf}.bam", "base"))
        fq[f"{unf}.bam"] = str(q)
        f = tmp_path / f"{flt}.flagstat.qc"
        f.write_text(f"{n} + 0 in total (QC-passed reads + QC-failed reads)\n")
        fs[f"{flt}.bam"] = str(f)
    m = {"measurement_id": f"ENCODE.{exp}.pooled", "inputs": inputs,
         "pipeline_version": "v", "assay_row": {}}
    cfg = {"work": str(tmp_path / "work"), "store": str(tmp_path / "store"), "dl": str(tmp_path),
           "chrsz": "x", "threads": 4}
    meta = {"paired_end": False, "filter_qc": fq, "released_flagstat": fs}
    return m, cfg, meta


def _no_run(*a, **k):
    raise AssertionError("no command may run when both counts are given")


_no_run.mem_gb = 14.0


def test_filtered_count_exact_pilot_replicates(tmp_path):
    # ENCSR000AMH: ours 12,001,935 and 14,428,377; ENCODE the same (filtered_counts_vs_encode.tsv)
    m, cfg, meta = _fc_case(tmp_path, "ENCSR000AMH",
                            [("ENCFF179LZK", "F1"), ("ENCFF976ACY", "F2")], [12001935, 14428377])
    res = G.filtered_count(m, cfg, meta, runner=_no_run)
    assert res["pass"] is True and res["n_checked"] == 2 and res["n_exact"] == 2
    assert res["max_abs_diff"] == 0


def test_filtered_count_dnase_mismatch_fails(tmp_path):
    # ENCSR006XED: ours 10,423,282, ENCODE 11,575,032 (PILOT.md section 3)
    m, cfg, meta = _fc_case(tmp_path, "ENCSR006XED", [("ENCFF788WSX", "F1")], [11575032])
    res = G.filtered_count(m, cfg, meta, runner=_no_run)
    assert res["pass"] is False and res["replicates"][0]["diff"] == -1151750


def test_filtered_count_runs_flagstat_when_missing(tmp_path):
    m, cfg, meta = _fc_case(tmp_path, "ENCSR000AMH", [("ENCFF179LZK", "F1")], [12001935])
    meta["released_flagstat"] = {}
    calls = []

    def runner(cmd, step, view="base", cwd=None, image=False):
        calls.append((step, image))
        out = cmd.split(" > ")[1].split(".part")[0]
        Path(out).write_text("12001935 + 0 in total (QC-passed reads + QC-failed reads)\n")
    runner.mem_gb = 14.0
    res = G.filtered_count(m, cfg, meta, runner=runner)
    assert calls == [("filtered_count_flagstat", True)]
    assert res["pass"] is True


def test_filtered_count_without_pairs_is_not_applicable(tmp_path):
    m = {"measurement_id": "x.pooled", "inputs": [{"role": "filtered", "file": "a.bam",
                                                    "replicate": "1"}]}
    cfg = {"work": str(tmp_path), "store": str(tmp_path), "dl": str(tmp_path)}
    res = G.filtered_count(m, cfg, {}, runner=_no_run)
    assert res["pass"] is None and res["n_checked"] == 0


def test_version_verdicts():
    res = G.version_verdicts([
        {"pipeline_version": "v1.5.1", "n_checked": 2, "n_exact": 2},
        {"pipeline_version": "v1.5.1", "n_checked": 1, "n_exact": 1},
        {"pipeline_version": "v3.0.0", "n_checked": 2, "n_exact": 1},
        {"pipeline_version": "v9", "n_checked": 0, "n_exact": 0}])
    assert res["v1.5.1"] == {"n_replicates": 3, "n_exact": 3, "pass": True}
    assert res["v3.0.0"]["pass"] is False
    assert res["v9"]["pass"] is None


def test_filter_args_follow_assays_table():
    chip = {"mapq": "30", "multimapping": "0", "filter_chrs": "none"}
    a = G.filter_args(chip, True, "/c", 4, 14.0)
    assert " --paired-end" in a and "--mapq-thresh 30" in a and "--multimapping 0" in a
    dnase = {"mapq": "10", "multimapping": "0", "filter_chrs": "chrM,chrEBV"}
    assert "--filter-chrs chrM chrEBV" in G.filter_args(dnase, False, "/c", 4, 14.0)


# ------------------------------------------------------------------ reproduction (fake runner)

def test_reproduction_control_runs_gate_b_only(tmp_path):
    store, work = tmp_path / "store", tmp_path / "work"
    mid = "ENCODE.ENCSR000AMI.pooled"
    vdir = store / mid
    vdir.mkdir(parents=True)
    h = _view(vdir / "base.v1.h5", {"chr1": [2, 5, 1, 1]})
    with h5py.File(h, "a") as f:
        f.attrs["ext_shift"], f.attrs["ext_extsize"] = 0, 150
    cmds = []

    def runner(cmd, step, view="base", cwd=None, image=False):
        cmds.append((step, cmd))
        Path(cwd, "base_treat_pileup.bdg").write_text("chr1\t0\t30\t2\nchr1\t30\t60\t5\n"
                                                      "chr1\t60\t100\t1\n")
    runner.mem_gb = 14.0
    m = {"measurement_id": mid, "assay": "control", "assay_class": "control",
         "assay_row": {"assay_class": "control"}, "source": "ENCODE", "accession": "ENCSR000AMI"}
    cfg = {"store": str(store), "work": str(work)}
    meta = {"views": {"base": "/w/base.tagAlign.gz"}}
    res = G.reproduction(m, cfg, meta, runner=runner)
    assert res["pass"] is True and res["gate_b"]["n_differing"] == 0
    assert res["gate_a"]["pass"] is None
    assert [s for s, _ in cmds] == ["macs2_pileup"]
    assert "--shift 0 --extsize 150 --keep-dup all -B" in cmds[0][1] and "SPMR" not in cmds[0][1]


def test_signal_command_chip_and_accessibility():
    cfg = {"chrsz": "/r/chrsz"}
    meta = {"views": {"base": "/w/b.ta.gz"}, "fraglen": 180, "lines": {"base": 10_000_000}}
    cmeta = {"views": {"base": "/w/c.ta.gz"}, "lines": {"base": 264_535_621}, "paired_end": True}
    chip = G.signal_command({"measurement_id": "m", "assay_row": {"assay_class": "narrow_histone"}},
                            cfg, meta, cmeta, "/o", 14.0)
    assert "encode_task_macs2_signal_track_chip.py) /w/b.ta.gz /w/c.ta.gz --fraglen 180" in chip
    assert "--ctl-subsample 200000000" in chip and "--ctl-paired-end" in chip
    atac = G.signal_command({"measurement_id": "m", "assay_row": {"assay_class": "accessibility"}},
                            cfg, meta, None, "/o", 14.0)
    assert "encode_task_macs2_signal_track_atac.py" in atac and "--smooth-win 150" in atac


# ------------------------------------------------------------------ emulation reference table

def test_emulation_refs_rows():
    with open(REFS, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert tuple(rows[0]) == G.REF_COLUMNS
    kinds = {}
    for r in rows:
        kinds[r["kind"]] = kinds.get(r["kind"], 0) + 1
    assert kinds.get("crop36", 0) + kinds.get("crop50", 0) == 83
    assert kinds.get("se", 0) + kinds.get("se_testbed", 0) == 49
    assert kinds.get("pe2se_pilot", 0) == 2
    assert len(rows) == 83 + 49 + 2 == 134
    assert {r["base_reads_state"] for r in rows} <= set(G.REF_STATES)
    assert len({r["row"] for r in rows}) == 134


def test_parse_index_and_tars():
    idx = G.parse_index([
        "/x/index/onion-work__000.txt:drwxr-x--- u/g 0 2026-11-11 16:38 onion/work/E/\n",
        "/x/index/onion-work__000.txt:-rw-r----- u/g 42 2026-11-11 16:35 onion/work/E/base/rep1.tagAlign.gz\n"])
    assert idx == {"onion/work/E/base/rep1.tagAlign.gz": ("onion-work__000.tar", 42)}
    t = G.parse_tars(["total 1\n", "-rw-r----- 1 u g 1000 Nov 17 08:07 onion-work__000.tar\n"])
    assert t == {"onion-work__000.tar": 1000}


def test_no_cluster_paths_in_gate_code():
    for p in ("gates.py", "compare_bw.py"):
        text = (_ROOT / "tools" / "epi4d" / p).read_text()
        for bad in ("localscratch", "/scratch/mforooz", "compbio-lab", "def-maxwl"):
            assert bad not in text, (p, bad)
