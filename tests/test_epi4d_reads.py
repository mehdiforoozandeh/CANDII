"""Tests for the Epi4D reads stage (t405, chunk C8): `epi4d.reads` and `epi4d.download`.

No network, no cluster, no container: a recording stub stands in for the shell runner, so each test
checks the command plan of a fixture measurement (tests/fixtures/epi4d/catalogue).
"""
from __future__ import annotations

import ast
import json
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from epi4d import catalogue, download, ids, reads, registry  # noqa: E402

FIX = _ROOT / "tests" / "fixtures" / "epi4d" / "catalogue"
PILOT = _ROOT / "cruxvault" / "results" / "t399" / "pilot" / "pilot_run.py"
CHS = "ENCODE.ENCSR900CHS.pooled"
CHP = "ENCODE.ENCSR900CHP.pooled"
CTL = "ENCODE.ENCSR900CTL.pooled"
ATC = "ENCODE.ENCSR900ATC.pooled"
DNS = "ENCODE.ENCSR900DNS.pooled"
TFS = "ENCODE.ENCSR900TFS.pooled"
BRD = "ENCODE.ENCSR900BRD.pooled"
EPI = "EpiATLAS.IHECRE00009001.1_0a1b2c3d-0000-4000-8000-000000000001.pooled"
EPI_CTL = "EpiATLAS.IHECRE00009001.1_0a1b2c3d-0000-4000-8000-0000000000c0.pooled"

# --------------------------------------------------------------------------- filter strings

T = " --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G"
FILTER = {  # (pilot kind, paired-end, arm) -> the pilot's argument string, chrsz /ref/chrsz.tsv
    ("chip", False, "base"): " --multimapping 0 --dup-marker picard --mapq-thresh 30 --filter-chrs  --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("chip", False, "nodedup"): " --multimapping 0 --dup-marker picard --mapq-thresh 30 --filter-chrs  --chrsz /ref/chrsz.tsv --no-dup-removal --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("chip", False, "mapq0"): " --multimapping 0 --dup-marker picard --mapq-thresh 0 --filter-chrs  --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("chip", True, "base"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 30 --filter-chrs  --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("chip", True, "nodedup"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 30 --filter-chrs  --chrsz /ref/chrsz.tsv --no-dup-removal --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("chip", True, "mapq0"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 0 --filter-chrs  --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("control", False, "base"): " --multimapping 0 --dup-marker picard --mapq-thresh 30 --filter-chrs  --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("control", False, "nodedup"): " --multimapping 0 --dup-marker picard --mapq-thresh 30 --filter-chrs  --chrsz /ref/chrsz.tsv --no-dup-removal --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("control", False, "mapq0"): " --multimapping 0 --dup-marker picard --mapq-thresh 0 --filter-chrs  --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("control", True, "base"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 30 --filter-chrs  --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("control", True, "nodedup"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 30 --filter-chrs  --chrsz /ref/chrsz.tsv --no-dup-removal --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("control", True, "mapq0"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 0 --filter-chrs  --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("atac", False, "base"): " --multimapping 4 --dup-marker picard --mapq-thresh 30 --filter-chrs chrM --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("atac", False, "nodedup"): " --multimapping 4 --dup-marker picard --mapq-thresh 30 --filter-chrs chrM --chrsz /ref/chrsz.tsv --no-dup-removal --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("atac", False, "mapq0"): " --multimapping 0 --dup-marker picard --mapq-thresh 0 --filter-chrs chrM --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("atac", True, "base"): " --paired-end --multimapping 4 --dup-marker picard --mapq-thresh 30 --filter-chrs chrM --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("atac", True, "nodedup"): " --paired-end --multimapping 4 --dup-marker picard --mapq-thresh 30 --filter-chrs chrM --chrsz /ref/chrsz.tsv --no-dup-removal --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("atac", True, "mapq0"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 0 --filter-chrs chrM --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("dnase", False, "base"): " --multimapping 0 --dup-marker picard --mapq-thresh 10 --filter-chrs chrM chrEBV --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("dnase", False, "nodedup"): " --multimapping 0 --dup-marker picard --mapq-thresh 10 --filter-chrs chrM chrEBV --chrsz /ref/chrsz.tsv --no-dup-removal --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("dnase", False, "mapq0"): " --multimapping 0 --dup-marker picard --mapq-thresh 0 --filter-chrs chrM chrEBV --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("dnase", True, "base"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 10 --filter-chrs chrM chrEBV --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("dnase", True, "nodedup"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 10 --filter-chrs chrM chrEBV --chrsz /ref/chrsz.tsv --no-dup-removal --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
    ("dnase", True, "mapq0"): " --paired-end --multimapping 0 --dup-marker picard --mapq-thresh 0 --filter-chrs chrM chrEBV --chrsz /ref/chrsz.tsv --mito-chr-name chrM --nth 4 --mem-gb 14.0 --picard-java-heap 10G",
}
KIND_ASSAY = {"chip": "H3K27ac", "control": "control", "atac": "ATAC-seq", "dnase": "DNase-seq"}


@pytest.fixture(scope="module")
def cat():
    return catalogue.load(FIX)


@pytest.fixture
def cfg(tmp_path):
    r = tmp_path / "root"
    return {"cluster": "test", "root": str(r), "store": str(r / "store"), "work": str(r / "work"),
            "dl": str(r / "dl"), "reads": str(r / "reads"), "logs": str(r / "logs"),
            "code": str(r / "code"), "runtime": "singularity", "runtime_version": "x",
            "sif": "/img/chip.sif", "sif_sha256": "0" * 64, "image_ref": "docker://x@sha256:0",
            "chrsz": "/ref/chrsz.tsv", "umap_k36": "/ref/k36.bed.gz",
            "umap_k50": "/ref/k50.bed.gz", "conda_sh": "x", "env_counts": "x", "env_macs": "x",
            "sbatch_flags": [], "threads": 4, "download_streams": 1}


REPAIR_COUNTS = {"read_length": 151, "tolerance_bp": 5, "unmapped_kept": 0, "rule_read_length": 3,
                 "rule_tlen": 1, "rule_tlen_changed_length": 0, "proper_minus_outside_tolerance": 0}


class Stub:
    """Records every step instead of running it. Captured line counts and fraglens read 100; the
    paired-end probe reads `probe`."""

    def __init__(self, probe="1", read_len="100\n"):
        self.rec, self.fetched, self.removed, self.captured, self.probe = [], [], [], [], probe
        self.read_len = read_len

    def run(self, step):
        self.rec.append(("run", step.name, step.view, step.cmd, step.image))

    def call(self, step):
        self.rec.append(("call", step.name, step.view, step.args, False))

    def capture(self, cmd, image=False):
        self.captured.append(cmd)
        if "noseq_repair.json" in cmd:
            return json.dumps(REPAIR_COUNTS)
        if "gzip -dc" in cmd and "head -n" in cmd:   # the A44 read-length probe
            return self.read_len
        return self.probe if "samtools view -f 1" in cmd else "100\n"

    def fetch(self, row, dl_dir):
        self.fetched.append(row["file"])
        return {}

    def remove(self, paths):
        self.removed.extend(str(p) for p in paths)

    def names(self, view=None):
        return [r[1] for r in self.rec if view is None or r[2] == view]

    def cmds(self, name):
        return [r[3] for r in self.rec if r[1] == name]


def _ready_control(cfg, unit, paired_end=False, n=1000):
    w = Path(cfg["work"]) / unit
    w.mkdir(parents=True, exist_ok=True)
    (w / "meta.json").write_text(json.dumps({"lines": {"base": n}, "paired_end": paired_end}))
    rd = Path(cfg["reads"]) / unit
    rd.mkdir(parents=True, exist_ok=True)
    (rd / "base.tagAlign.gz").write_bytes(b"")


def _long(cat, mid):
    """A fixture measurement with 100 bp reads and both crops requested (decision A44)."""
    m = cat.measurement(mid)
    m["read_length"] = "100"
    m["views"] = [v for v in registry.VIEW_ORDER if v in set(m["views"]) | {"crop36", "crop50"}]
    return m


def _prep(cat, cfg, mid, views=None, stub=None, ctl=True, m=None, **kw):
    m = m or cat.measurement(mid)
    if ctl and m["control_unit"] and not (Path(cfg["work"]) / m["control_unit"]).exists():
        _ready_control(cfg, m["control_unit"])
    stub = stub or Stub()
    meta = reads.prepare(m, cfg, m["views"] if views is None else views, runner=stub, **kw)
    return stub, meta


# --------------------------------------------------------------------------- tests

@pytest.mark.parametrize("key", sorted(FILTER))
def test_filter_args_equal_pilot_literals(cat, cfg, key):
    kind, pe, arm = key
    row = cat.assays[KIND_ASSAY[kind]]
    assert reads.filter_args(row, pe, arm, cfg) == FILTER[key]


def test_filter_literals_match_pilot_source(cat, cfg):
    """The literal table is the pilot's own filter_args, run from its source text."""
    src = PILOT.read_text()
    fn = next(n for n in ast.parse(src).body
              if isinstance(n, ast.FunctionDef) and n.name == "filter_args")
    g = {"CHRSZ": "/ref/chrsz.tsv", "NTH": 4, "MEM_GB": 14.0}
    exec(ast.get_source_segment(src, fn), g)
    for (kind, pe, arm), want in FILTER.items():
        assert g["filter_args"]({"kind": kind}, pe, arm) == want


def test_released_filtered_runs_no_filter_pass(cat, cfg):
    for mid in (CHS, TFS, CTL, BRD):
        s, meta = _prep(cat, cfg, mid)
        assert not [n for n in s.names() if n.startswith("filter_")], mid
        assert "bam2ta_base" in s.names()
        assert meta["base_source"] == "released_filtered"


def test_chip_se_plan(cat, cfg):
    m = _long(cat, CHS)
    s, meta = _prep(cat, cfg, CHS, m=m)
    assert sorted(s.fetched) == ["ENCFF900CC1.bam", "ENCFF900CC2.bam"]
    assert s.names().count("bam2ta_base") == 2          # 2 replicates
    assert s.names().count("xcor") == 2 + 2             # 2 replicates + crop36, crop50
    assert "xcor_r1" not in s.names("xcor")              # single-end
    assert meta["fraglen"] == 100 and meta["fraglen_source"] == "released_filtered"
    assert meta["view_fraglen"] == {"crop36": 100, "crop50": 100}
    # one spr per view part: the 2 ctlmix views have a ChIP part and a control part
    assert s.names().count("spr") == len(m["views"]) + 2
    assert s.names().count("join_halves") == 4
    assert sorted(meta["halves"]) == sorted(m["views"])
    assert [r[1] for r in s.rec if r[0] == "call"] == ["crop", "crop"]
    crop = [r[3] for r in s.rec if r[0] == "call"]
    assert crop[0][2:] == (36, "/ref/k36.bed.gz", False) and crop[1][2:] == (50, "/ref/k50.bed.gz", False)
    assert s.names().count("ctlmix") == 4 and meta["pending"] == {}
    assert meta["ctlmix"]["ctlmix25"]["p_ctl"] == pytest.approx(0.25 * 100 / 1000)
    assert set(meta["reads"]) == {"base"} and s.names().count("keep_reads") == 1
    assert sorted(s.removed) == sorted(str(Path(cfg["dl"]) / f) for f in
                                       ("ENCFF900CC1.bam", "ENCFF900CC1.bam.md5ok",
                                        "ENCFF900CC2.bam", "ENCFF900CC2.bam.md5ok"))
    assert json.loads((Path(cfg["work"]) / CHS / "meta.json").read_text()) == meta
    assert (Path(cfg["store"]) / CHS / "steps_prep.tsv").exists()


def test_chip_pe_sample10_plan(cat, cfg):
    s, meta = _prep(cat, cfg, CHP)
    n = s.names()
    assert "filter_base" not in n
    assert n.count("filter_nodedup") == 1 and n.count("filter_mapq0") == 1
    assert n.count("bam2ta_nodedup") == 1 and n.count("bam2ta_mapq0") == 1
    assert meta["fraglen_source"] == "nodedup_filtered"
    assert "xcor_r1" in s.names("xcor")
    assert " --paired-end" in s.cmds("filter_nodedup")[0]
    assert " --paired-end" in s.cmds("bam2ta_base")[0]
    # pe2se from the unfiltered BAM: both mates, renamed, SE filter, SE xcor
    se = s.cmds("pe2se_se_bam")[0]
    assert "ENCFF900BB2.bam" in se and "-f 64" not in se and "RN=1" in se
    assert s.cmds("filter_pe2se")[0].endswith(FILTER[("chip", False, "base")] + " --out-dir "
                                              + str(Path(cfg["work"]) / CHP / "rep1/pe2se/filter"))
    assert "--no-dup-removal" in s.cmds("filter_pe2se_nodedup")[0]
    assert meta["pe2se_source"] == "unfiltered" and meta["view_fraglen"]["pe2se"] == 100
    assert meta["pe2se_replicates"] == ["1"] and meta["pe2se_depth"] == 100
    assert meta["paired_end"] is True and meta["paired_end_views"]["pe2se"] is False
    assert set(meta["reads"]) == {"base", "nodedup", "mapq0", "pe2se"}
    assert set(meta["inputs_md5"]) == {"filtered", "unfiltered"}


def test_chip_without_unfiltered_input_skips_nodedup_filter(cat, cfg):
    s, meta = _prep(cat, cfg, TFS)
    assert "filter_nodedup" not in s.names()
    assert "--chip-seq-type tf" in s.cmds("xcor")[0]


def test_atac_plan(cat, cfg):
    s, meta = _prep(cat, cfg, ATC)
    n = s.names()
    assert "filter_base" not in n and n.count("filter_nodedup") == 1
    assert "xcor" not in n and meta["fraglen"] is None and meta["view_fraglen"] == {}
    assert "ctlmix" not in n
    assert "--disable-tn5-shift" not in s.cmds("bam2ta_base")[0]      # Tn5 shift for ATAC
    assert "--disable-tn5-shift" not in s.cmds("bam2ta_pe2se")[0]
    assert s.cmds("filter_nodedup")[0].count("--multimapping 4") == 1


def test_dnase_our_filter_plan(cat, cfg):
    s, meta = _prep(cat, cfg, DNS)
    assert s.names().count("filter_base") == 1 and s.names().count("filter_nodedup") == 1
    want = FILTER[("dnase", False, "base")]
    assert want in s.cmds("filter_base")[0]
    assert s.cmds("bam2ta_base")[0].count("--disable-tn5-shift") == 1
    assert meta["inputs_md5"] == {"unfiltered": "7cad60d7ef00f293ca8dcc894dc2f5e9"}


def test_epiatlas_noseq_plan(cat, cfg):
    s, meta = _prep(cat, cfg, EPI)
    n = s.names()
    assert n.count("filter_base") == 1 and " --paired-end" in s.cmds("filter_base")[0]
    assert meta["fraglen_source"] == "nodedup_filtered"
    se = s.cmds("pe2se_se_bam")[0]
    assert "samtools view -h -f 64" in se and "RN=0" in se       # read 1 of the filtered pairs
    assert FILTER[("chip", False, "base")] in s.cmds("filter_pe2se")[0]
    assert meta["pe2se_source"] == "filtered"
    assert any(EPI_CTL in c for c in s.cmds("ctlmix"))


def test_epiatlas_noseq_repair_plan(cat, cfg):
    """A43: one repair per noseq file, before every filter that reads it; the repaired BAM goes
    with the inputs; the counts reach meta.json."""
    s, meta = _prep(cat, cfg, EPI)
    rep = Path(cfg["work"]) / EPI / "rep1" / "noseq_repair" / "repaired.bam"
    n = s.names()
    assert n.count("noseq_repair") == 1 and n.index("noseq_repair") < n.index("filter_base")
    c = s.cmds("noseq_repair")[0]
    assert c.startswith("samtools view -h ") and "-v L=151 -v T=5" in c and "samtools view -@ 4 -b" in c
    for name in ("filter_base", "filter_nodedup", "pe2se_se_bam"):
        assert str(rep) in s.cmds(name)[0], name
        assert str(Path(cfg["dl"])) not in s.cmds(name)[0], name
    assert meta["noseq_repair"] == {"read_length": 151, "tolerance_bp": reads.REPAIR_TLEN_TOL_BP,
                                    "files": {m["file"]: REPAIR_COUNTS for m in
                                              cat.measurement(EPI)["inputs"]}}
    assert str(rep) in s.removed


def test_noseq_repair_needs_a_read_length(cat, cfg):
    for bad in ("unknown", "", "0", "75.5"):
        m = cat.measurement(EPI)
        m["read_length"] = bad
        with pytest.raises(ValueError, match="noseq_repair needs"):
            _prep(cat, cfg, EPI, m=m)


def test_noseq_repair_skipped_once_readers_done(cat, cfg):
    """With the counts kept and every reader done, the repair is not rerun (BAM deleted)."""
    m = cat.measurement(EPI)
    _ready_control(cfg, m["control_unit"])
    plan = reads.Plan(m, cfg, m["views"], {r["file"]: True for r in m["inputs"]}, None)
    step = next(x for x in plan.steps if x.name == "noseq_repair")
    readers = [x for x in plan.steps if x is not step and str(plan.repair[m["inputs"][0]["file"]]["bam"]) in x.cmd]
    assert {x.name for x in readers} == {"filter_base", "filter_nodedup", "pe2se_se_bam"}
    assert not step.done()
    cnt = plan.repair[m["inputs"][0]["file"]]["counts"]
    cnt.parent.mkdir(parents=True)
    cnt.write_text("{}")
    assert not step.done()                       # readers not done, BAM missing
    for x in readers:
        x.done_if = lambda: True
    assert step.done()


# --------------------------------------------------------------------------- A43 repair awk

def _repair(sam, L=50, T=5, tmp_path=None):
    import shutil
    import subprocess
    if shutil.which("awk") is None:
        pytest.skip("no awk")
    cnt = tmp_path / "counts.json"
    r = subprocess.run(["awk", "-v", f"L={L}", "-v", f"T={T}", "-v", f"C={cnt}", reads.REPAIR_AWK],
                       input=sam, text=True, capture_output=True)
    return r, (json.loads(cnt.read_text()) if cnt.exists() else None)


def test_repair_awk_se_and_pe(tmp_path):
    sam = ("@HD\tVN:1.6\n"
           # single-end plus and minus: CIGAR becomes 50M either way
           "s1\t0\tchr1\t100\t37\t1M\t*\t0\t0\tN\t#\n"
           "s2\t16\tchr1\t200\t37\t1M\t*\t0\t0\tN\t#\n"
           # proper pair, fragment 100..249 (TLEN 150); minus mate at 200 -> 200..249 = 50 bp
           "p1\t99\tchr1\t100\t60\t1M\t=\t200\t150\tN\t#\n"
           "p1\t147\tchr1\t200\t60\t1M\t=\t100\t-150\tN\t#\n"
           # proper pair whose TLEN implies a 47 bp minus mate (within 5 bp of L): 47M
           "p2\t99\tchr1\t300\t60\t1M\t=\t400\t147\tN\t#\n"
           "p2\t147\tchr1\t400\t60\t1M\t=\t300\t-147\tN\t#\n"
           # proper pair whose TLEN implies 90 bp (outside tolerance): keeps 50M
           "p3\t99\tchr1\t500\t60\t1M\t=\t600\t190\tN\t#\n"
           "p3\t147\tchr1\t600\t60\t1M\t=\t500\t-190\tN\t#\n"
           # unmapped: untouched
           "u1\t4\t*\t0\t0\t*\t*\t0\t0\tN\t#\n")
    r, cnt = _repair(sam, tmp_path=tmp_path)
    assert r.returncode == 0, r.stderr
    out = r.stdout.splitlines()
    assert out[0] == "@HD\tVN:1.6"
    f = {(x.split("\t")[0], x.split("\t")[1]): x.split("\t") for x in out[1:]}
    cig = {k: v[5] for k, v in f.items()}
    assert cig == {("s1", "0"): "50M", ("s2", "16"): "50M", ("p1", "99"): "50M",
                   ("p1", "147"): "50M", ("p2", "99"): "50M", ("p2", "147"): "47M",
                   ("p3", "99"): "50M", ("p3", "147"): "50M", ("u1", "4"): "*"}
    assert f[("p2", "147")][9] == "N" * 47 and f[("p2", "147")][10] == "#" * 47
    assert f[("s2", "16")][9] == "N" * 50 and f[("s2", "16")][3] == "200"
    assert f[("p1", "147")][8] == "-150" and f[("u1", "4")][9] == "N"   # TLEN and unmapped kept
    # minus 5' end: POS + len - 1 equals the TLEN fragment end for p1 and p2
    assert 200 + 50 - 1 == 100 + 150 - 1 and 400 + 47 - 1 == 300 + 147 - 1
    assert cnt == {"read_length": 50, "tolerance_bp": 5, "unmapped_kept": 1, "rule_read_length": 6,
                   "rule_tlen": 2, "rule_tlen_changed_length": 1,
                   "proper_minus_outside_tolerance": 1}


def test_repair_awk_rejects_a_non_noseq_record(tmp_path):
    sam = "r1\t0\tchr1\t100\t37\t1M\t*\t0\t0\tN\t#\nr2\t0\tchr1\t200\t37\t36M\t*\t0\t0\tA\tI\n"
    r, cnt = _repair(sam, tmp_path=tmp_path)
    assert r.returncode == 3 and "CIGAR 36M" in r.stderr and cnt is None


# --------------------------------------------------------------------------- A44 crops

def test_crop_not_built_when_reads_not_longer_than_k(cat, cfg):
    m = cat.measurement(TFS)                         # 50 bp: crop36 applies, crop50 does not
    assert m["read_length"] == "50" and "crop50" not in m["views"]
    s, meta = _prep(cat, cfg, TFS, views=m["views"] + ["crop50"], m=m)
    assert [r[3][2] for r in s.rec if r[1] == "crop"] == [36]
    assert set(meta["skipped_views"]) == {"crop50"} and "50 bp" in meta["skipped_views"]["crop50"]
    assert "crop50" not in meta["views"] and "crop36" in meta["views"]
    assert meta["read_length"] == 50 and meta["read_length_source"] == "catalogue"
    again = reads.prepare(m, cfg, m["views"] + ["crop50"], runner=Stub())  # complete: no rerun
    assert again == meta


@pytest.mark.parametrize("probe,built", [("100\n", ["crop36", "crop50"]), ("36\n", [])])
def test_crop_waits_for_base_read_length_when_unknown(cat, cfg, probe, built):
    m = cat.measurement(BRD)                         # read length unknown everywhere
    assert m["read_length"] == "unknown" and reads.catalogue_read_length(m) == (None, "unknown")
    s, meta = _prep(cat, cfg, BRD, stub=Stub(probe="0\n", read_len=probe))
    assert sum("head -n 100000" in c for c in s.captured) == 1
    assert sorted({r[2] for r in s.rec if r[1] == "crop"}) == built
    assert meta["read_length"] == int(probe) and meta["read_length_source"] == "base_reads"
    assert sorted(meta["skipped_views"]) == sorted({"crop36", "crop50"} - set(built))
    assert len([r for r in s.rec if r[1] == "crop"]) == len(built)  # crops only in the second pass


def test_catalogue_read_length_falls_back_to_inputs():
    m = {"read_length": "unknown", "inputs": [{"read_length": "76"}, {"read_length": "50"}]}
    assert reads.catalogue_read_length(m) == (50, "inputs")
    assert reads.catalogue_read_length({"read_length": "36", "inputs": []}) == (36, "catalogue")


def test_control_plan(cat, cfg):
    s, meta = _prep(cat, cfg, CTL)
    assert "xcor" not in s.names() and "ctlmix" not in s.names()
    assert meta["fraglen"] is None


def test_unknown_run_type_is_probed_once(cat, cfg):
    s, meta = _prep(cat, cfg, BRD, stub=Stub(probe="0\n"))
    assert sum("samtools view -f 1" in c for c in s.captured) == 1
    assert meta["run_types"] == {"ENCFF900GG1.bam": "SE"}
    assert " --paired-end" not in s.cmds("bam2ta_base")[0]
    rt = json.loads((Path(cfg["work"]) / BRD / "run_types.json").read_text())
    assert rt == {"ENCFF900GG1.bam": False}


def test_ctlmix_waits_for_control(cat, cfg):
    s, meta = _prep(cat, cfg, CHS, ctl=False)
    assert "ctlmix" not in s.names()
    assert set(meta["pending"]) == {"ctlmix25", "ctlmix50"}
    assert "ctlmix25" not in meta["views"]


def test_depth_ladder_is_nested(cat, cfg):
    s, meta = _prep(cat, cfg, CHS)
    thin = s.cmds("thin")
    w = Path(cfg["work"]) / CHS
    assert len(thin) == 3
    assert thin[0].startswith(f"gzip -dc {w}/pooled/base.tagAlign.gz") and "-v f=0.5 " in thin[0]
    assert thin[1].startswith(f"gzip -dc {w}/views/depth50.tagAlign.gz") and "-v f=0.5 " in thin[1]
    assert thin[2].startswith(f"gzip -dc {w}/views/depth25.tagAlign.gz") and "-v f=0.4 " in thin[2]
    for c, v in zip(thin, ("depth50", "depth25", "depth10")):
        assert f"-v s={meta['awk_seeds'][v]} " in c and "-v st=1 " in c
        assert meta["awk_seeds"][v] == meta["seeds"][v] % 2147483647
    # a deeper rung alone still builds its parents, which are not views
    s2, meta2 = _prep(cat, cfg, TFS, views=["base", "depth10"])
    assert len(s2.cmds("thin")) == 3 and sorted(meta2["views"]) == ["base", "depth10"]


def test_pe_depth_draws_per_fragment(cat, cfg):
    s, _ = _prep(cat, cfg, CHP, views=["base", "depth50"])
    assert "-v st=2 " in s.cmds("thin")[0]


def test_seeds_differ_per_view_and_are_stable(cat, cfg):
    s, meta = _prep(cat, cfg, CHS)
    seeds = meta["seeds"]
    assert len(set(seeds.values())) == len(seeds)
    assert seeds["depth50"] == 1993213687 and seeds["base"] == 2900833556
    for v, sd in seeds.items():
        assert sd == ids.seed(ids.view_id(CHS, v, 1))
    spr = s.cmds("spr")
    for v in meta["views"]:
        n = 2 if v.startswith("ctlmix") else 1
        assert sum(f"--pseudoreplication-random-seed {seeds[v]} " in c for c in spr) == n
    s2, meta2 = _prep(cat, cfg.copy() | {"work": cfg["work"] + "2", "store": cfg["store"] + "2"},
                      CHS)
    assert meta2["seeds"] == seeds
    assert seeds != _prep(cat, cfg, TFS)[1]["seeds"]
    mix = s.cmds("ctlmix")[0]
    vid = ids.view_id(CHS, "ctlmix25", 1)
    ctl = [c for c in s.cmds("ctlmix") if "ENCSR900CTL" in c][0]
    assert f"-v s={ids.seed(vid) % 2147483647} " in mix
    assert f"-v s={ids.seed(vid + ':control') % 2147483647} " in ctl
    assert meta["ctlmix"]["ctlmix25"]["awk_seed_control"] == ids.seed(vid + ":control") % 2147483647


def test_image_steps(cat, cfg):
    s, _ = _prep(cat, cfg, CHP)
    img = {r[1]: r[4] for r in s.rec if r[0] == "run"}
    for name in ("bam2ta_base", "filter_nodedup", "thin", "ctlmix", "spr", "xcor",
                 "pe2se_se_bam"):
        assert img[name] is True, name
    assert img["pool"] is False


def test_skip_when_outputs_exist(cat, cfg):
    stub, meta = _prep(cat, cfg, TFS)
    for p in list(meta["views"].values()) + [h for v in meta["halves"].values() for h in v]:
        Path(p).parent.mkdir(parents=True, exist_ok=True)
        Path(p).write_bytes(b"")
    again = Stub()
    meta2 = reads.prepare(cat.measurement(TFS), cfg, cat.measurement(TFS)["views"], runner=again)
    assert meta2 == meta
    assert again.rec == [] and again.fetched == [] and again.captured == []


def test_step_skip_and_lazy_download(cat, cfg):
    """A step whose outputs exist is not run, and an input that only finished steps read is not
    downloaded again."""
    w = Path(cfg["work"]) / TFS
    for p in (w / "rep1/base/base.tagAlign.gz", w / "rep1/xcor/fraglen.txt",
              w / "pooled/base.tagAlign.gz", w / "pooled/base.tagAlign.gz.lines"):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("1\n")
    s, _ = _prep(cat, cfg, TFS, views=["base", "depth50"])
    assert s.fetched == []
    assert s.names() == ["thin", "spr", "spr", "keep_reads"]


def test_keep_inputs(cat, cfg):
    m = cat.measurement(TFS)
    m["keep_inputs"] = True
    stub = Stub()
    reads.prepare(m, cfg, ["base"], runner=stub)
    assert stub.removed == []


def test_bad_requests(cat, cfg):
    m = cat.measurement(CHS)
    with pytest.raises(ValueError, match="pe2se_source"):
        reads.prepare(m, cfg, ["base", "pe2se"], runner=Stub())
    with pytest.raises(ValueError, match="unfiltered or noseq"):
        reads.prepare(m, cfg, ["base", "mapq0"], runner=Stub())
    with pytest.raises(ValueError, match="unknown views"):
        reads.prepare(m, cfg, ["base", "depth5"], runner=Stub())


def test_pe2se_awk_clears_pair_flags(tmp_path):
    import shutil
    import subprocess
    if shutil.which("awk") is None:
        pytest.skip("no awk")
    sam = ("@HD\tVN:1.6\n"
           "r1\t99\tchr1\t100\t60\t50M\t=\t300\t250\tA\tI\n"
           "r1\t147\tchr1\t300\t60\t50M\t=\t100\t-250\tA\tI\n"
           "r2\t73\tchr1\t500\t40\t50M\t=\t500\t0\tA\tI\n")
    out = subprocess.run(["awk", "-v", "RN=1", reads.PE2SE_AWK], input=sam, text=True,
                         capture_output=True, check=True).stdout.splitlines()
    assert out[0] == "@HD\tVN:1.6"
    f = [line.split("\t") for line in out[1:]]
    assert [(x[0], x[1], x[6], x[7], x[8]) for x in f] == [
        ("r1/1", "0", "*", "0", "0"), ("r1/2", "16", "*", "0", "0"), ("r2/1", "0", "*", "0", "0")]


def test_download_fetch_skips_verified(tmp_path):
    (tmp_path / "a.bam").write_bytes(b"x")
    (tmp_path / "a.bam.md5ok").write_text("m\n")
    r = download.fetch({"file": "a.bam", "url": "https://example.org/a.bam", "md5": "m",
                        "bytes": "1"}, str(tmp_path))
    assert r["skipped"] is True and r["bytes"] == 1
    assert download.md5(tmp_path / "a.bam") == "9dd4e461268c8034f5c8564e155c67a6"


# --------------------------------------------------------------------------- awk draws

def _write_ta(path, n, chrom="chr1"):
    import gzip
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as f:
        for i in range(n):
            f.write(f"{chrom}\t{i * 10}\t{i * 10 + 36}\tN\t1000\t{'+' if i % 2 == 0 else '-'}\n")


def _lines_of(path):
    import gzip
    with gzip.open(path, "rt") as f:
        return f.readlines()


def _bash(cmd):
    import subprocess
    subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], check=True)


def test_thin_awk_nests_and_seeds_differ(tmp_path):
    base = tmp_path / "base.tagAlign.gz"
    _write_ta(base, 5000)
    prev, got = base, {}
    for view, _parent, frac, _ in reads._registry.DEPTH_LADDER:
        out = tmp_path / f"{view}.tagAlign.gz"
        _bash(reads.thin_cmd(prev, out, reads.awk_seed(ids.seed(f"m.{view}.v1")), frac, False))
        got[view] = _lines_of(out)
        assert int((tmp_path / f"{view}.tagAlign.gz.lines").read_text().split()[0]) == len(got[view])
        prev = out
    assert set(got["depth10"]) <= set(got["depth25"]) <= set(got["depth50"])
    assert 2200 < len(got["depth50"]) < 2800 and 1000 < len(got["depth25"]) < 1500
    assert 300 < len(got["depth10"]) < 700
    a, b = tmp_path / "a.tagAlign.gz", tmp_path / "b.tagAlign.gz"
    _bash(reads.thin_cmd(base, a, 12345, 0.5, False))
    _bash(reads.thin_cmd(base, b, 54321, 0.5, False))
    assert _lines_of(a) != _lines_of(b)
    # paired-end: the 2 lines of a fragment are kept or dropped together
    c = tmp_path / "c.tagAlign.gz"
    _bash(reads.thin_cmd(base, c, 7, 0.5, True))
    idx = [int(x.split("\t")[1]) // 10 for x in _lines_of(c)]
    assert idx and len(idx) % 2 == 0
    assert all(idx[k] % 2 == 0 and idx[k + 1] == idx[k] + 1 for k in range(0, len(idx), 2))


def test_awk_seed_is_below_mawk_clamp():
    assert reads.awk_seed(2**32 - 1) == (2**32 - 1) % 2147483647
    assert reads.awk_seed(2**32 - 1) < 2**31 - 1
    assert reads.awk_seed(5) == 5


# --------------------------------------------------------------------------- mixed run types

def _mixed(cat):
    """CHS with replicate 2 paired-end: one SE and one PE replicate."""
    m = _long(cat, CHS)
    m["inputs"] = [dict(r) for r in m["inputs"]]
    m["inputs"][1]["run_type"] = "PE"
    return m


def test_mixed_run_type_arm_is_split_by_run_type(cat, cfg):
    _ready_control(cfg, CTL)
    m = _mixed(cat)
    s = Stub()
    meta = reads.prepare(m, cfg, m["views"], runner=s)
    w = Path(cfg["work"]) / CHS
    pools = s.cmds("pool")
    assert any("rep1/base/base.tagAlign.gz" in c and f"{w}/pooled/base.SE.tagAlign.gz" in c
               for c in pools)
    assert any("rep2/base/base.tagAlign.gz" in c and f"{w}/pooled/base.PE.tagAlign.gz" in c
               for c in pools)
    assert meta["views"]["base"] == str(w / "pooled/base.tagAlign.gz")
    assert meta["run_type_views"]["base"] == "mixed" and meta["paired_end"] is False
    thin = s.cmds("thin")
    assert len(thin) == 6
    assert sum("-v st=2 " in c and ".PE.tagAlign.gz" in c for c in thin) == 3
    assert sum("-v st=1 " in c and ".SE.tagAlign.gz" in c for c in thin) == 3
    spr = s.cmds("spr")
    for c in spr:
        src = c.split("encode_task_spr.py) ")[1].split(" ")[0]
        if "--paired-end" in c:
            assert src.endswith(".PE.tagAlign.gz"), src
        else:
            assert ".PE." not in src, src
    assert sum("--paired-end" in c for c in spr) > 0
    joins = s.cmds("join_halves")
    assert any(c.startswith(f"cat {w}/views/depth50.SE.pr1.tagAlign.gz "
                            f"{w}/views/depth50.PE.pr1.tagAlign.gz") for c in joins)
    crop = [r[3] for r in s.rec if r[1] == "crop"]
    assert [c[4] for c in crop] == [False, True, False, True]
    assert "awk 'NR % 2 == 1'" in [c for c in s.cmds("xcor_r1") if "crop36" in c][0]


# --------------------------------------------------------------------------- Shell, end to end

FAKE_RUNTIME = """#!/bin/bash
# stand-in for `singularity exec`: drop the flags, cd to --pwd, run what follows the image
shift
while [ $# -gt 0 ]; do
  case "$1" in
    --pwd) cd "$2"; shift 2;;
    -B) shift 2;;
    --*) shift;;
    *) shift; break;;
  esac
done
exec "$@"
"""

FAKE_TOOLS = {
    "encode_task_bam2ta.py": (
        "import gzip, os, sys\n"
        "a = sys.argv[1:]; bam = a[0]\n"
        "out = a[a.index('--out-dir') + 1] if '--out-dir' in a else '.'\n"
        "os.makedirs(out, exist_ok=True)\n"
        "name = os.path.basename(bam)[:-4]\n"
        "with gzip.open(os.path.join(out, name + '.tagAlign.gz'), 'wt') as f:\n"
        "    for i in range(400):\n"
        "        f.write(f'chr1\\t{i * 10}\\t{i * 10 + 36}\\tN\\t1000\\t+\\n')\n"),
    "encode_task_filter.py": (
        "import os, sys\n"
        "a = sys.argv[1:]; out = a[a.index('--out-dir') + 1]\n"
        "name = os.path.basename(a[0])[:-4]\n"
        "for ext in ('.filt.bam', '.filt.bam.bai', '.lib_complexity.qc'):\n"
        "    open(os.path.join(out, name + ext), 'w').write('x\\n')\n"),
    "encode_task_xcor.py": (
        "import os, sys\n"
        "a = sys.argv[1:]; out = a[a.index('--out-dir') + 1]\n"
        "open(os.path.join(out, 'x.cc.fraglen.txt'), 'w').write('180\\n')\n"
        "open(os.path.join(out, 'x.cc.qc'), 'w').write('qc\\n')\n"),
    "encode_task_spr.py": (
        "import gzip, os, sys\n"
        "a = sys.argv[1:]; ta = a[0]; out = a[a.index('--out-dir') + 1]\n"
        "step = 2 if '--paired-end' in a else 1\n"
        "lines = gzip.open(ta, 'rt').readlines()\n"
        "assert len(lines) % step == 0\n"
        "name = os.path.basename(ta)[:-len('.tagAlign.gz')]\n"
        "p1 = gzip.open(os.path.join(out, name + '.pr1.tagAlign.gz'), 'wt')\n"
        "p2 = gzip.open(os.path.join(out, name + '.pr2.tagAlign.gz'), 'wt')\n"
        "for k in range(0, len(lines), step):\n"
        "    (p1 if (k // step) % 2 == 0 else p2).writelines(lines[k:k + step])\n"
        "p1.close(); p2.close()\n"),
    "samtools": (
        "import sys\n"
        "a = sys.argv[1:]\n"
        "if '-o' in a:\n"
        "    if a[-1] == '-':\n"
        "        sys.stdin.read()\n"
        "    open(a[a.index('-o') + 1], 'w').write('bam\\n')\n"
        "else:\n"
        "    print('@HD\\tVN:1.6')\n"),
}


@pytest.fixture
def fake_shell(tmp_path, monkeypatch, cfg):
    import gzip
    import os
    import stat
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    rt = bin_ / "fake_runtime"
    rt.write_text(FAKE_RUNTIME)
    rt.chmod(rt.stat().st_mode | stat.S_IXUSR)
    os.symlink(sys.executable, bin_ / "python3")
    for name, code in FAKE_TOOLS.items():
        p = bin_ / name
        p.write_text((f"#!{sys.executable}\n" if name == "samtools" else "") + code)
        p.chmod(p.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{bin_}:{os.environ['PATH']}")

    def fake_crop(ta_in, ta_out, k, umap_bed, paired_end):
        lines = _lines_of(ta_in)
        keep = lines[:-2] if paired_end else lines[:-1]
        with gzip.open(ta_out, "wt") as f:
            f.writelines(keep)
        return {"n_in": len(lines), "n_kept": len(keep)}

    monkeypatch.setattr(reads, "_crop", fake_crop)
    c = dict(cfg, runtime=str(rt))
    Path(c["dl"]).mkdir(parents=True)
    return c


def _stage_inputs(cfg, m):
    for r in m["inputs"]:
        (Path(cfg["dl"]) / r["file"]).write_text("bam\n")
        (Path(cfg["dl"]) / (r["file"] + ".md5ok")).write_text(r["md5"] + "\n")


def _ready_control_reads(cfg):
    _ready_control(cfg, CTL, n=300)
    _write_ta(Path(cfg["reads"]) / CTL / "base.tagAlign.gz", 300, chrom="chr2")
    Path(cfg["reads"], CTL, "base.tagAlign.gz.lines").write_text("300\n")


@pytest.mark.parametrize("which", ["CHS", "CHP", "mixed"])
def test_shell_runs_full_chip_prepare(cat, fake_shell, which):
    cfg = fake_shell
    m = _mixed(cat) if which == "mixed" else _long(cat, {"CHS": CHS, "CHP": CHP}[which])
    _stage_inputs(cfg, m)
    _ready_control_reads(cfg)
    meta = reads.prepare(m, cfg, m["views"])
    assert meta["pending"] == {} and sorted(meta["views"]) == sorted(m["views"])
    assert meta["fraglen"] == 180
    for v in meta["views"]:
        n = len(_lines_of(meta["views"][v]))
        pr = [_lines_of(h) for h in meta["halves"][v]]
        assert len(pr[0]) + len(pr[1]) == meta["lines"][v] == n, v
    d = {v: set(_lines_of(meta["views"][v])) for v in ("base", "depth50", "depth25", "depth10")}
    assert d["depth10"] <= d["depth25"] <= d["depth50"] <= d["base"]
    for a in meta["reads"].values():
        assert Path(a).exists()
    assert not any(Path(cfg["dl"]).glob("*.bam"))           # inputs deleted
    assert meta["view_fraglen"]["crop36"] == 180
    if which == "CHP":
        assert meta["view_fraglen"]["pe2se"] == 180 and meta["pe2se_replicates"] == ["1"]
    if which == "mixed":
        assert meta["run_type_views"]["depth50"] == "mixed"
    again = reads.prepare(m, cfg, m["views"])
    assert again == meta
