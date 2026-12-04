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

from epi4d import catalogue, download, ids, reads  # noqa: E402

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


class Stub:
    """Records every step instead of running it. Captured line counts and fraglens read 100; the
    paired-end probe reads `probe`."""

    def __init__(self, probe="1"):
        self.rec, self.fetched, self.removed, self.captured, self.probe = [], [], [], [], probe

    def run(self, step):
        self.rec.append(("run", step.name, step.view, step.cmd, step.image))

    def call(self, step):
        self.rec.append(("call", step.name, step.view, step.args, False))

    def capture(self, cmd, image=False):
        self.captured.append(cmd)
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


def _prep(cat, cfg, mid, views=None, stub=None, ctl=True, **kw):
    m = cat.measurement(mid)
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
    s, meta = _prep(cat, cfg, CHS)
    m = cat.measurement(CHS)
    assert sorted(s.fetched) == ["ENCFF900CC1.bam", "ENCFF900CC2.bam"]
    assert s.names().count("bam2ta_base") == 2          # 2 replicates
    assert s.names().count("xcor") == 2 + 2             # 2 replicates + crop36, crop50
    assert "xcor_r1" not in s.names("xcor")              # single-end
    assert meta["fraglen"] == 100 and meta["fraglen_source"] == "released_filtered"
    assert meta["view_fraglen"] == {"crop36": 100, "crop50": 100}
    assert s.names().count("spr") == len(m["views"])
    assert sorted(meta["halves"]) == sorted(m["views"])
    assert [r[1] for r in s.rec if r[0] == "call"] == ["crop", "crop"]
    crop = [r[3] for r in s.rec if r[0] == "call"]
    assert crop[0][2:] == (36, "/ref/k36.bed.gz", False) and crop[1][2:] == (50, "/ref/k50.bed.gz", False)
    assert s.names().count("ctlmix") == 2 and meta["pending"] == {}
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
        assert f"-v s={meta['seeds'][v]} " in c and "-v st=1 " in c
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
        assert sum(f"--pseudoreplication-random-seed {seeds[v]} " in c for c in spr) == 1
    s2, meta2 = _prep(cat, cfg.copy() | {"work": cfg["work"] + "2", "store": cfg["store"] + "2"},
                      CHS)
    assert meta2["seeds"] == seeds
    assert seeds != _prep(cat, cfg, TFS)[1]["seeds"]
    mix = s.cmds("ctlmix")[0]
    vid = ids.view_id(CHS, "ctlmix25", 1)
    assert f"-v s={ids.seed(vid)} " in mix and f"-v s={ids.seed(vid + ':control')} " in mix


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
