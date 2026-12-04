"""Tests for the Epi4D job scripts and cost collection (t405, chunk C12): submit.py dry runs on the
fixture catalogue, retry-oom, collect on recorded steps and sacct text, the digest, job.sh's
out-of-memory exit with stub scheduler commands (decision A34), and push_kit.sh's dirty-tree refusal."""
from __future__ import annotations

import csv
import importlib.util
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from epi4d import catalogue, collect, config  # noqa: E402

_spec = importlib.util.spec_from_file_location("epi4d_submit", _ROOT / "slurm/epi4d/submit.py")
submit = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(submit)

FIXDIR = _ROOT / "tests" / "fixtures" / "epi4d"
FIX = FIXDIR / "catalogue"
CFG = FIXDIR / "cluster.json"
CHS = "ENCODE.ENCSR900CHS.pooled"
CHP = "ENCODE.ENCSR900CHP.pooled"
CTL = "ENCODE.ENCSR900CTL.pooled"
ATC = "ENCODE.ENCSR900ATC.pooled"
DNS = "ENCODE.ENCSR900DNS.pooled"
TFS = "ENCODE.ENCSR900TFS.pooled"
BRD = "ENCODE.ENCSR900BRD.pooled"
EPI = "EpiATLAS.IHECRE00009001.1_0a1b2c3d-0000-4000-8000-000000000001.pooled"
EPC = "EpiATLAS.IHECRE00009001.1_0a1b2c3d-0000-4000-8000-0000000000c0.pooled"  # in_scope 0
ALL = [ATC, BRD, CHP, CHS, CTL, DNS, TFS, EPI]
SHA = "a" * 40
KIT = f"/tmp/epi4d_fixture/code/{SHA}"


def ids_file(tmp_path, ids, name="ids.txt"):
    p = tmp_path / name
    p.write_text("".join(i + "\n" for i in ids))
    return p


def dry(capsys, tmp_path, ids, *extra):
    rc = submit.main(["--config", str(CFG), "--ids", str(ids_file(tmp_path, ids)), "--sha", SHA,
                      "--catalogue", str(FIX), "--dry-run", *extra])
    assert rc == 0
    out = capsys.readouterr()
    return [shlex.split(x) for x in out.out.splitlines()], out.err


def by_name(lines):
    """{job name: (argv, index)}."""
    out = {}
    for i, a in enumerate(lines):
        out[a[a.index("-J") + 1]] = (a, i)
    return out


def opt(a, prefix):
    return [x[len(prefix):] for x in a if x.startswith(prefix)]


def deps(a, lines):
    """Names of the jobs a sbatch line depends on (dry-run placeholders <jobid-i>)."""
    d = opt(a, "--dependency=afterok:")
    if not d:
        return set()
    toks = d[0].split(":")
    return {b[b.index("-J") + 1] for i, b in enumerate(lines) if f"<jobid-{i}>" in toks}


# ------------------------------------------------------------------------------- build dry run

def test_dry_run_lines_sizes_and_edges(capsys, tmp_path):
    lines, err = dry(capsys, tmp_path, ALL)
    assert len(lines) == 17  # 8 preps, 8 counts, 1 ctlprep (EPC, outside measurements.tsv)
    jobs = by_name(lines)
    for a in lines:
        assert a[:2] == ["sbatch", "--parsable"]
        assert "--wrap" not in a
        assert a[2:4] == ["-A", "fixture-account"]
        assert "-n" in a and a[a.index("-n") + 1] == "1"
        assert opt(a, "--time="), "every job sets --time"
        assert not any(x.startswith(("--partition", "-p")) for x in a)
        assert not any(x.startswith("--export") for x in a)
        assert opt(a, "--output=") == ["/tmp/epi4d_fixture/logs/%x-%j.out"]
        assert a[a.index("-J") + 1].startswith("e4b_")
    # sizes
    for m in ALL:
        a, _ = jobs[f"e4b_prep_{m}"]
        pe2se = m in (ATC, CHP, EPI)
        assert a[a.index("-c") + 1] == ("8" if pe2se else "4")
        assert opt(a, "--mem=") == (["48G"] if pe2se else ["16G"])
        assert "--requeue" not in a
        tail = a[a.index(f"{KIT}/slurm/epi4d/job.sh"):]
        assert tail == [f"{KIT}/slurm/epi4d/job.sh", KIT, f"{KIT}/tests/fixtures/epi4d/cluster.json",
                        "prep", m, f"{KIT}/tests/fixtures/epi4d/catalogue"]
        c, _ = jobs[f"e4b_count_{m}"]
        assert c[c.index("-c") + 1] == "4" and opt(c, "--mem=") == ["16G"]
        assert opt(c, "--time=") == ["12:00:00"] and "--requeue" not in c
    # edges: own prep; a ChIP-seq measurement also its control; a control also its users;
    # a ChIP-seq prep its control's prep (decision A42)
    p = {m: f"e4b_prep_{m}" for m in ALL}
    p[EPC] = f"e4b_ctlprep_{EPC}"
    assert deps(jobs[f"e4b_count_{CHS}"][0], lines) == {p[CHS], p[CTL]}
    assert deps(jobs[f"e4b_count_{CTL}"][0], lines) == {p[CTL], p[BRD], p[CHP], p[CHS], p[TFS]}
    assert deps(jobs[f"e4b_count_{ATC}"][0], lines) == {p[ATC]}
    assert deps(jobs[f"e4b_count_{EPI}"][0], lines) == {p[EPI], p[EPC]}
    assert deps(jobs[p[CHS]][0], lines) == {p[CTL]} and deps(jobs[p[EPI]][0], lines) == {p[EPC]}
    assert f"e4b_count_{EPC}" not in jobs
    for name, (a, i) in jobs.items():  # a dependency always points to an earlier line
        assert all(jobs[d][1] < i for d in deps(a, lines))


def test_dry_run_done_ids_get_no_prep_and_no_edge(capsys, tmp_path):
    done = ids_file(tmp_path, [CTL, ATC], "done.txt")
    lines, _ = dry(capsys, tmp_path, ALL, "--done", str(done))
    jobs = by_name(lines)
    assert f"e4b_prep_{CTL}" not in jobs and f"e4b_prep_{ATC}" not in jobs
    assert len(lines) == 15
    assert deps(jobs[f"e4b_prep_{CHS}"][0], lines) == set()
    assert deps(jobs[f"e4b_count_{CHS}"][0], lines) == {f"e4b_prep_{CHS}"}
    assert deps(jobs[f"e4b_count_{ATC}"][0], lines) == set()
    assert not opt(jobs[f"e4b_count_{ATC}"][0], "--dependency")
    assert deps(jobs[f"e4b_count_{CTL}"][0], lines) == {f"e4b_prep_{m}" for m in (BRD, CHP, CHS, TFS)}


def test_dry_run_gates_size(capsys, tmp_path):
    lines, _ = dry(capsys, tmp_path, [CHS, CTL, BRD, CHP, TFS], "--gates")
    c, _ = by_name(lines)[f"e4b_count_{CHS}"]
    assert opt(c, "--mem=") == ["64G"] and opt(c, "--time=") == ["1-12:00:00"]
    assert c[-1] == "--gates"
    p, _ = by_name(lines)[f"e4b_prep_{CHS}"]
    assert opt(p, "--mem=") == ["16G"] and "--gates" not in p


def test_missing_control_or_user_is_an_error(capsys, tmp_path):
    with pytest.raises(SystemExit, match="neither in --ids nor in --done"):
        dry(capsys, tmp_path, [CHS])
    with pytest.raises(SystemExit, match=f"4 of 4 ChIP-seq users .* {BRD} {CHP} {CHS} {TFS}"):
        dry(capsys, tmp_path, [CTL])


def test_unknown_id_is_an_error(capsys, tmp_path):
    with pytest.raises(SystemExit, match="not in measurements.tsv"):
        dry(capsys, tmp_path, ["ENCODE.ENCSR000XXX.pooled"])


def test_ids_from_tsv_with_header(capsys, tmp_path):
    p = tmp_path / "canary.tsv"
    p.write_text(f"measurement_id\tstratum\n{ATC}\tx\n{ATC}\tx\n")
    rc = submit.main(["--config", str(CFG), "--ids", str(p), "--sha", SHA, "--catalogue", str(FIX),
                      "--dry-run"])
    assert rc == 0 and len(capsys.readouterr().out.splitlines()) == 2


# ------------------------------------------------------------------------------- live run (stub)

class FakeRunner:
    def __init__(self):
        self.calls, self.n = [], 1000

    def __call__(self, cluster, cmd):
        self.calls.append((cluster, cmd))
        if cmd.startswith("scancel"):
            return ""
        self.n += 1
        return f"{self.n}\n"


def test_live_run_resolves_ids_and_writes_ledger(capsys, tmp_path):
    r = FakeRunner()
    ledger = tmp_path / "jobs.tsv"
    done = ids_file(tmp_path, [BRD, CHP, TFS], "done.txt")
    rc = submit.main(["--config", str(CFG), "--ids", str(ids_file(tmp_path, [CHS, CTL])),
                      "--sha", SHA, "--catalogue", str(FIX), "--ledger", str(ledger),
                      "--done", str(done)], runner=r)
    assert rc == 0
    cmds = [shlex.split(c) for _, c in r.calls]
    assert {cl for cl, _ in r.calls} == {"fixture"}
    # preps 1001 (CTL, controls first), 1002 (CHS, needs CTL); count CHS 1003 needs both;
    # count CTL 1004 needs CTL + CHS
    assert opt(cmds[1], "--dependency=") == ["afterok:1001"]
    assert opt(cmds[2], "--dependency=") == ["afterok:1002:1001"]
    assert opt(cmds[3], "--dependency=") == ["afterok:1001:1002"]
    rows = list(csv.DictReader(open(ledger), delimiter="\t"))
    assert list(rows[0]) == list(submit.LEDGER_COLS)
    assert [(x["jobid"], x["purpose"], x["mem"]) for x in rows] == [
        ("1001", f"prep {CTL}", "16G"), ("1002", f"prep {CHS}", "16G"),
        ("1003", f"count {CHS}", "16G"), ("1004", f"count {CTL}", "16G")]
    # a second submission appends under the same header
    submit.main(["--config", str(CFG), "--ids", str(ids_file(tmp_path, [ATC])), "--sha", SHA,
                 "--catalogue", str(FIX), "--ledger", str(ledger)], runner=r)
    assert len(list(csv.DictReader(open(ledger), delimiter="\t"))) == 6
    assert open(ledger).read().count("jobid") == 1


def test_aux_job_line(capsys):
    rc = submit.main(["job", "digest", "--config", str(CFG), "--sha", SHA, "--out",
                      "/tmp/epi4d_fixture/digests_fixture.tsv", "--ids", "/tmp/ids.txt",
                      "--dry-run"])
    assert rc == 0
    a = shlex.split(capsys.readouterr().out.strip())
    assert a[a.index("-J") + 1] == "e4b_digest_digests_fixture.tsv"
    assert a[-5:] == [KIT, f"{KIT}/tests/fixtures/epi4d/cluster.json", "digest",
                      "/tmp/epi4d_fixture/digests_fixture.tsv", "/tmp/ids.txt"]
    assert opt(a, "--time=")


# ------------------------------------------------------------------------------- retry-oom

def write_ledger(path, rows):
    with open(path, "w") as f:
        f.write("\t".join(submit.LEDGER_COLS) + "\n")
        for jid, purpose, mem in rows:
            f.write(f"{jid}\tfixture\t{purpose}\t2026-12-04T00:00:00Z\t4\t{mem}\t12:00:00\n")


def test_retry_oom_one_retry_per_job(capsys, tmp_path):
    ledger = tmp_path / "jobs.tsv"
    write_ledger(ledger, [
        ("11", f"prep {CTL}", "16G"), ("12", f"prep {CHP}", "48G"), ("13", f"prep {CHS}", "16G"),
        ("14", f"prep {BRD}", "16G"), ("15", f"prep {TFS}", "16G"),
        ("21", f"count {CTL}", "16G"), ("22", f"count {CHP}", "16G"), ("23", f"count {CHS}", "16G"),
        ("24", f"count {BRD}", "16G"), ("25", f"count {TFS}", "16G"),
        ("31", f"prep {CHS}", "32G"),  # CHS was already retried at 32G and ran out again
    ])
    sacct = tmp_path / "sacct.txt"
    sacct.write_text("JobID|State|ExitCode\n"
                     "11|OUT_OF_MEMORY|0:125\n12|FAILED|137:0\n13|OUT_OF_MEMORY|0:125\n"
                     "14|COMPLETED|0:0\n15|RUNNING|0:0\n"
                     "21|PENDING|0:0\n22|PENDING|0:0\n23|PENDING|0:0\n24|PENDING|0:0\n"
                     "25|COMPLETED|0:0\n31|OUT_OF_MEMORY|0:125\n")
    rc = submit.main(["retry-oom", "--config", str(CFG), "--ledger", str(ledger), "--sacct",
                      str(sacct), "--sha", SHA, "--catalogue", str(FIX), "--dry-run"])
    assert rc == 0
    out = capsys.readouterr()
    lines = [shlex.split(x) for x in out.out.splitlines()]
    assert lines[0][0] == "scancel" and sorted(lines[0][1:]) == ["21", "22", "23", "24"]
    sb = lines[1:]
    names = [a[a.index("-J") + 1] for a in sb]
    assert len(names) == len(set(names)), "one retry per job"
    assert sorted(names) == sorted([f"e4b_prep_{CTL}", f"e4b_prep_{CHP}", f"e4b_count_{CTL}",
                                    f"e4b_count_{CHP}", f"e4b_count_{CHS}", f"e4b_count_{BRD}"])
    j = by_name(sb)
    assert opt(j[f"e4b_prep_{CTL}"][0], "--mem=") == ["32G"]
    assert j[f"e4b_prep_{CTL}"][0][-2:] == [CTL, f"{KIT}/tests/fixtures/epi4d/catalogue"]
    assert opt(j[f"e4b_prep_{CHP}"][0], "--mem=") == ["64G"]
    # count CTL: new CTL and CHP preps, live TFS prep 15; BRD (completed) and CHS (failed) no edge
    d = opt(j[f"e4b_count_{CTL}"][0], "--dependency=afterok:")[0].split(":")
    idx = {n: i for i, n in enumerate(names)}
    assert sorted(d) == sorted([f"<jobid-{idx[f'e4b_prep_{CTL}']}>",
                                f"<jobid-{idx[f'e4b_prep_{CHP}']}>", "15"])
    assert opt(j[f"e4b_count_{BRD}"][0], "--dependency=afterok:") == [
        f"<jobid-{idx[f'e4b_prep_{CTL}']}>"]
    assert "already the higher size" in out.err
    # a second pass over a ledger that holds the retries submits nothing new
    r = FakeRunner()
    submit.main(["retry-oom", "--config", str(CFG), "--ledger", str(ledger), "--sacct", str(sacct),
                 "--sha", SHA, "--catalogue", str(FIX)], runner=r)
    rows = list(csv.DictReader(open(ledger), delimiter="\t"))
    new = {x["jobid"]: x for x in rows[11:]}
    with open(sacct, "a") as f:
        for jid, x in new.items():
            f.write(f"{jid}|{'OUT_OF_MEMORY' if x['purpose'].startswith('prep') else 'PENDING'}|0:125\n")
    capsys.readouterr()
    submit.main(["retry-oom", "--config", str(CFG), "--ledger", str(ledger), "--sacct", str(sacct),
                 "--sha", SHA, "--catalogue", str(FIX), "--dry-run"])
    assert capsys.readouterr().out.strip() == ""


# ------------------------------------------------------------------------------- collect

STEPS_PREP = """measurement_id\tstage\tstep\tview\twall_s\trss_kb
{m}\tprep\tdownload\t\t360\t
{m}\tprep\tfilter_base\tbase\t7200\t8000000
{m}\tprep\tspr\tdepth50\t1800\t
"""
STEPS_COUNT = """measurement_id\tstage\tstep\tview\twall_s\trss_kb
{m}\tcount\tscan\tbase\t3600\t4100000
{m}\tcount\tgate_b\tbase\t900\t
{m}\tcount\tmacs2_pileup\tbase\t10800\t50000000
{m}\tcount\tfiltered_count\t\t1800\t
"""
SACCT = """JobID|JobName|State|ElapsedRaw|AllocCPUS|ReqMem|MaxRSS
100|e4b_prep_{m}|COMPLETED|10000|8|48G|
100.batch|batch|COMPLETED|10000|8||20G
101|e4b_count_{m}|COMPLETED|18000|4|64G|
101.batch|batch|COMPLETED|18000|4||52428800K
102|e4b_prep_{m2}|OUT_OF_MEMORY|3600|4|16G|
102.batch|batch|OUT_OF_MEMORY|3600|4||16G
103|other_job|COMPLETED|100|4|1G|
"""


def make_store(tmp_path):
    cfg = json.loads(CFG.read_text())
    root = tmp_path / "root"
    for k in ("store", "work", "logs"):
        cfg[k] = str(root / k)
    store = root / "store"
    d = store / CHP
    d.mkdir(parents=True)
    (d / "steps_prep.tsv").write_text(STEPS_PREP.format(m=CHP))
    (d / "steps_count.tsv").write_text(STEPS_COUNT.format(m=CHP))
    (d / "base.v1.h5").write_bytes(b"x" * 1000)
    (d / "base.v1.pr1.h5").write_bytes(b"x" * 400)
    (d / "base.v1.pr2.h5").write_bytes(b"x" * 600)
    (d / "depth50.v1.h5").write_bytes(b"x" * 500)
    w = root / "work" / CHP
    w.mkdir(parents=True)
    (w / "meta.json").write_text(json.dumps({"measurement_id": CHP, "paired_end": True,
                                             "fraglen": 210, "fraglen_source": "unfiltered",
                                             "lines": {"base": 5}, "views": {"base": "x"}}))
    p = tmp_path / "cluster.json"
    p.write_text(json.dumps(cfg))
    return p, store


def read(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def test_collect_separates_gate_from_production(tmp_path):
    cfgp, store = make_store(tmp_path)
    sacct = tmp_path / "sacct.txt"
    sacct.write_text(SACCT.format(m=CHP, m2=CHS))
    out = tmp_path / "out"
    rc = collect.main(["--config", str(cfgp), "--out", str(out), "--catalogue", str(FIX),
                       "--sacct", str(sacct)])
    assert rc == 0
    jobs = {r["jobid"]: r for r in read(out / "jobs.tsv")}
    assert set(jobs) == {"100", "101", "102"}
    # job-h = elapsed x cpus / 4 / 3600
    assert float(jobs["100"]["job_h"]) == pytest.approx(10000 * 8 / 4 / 3600, abs=1e-3)
    assert float(jobs["101"]["max_rss_gb"]) == 50.0
    by = {(r["measurement_id"], r["view"]): r for r in read(out / "cost_by_measurement.tsv")}
    a = by[(CHP, "all")]
    # prep steps ran in an 8-CPU job (sacct), count steps in a 4-CPU job
    prod = (360 + 7200 + 1800) * 8 / 4 / 3600 + 3600 * 4 / 4 / 3600
    gate = (900 + 10800 + 1800) * 4 / 4 / 3600
    assert float(a["production_job_h"]) == pytest.approx(prod, abs=1e-3)
    assert float(a["gate_job_h"]) == pytest.approx(gate, abs=1e-3)
    assert float(a["jobs_job_h"]) == pytest.approx(10000 * 2 / 3600 + 18000 / 3600, abs=2e-3)
    assert float(a["unlogged_job_h"]) == pytest.approx(
        float(a["jobs_job_h"]) - gate - prod, abs=3e-3)
    assert float(a["peak_rss_gb"]) == pytest.approx(50000000 / 1024 ** 2, abs=0.01)
    assert int(a["output_bytes"]) == 2500
    b = by[(CHP, "base")]
    assert int(b["output_bytes"]) == 2000
    assert float(b["gate_job_h"]) == pytest.approx((900 + 10800) / 3600, abs=1e-3)
    assert float(b["production_job_h"]) == pytest.approx(7200 * 2 / 3600 + 1.0, abs=1e-3)
    # download: bytes from inputs.tsv of the measurement, over the download step's wall time
    cat = catalogue.load(FIX)
    nb = sum(int(r["bytes"]) for r in cat.inputs_by_unit[CHP])
    assert int(a["download_bytes"]) == nb
    assert float(a["download_MBps"]) == pytest.approx(nb / 1e6 / 360, rel=1e-2)
    failed = by[(CHS, "all")]
    assert float(failed["failed_job_h"]) == pytest.approx(1.0, abs=1e-3)
    assert float(failed["gate_job_h"]) == 0
    summ = {r["view"]: r for r in read(out / "cost_summary.tsv")}
    assert float(summ["all"]["gate_job_h"]) == pytest.approx(gate, abs=1e-3)
    assert float(summ["all"]["production_job_h"]) == pytest.approx(prod, abs=1e-3)
    steps = read(out / "steps.tsv")
    assert {s["step"] for s in steps if s["kind"] == "gate"} == {"gate_b", "macs2_pileup",
                                                                 "filtered_count"}
    assert read(out / "meta.tsv")[0]["fraglen_source"] == "unfiltered"


def test_digest_content_hash_ignores_layout(tmp_path):
    h5py = pytest.importorskip("h5py")
    np = pytest.importorskip("numpy")
    cfg = json.loads(CFG.read_text())
    cfg["store"] = str(tmp_path / "store")
    d = tmp_path / "store" / CHS
    d.mkdir(parents=True)
    a = np.arange(1000, dtype=np.int32).reshape(500, 2)
    with h5py.File(d / "base.v1.h5", "w") as f:
        f.create_dataset("starts/chr1", data=a)
        f.create_dataset("extended/chr1", data=a[:, 0])
    with h5py.File(d / "base.v1.pr1.h5", "w") as f:
        f.create_dataset("extended/chr1", data=a[:, 0], chunks=(100,), compression="gzip")
        f.create_dataset("starts/chr1", data=a, chunks=(50, 2), compression="gzip")
    with h5py.File(d / "base.v1.pr2.h5", "w") as f:
        f.create_dataset("starts/chr1", data=a + 1)
        f.create_dataset("extended/chr1", data=a[:, 0])
    p = tmp_path / "c.json"
    p.write_text(json.dumps(cfg))
    ids = tmp_path / "ids.txt"
    ids.write_text(CHS + "\n")
    out = tmp_path / "digests.tsv"
    assert collect.main(["digest", "--config", str(p), "--ids", str(ids), "--out", str(out)]) == 0
    rows = {r["file"]: r for r in read(out)}
    assert set(rows) == {"base.v1.h5", "base.v1.pr1.h5", "base.v1.pr2.h5"}
    assert rows["base.v1.h5"]["content_sha256"] == rows["base.v1.pr1.h5"]["content_sha256"]
    assert rows["base.v1.h5"]["file_sha256"] != rows["base.v1.pr1.h5"]["file_sha256"]
    assert rows["base.v1.h5"]["content_sha256"] != rows["base.v1.pr2.h5"]["content_sha256"]
    assert rows["base.v1.h5"]["cluster"] == "fixture"


# ------------------------------------------------------------------------------- job.sh

def stub(d: Path, name: str, body: str):
    p = d / name
    p.write_text("#!/bin/bash\n" + body)
    p.chmod(0o755)


def run_job(tmp_path, build_rc, mode="prep", extra=()):
    """job.sh with a stub `python` that exits build_rc, and stub scheduler commands that record
    any call."""
    bin_ = tmp_path / "bin"
    bin_.mkdir(exist_ok=True)
    calls = tmp_path / "calls.txt"
    calls.write_text("")
    for n in ("sbatch", "scontrol", "scancel", "squeue", "sacct", "srun"):
        stub(bin_, n, f'echo "{n} $*" >> {calls}\nexit 0\n')
    stub(bin_, "python", f'echo "python $*" >> {calls}\nexit {build_rc}\n')
    (tmp_path / "conda.sh").write_text("conda() { return 0; }\n")
    cfg = json.loads(CFG.read_text())
    root = tmp_path / "root"
    cfg.update(root=str(root), logs=str(root / "logs"), work=str(root / "work"),
               conda_sh=str(tmp_path / "conda.sh"))
    (root / "logs").mkdir(parents=True, exist_ok=True)
    cp = tmp_path / "cluster.json"
    cp.write_text(json.dumps(cfg))
    env = dict(os.environ, PATH=f"{bin_}:{os.environ['PATH']}", SLURM_JOB_ID="4242",
               SLURM_MEM_PER_NODE="16384", SLURM_RESTART_COUNT="0")
    r = subprocess.run(["bash", str(_ROOT / "slurm/epi4d/job.sh"), "/kit", str(cp), mode, CHS,
                        "/kit/configs/epi4d_v1", *extra], capture_output=True, text=True, env=env)
    return r, calls.read_text(), root


@pytest.mark.skipif(shutil.which("bash") is None, reason="no bash")
def test_job_sh_exits_on_oom_without_scheduler_calls(tmp_path):
    """Decision A34: an out-of-memory prep ends with its exit code; job.sh calls no scheduler
    command in any case."""
    for rc in (137, 1, 0):
        r, calls, root = run_job(tmp_path, rc)
        assert r.returncode == rc
        assert f"python -m epi4d build {CHS}" in calls and "--stage prep" in calls
        for cmd in ("sbatch", "scontrol", "scancel", "squeue", "sacct", "srun"):
            assert not any(line.startswith(cmd + " ") for line in calls.splitlines())
        assert f"end prep job=4242 rc={rc}" in (root / "work" / CHS / "progress_prep.txt").read_text()
    r, calls, _ = run_job(tmp_path, 0, "count", ["--gates"])
    assert r.returncode == 0 and "--stage count --gates" in calls
    r, _, _ = run_job(tmp_path, 0, "prep", ["--oom-mem", "32768"])
    assert r.returncode == 2, "the removed --oom-mem option is refused"


# ------------------------------------------------------------------------------- push_kit.sh

def test_push_kit_refuses_dirty_tree(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    g = ["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t"]
    subprocess.run(g + ["init", "-q"], check=True)
    (repo / "a.txt").write_text("1\n")
    subprocess.run(g + ["add", "a.txt"], check=True)
    subprocess.run(g + ["commit", "-q", "-m", "x"], check=True)
    (repo / "a.txt").write_text("2\n")
    r = subprocess.run(["bash", str(_ROOT / "slurm/epi4d/push_kit.sh"), "nibi", "--dry-run"],
                       cwd=repo, capture_output=True, text=True)
    assert r.returncode == 1 and "refused" in r.stderr


def test_push_kit_dry_run_paths(tmp_path):
    """On a clean tree the dry run names the kit paths, and a node-pinned config goes by srun."""
    repo = tmp_path / "repo"
    (repo / "configs" / "epi4d").mkdir(parents=True)
    shutil.copy(_ROOT / "configs/epi4d/solar.json", repo / "configs/epi4d/solar.json")
    shutil.copy(_ROOT / "configs/epi4d/nibi.json", repo / "configs/epi4d/nibi.json")
    g = ["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t"]
    subprocess.run(g + ["init", "-q"], check=True)
    subprocess.run(g + ["add", "."], check=True)
    subprocess.run(g + ["commit", "-q", "-m", "x"], check=True)
    script = str(_ROOT / "slurm/epi4d/push_kit.sh")
    r = subprocess.run(["bash", script, "solar", "--dry-run"], cwd=repo, capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stderr
    assert "srun -A compbio-lab -w cs-venus-03 -n 1" in r.stdout
    for p in ("tools/epi4d", "tools/onion_data", "tools/t112", "configs/epi4d_v1", "slurm/epi4d"):
        assert p in r.stdout
    r = subprocess.run(["bash", script, "nibi", "--dry-run"], cwd=repo, capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stderr
    assert "rsync" in r.stdout and "srun" not in r.stdout
