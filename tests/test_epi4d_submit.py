"""Tests for the control dependencies and the Solar submit path of slurm/epi4d/submit.py (t405,
chunk C17, decision A42). Every test is a dry run or a stub runner; no test calls sbatch.

Fake spec: the fixture catalogue with one edit, TFS's control moved to the out-of-scope unit EPC.
Then CTL is an in-scope control shared by BRD, CHP and CHS, and EPC (in_scope 0, not in
measurements.tsv) is shared by EPI and TFS."""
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

from epi4d import catalogue, config  # noqa: E402

_spec = importlib.util.spec_from_file_location("epi4d_submit_c17", _ROOT / "slurm/epi4d/submit.py")
submit = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(submit)

FIX = _ROOT / "tests" / "fixtures" / "epi4d" / "catalogue"
CFG = _ROOT / "tests" / "fixtures" / "epi4d" / "cluster.json"
SOLAR = _ROOT / "configs" / "epi4d" / "solar.json"
CHS = "ENCODE.ENCSR900CHS.pooled"
CHP = "ENCODE.ENCSR900CHP.pooled"
CTL = "ENCODE.ENCSR900CTL.pooled"
BRD = "ENCODE.ENCSR900BRD.pooled"
TFS = "ENCODE.ENCSR900TFS.pooled"
ATC = "ENCODE.ENCSR900ATC.pooled"
EPI = "EpiATLAS.IHECRE00009001.1_0a1b2c3d-0000-4000-8000-000000000001.pooled"
EPC = "EpiATLAS.IHECRE00009001.1_0a1b2c3d-0000-4000-8000-0000000000c0.pooled"
SHA = "b" * 40
KIT = "/kit"
CFG_R, CAT_R = "/kit/cfg.json", "/kit/cat"


def fake_catalogue(tmp_path) -> catalogue.Catalogue:
    d = tmp_path / "cat"
    shutil.copytree(FIX, d)
    p = d / "build_spec.tsv"
    with open(p, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        hdr, rows = r.fieldnames, list(r)
    for row in rows:
        if row["measurement_id"] == TFS:
            row["control_unit"] = EPC
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=hdr, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    cat = catalogue.load(d)
    assert cat.users(CTL) == [BRD, CHP, CHS] and cat.users(EPC) == [TFS, EPI]
    assert EPC not in cat.measurements
    return cat


def lines_of(plan) -> list[list[str]]:
    for i, j in enumerate(plan.jobs):
        j["index"] = i
    return [plan.sbatch(j, lambda d: d["jobid"] or submit.PLACEHOLDER.format(d["index"]))
            for j in plan.jobs]


def name(a):
    return a[a.index("-J") + 1]


def deps(a, lines):
    d = [x[len("--dependency=afterok:"):] for x in a if x.startswith("--dependency=afterok:")]
    if not d:
        return set()
    toks = d[0].split(":")
    return {name(b) for i, b in enumerate(lines) if f"<jobid-{i}>" in toks}


def build(cat, cfg, ids, done=()):
    return submit.plan_build(cat, cfg, KIT, CFG_R, CAT_R, ids, set(done), False)


# ------------------------------------------------------------------------------- edges

def test_edges_shared_and_out_of_scope_controls(tmp_path):
    cat = fake_catalogue(tmp_path)
    cfg = config.load(CFG)
    ids = [CHS, BRD, TFS, EPI, CTL, CHP]
    lines = lines_of(build(cat, cfg, ids))
    jobs = {name(a): (a, i) for i, a in enumerate(lines)}
    # one ctlprep for EPC, shared by EPI and TFS; no count of its own
    assert [n for n in jobs if "ctlprep" in n] == [f"e4b_ctlprep_{EPC}"]
    assert f"e4b_count_{EPC}" not in jobs
    assert len(lines) == 1 + 6 + 6
    p = {m: f"e4b_prep_{m}" for m in ids}
    p[EPC] = f"e4b_ctlprep_{EPC}"
    # (1) a ChIP-seq prep waits on its control's prep (ctlmix reads the control's base tagAlign)
    for m in (CHS, BRD, CHP):
        assert deps(jobs[p[m]][0], lines) == {p[CTL]}
    for m in (EPI, TFS):
        assert deps(jobs[p[m]][0], lines) == {p[EPC]}
    assert deps(jobs[p[CTL]][0], lines) == set() and deps(jobs[p[EPC]][0], lines) == set()
    # a ChIP-seq count waits on its own prep and its control's prep
    for m, c in ((CHS, CTL), (BRD, CTL), (CHP, CTL), (EPI, EPC), (TFS, EPC)):
        assert deps(jobs[f"e4b_count_{m}"][0], lines) == {p[m], p[c]}
    # (2) the control count waits on the prep of every user
    assert deps(jobs[f"e4b_count_{CTL}"][0], lines) == {p[CTL], p[BRD], p[CHP], p[CHS]}
    for n, (a, i) in jobs.items():  # every edge points to an earlier line
        assert all(jobs[d][1] < i for d in deps(a, lines)), n
    a, _ = jobs[p[EPC]]
    assert a[-6:] == [f"{KIT}/slurm/epi4d/job.sh", KIT, CFG_R, "ctlprep", EPC, CAT_R]
    assert a[a.index("-c") + 1] == "4" and "--mem=16G" in a


def test_done_units_make_no_job_and_no_edge(tmp_path):
    cat = fake_catalogue(tmp_path)
    lines = lines_of(build(cat, config.load(CFG), [EPI, TFS, CHS], done=[EPC, CTL]))
    jobs = {name(a): a for a in lines}
    assert not any("ctlprep" in n for n in jobs) and f"e4b_prep_{CTL}" not in jobs
    assert deps(jobs[f"e4b_prep_{EPI}"], lines) == set()
    assert deps(jobs[f"e4b_count_{TFS}"], lines) == {f"e4b_prep_{TFS}"}


def test_control_with_a_missing_user_fails_and_names_it(tmp_path):
    cat = fake_catalogue(tmp_path)
    cfg = config.load(CFG)
    with pytest.raises(SystemExit, match=f"2 of 3 ChIP-seq users .*: {BRD} {CHP}$"):
        build(cat, cfg, [CTL, CHS])
    lines = lines_of(build(cat, cfg, [CTL, CHS], done=[BRD, CHP]))
    assert deps(next(a for a in lines if name(a) == f"e4b_count_{CTL}"), lines) == {
        f"e4b_prep_{CTL}", f"e4b_prep_{CHS}"}
    with pytest.raises(SystemExit, match="neither in --ids nor in --done"):
        build(cat, cfg, [CHS])  # in-scope control absent: still an error


def test_control_measurement_of_out_of_scope_unit(tmp_path):
    cat = fake_catalogue(tmp_path)
    m = submit.control_measurement(cat, EPC)
    assert m["measurement_id"] == EPC and m["assay_class"] == "control"
    assert m["assay_row"]["assay"] == "control" and m["base_source"] == "noseq_filter"
    assert m["views"] == ["base"] and m["control_unit"] == "" and m["users"] == [TFS, EPI]
    assert [r["role"] for r in m["inputs"]] == ["noseq"]
    assert "base" in m["view_versions"]
    with pytest.raises(SystemExit, match="is in measurements.tsv"):
        submit.control_measurement(cat, CTL)


def test_prep_control_runs_base_prep_only(tmp_path, monkeypatch):
    cat = fake_catalogue(tmp_path)
    from epi4d import reads
    seen = {}
    monkeypatch.setattr(reads, "prepare", lambda m, cfg, views: seen.update(m=m, views=views))
    assert submit.main(["prep-control", EPC, "--config", str(CFG), "--catalogue", str(cat.dir)]) == 0
    assert seen["m"]["measurement_id"] == EPC and seen["views"] == ["base"]


# ------------------------------------------------------------------------------- Solar --wrap

def test_solar_build_argv_uses_wrap_on_pinned_node(capsys, tmp_path):
    ids = tmp_path / "ids.txt"
    ids.write_text(f"{ATC}\n")
    assert submit.main(["--config", str(SOLAR), "--ids", str(ids), "--sha", SHA, "--catalogue",
                        str(FIX), "--dry-run"]) == 0
    lines = [shlex.split(x) for x in capsys.readouterr().out.splitlines()]
    kit = f"/localscratch/mfa76/epi4d/code/{SHA}"
    cfg_r, cat_r = f"{kit}/configs/epi4d/solar.json", f"{kit}/tests/fixtures/epi4d/catalogue"
    assert [name(a) for a in lines] == [f"e4b_prep_{ATC}", f"e4b_count_{ATC}"]
    for a, stage in zip(lines, ("prep", "count")):
        assert a[2:6] == ["-A", "compbio-lab", "-w", "cs-venus-03"]
        assert a[-2] == "--wrap"
        assert shlex.split(a[-1]) == ["bash", f"{kit}/slurm/epi4d/job.sh", kit, cfg_r, stage, ATC,
                                      cat_r]
        assert not any(x.endswith("job.sh") for x in a[:-1]), "no script path for sbatch to read"
    assert lines[1][-3] == "--dependency=afterok:<jobid-0>"


def test_solar_wrap_keeps_gates_and_ctlprep_args(tmp_path):
    cat = fake_catalogue(tmp_path)
    cfg = config.load(SOLAR)
    plan = submit.plan_build(cat, cfg, KIT, CFG_R, CAT_R, [EPI, TFS], set(), True)
    lines = lines_of(plan)
    w = {name(a): shlex.split(a[-1]) for a in lines}
    assert w[f"e4b_ctlprep_{EPC}"][-3:] == ["ctlprep", EPC, CAT_R]
    assert w[f"e4b_count_{EPI}"][-2:] == [CAT_R, "--gates"]
    assert all(a[-2] == "--wrap" for a in lines)


def test_wrap_flag_and_pinned_node_rule():
    cfg = config.load(CFG)
    assert not submit.wraps(cfg)
    assert submit.wraps(dict(cfg, submit_wrap=True, sbatch_flags=["-A", "x", "-w", "n1"]))
    assert not submit.wraps(dict(config.load(SOLAR), submit_wrap=False))
    with pytest.raises(SystemExit, match="pinned node"):
        submit.wraps(dict(cfg, submit_wrap=True))


def test_solar_aux_job_wraps(capsys, tmp_path):
    assert submit.main(["job", "listdone", "--config", str(SOLAR), "--sha", SHA, "--out",
                        "/localscratch/mfa76/epi4d/done.txt", "--dry-run"]) == 0
    a = shlex.split(capsys.readouterr().out.strip())
    assert a[-2] == "--wrap" and shlex.split(a[-1])[-2:] == ["listdone",
                                                             "/localscratch/mfa76/epi4d/done.txt"]


# ------------------------------------------------------------------------------- retry-oom

def write_ledger(path, rows):
    with open(path, "w") as f:
        f.write("\t".join(submit.LEDGER_COLS) + "\n")
        for jid, purpose, mem in rows:
            f.write(f"{jid}\tsolar\t{purpose}\t2026-12-04T00:00:00Z\t4\t{mem}\t12:00:00\n")


def test_retry_oom_ctlprep_resubmits_waiting_chip_preps(tmp_path):
    cat = fake_catalogue(tmp_path)
    cfg = config.load(SOLAR)
    ledger = tmp_path / "jobs.tsv"
    write_ledger(ledger, [("10", f"ctlprep {EPC}", "16G"), ("11", f"prep {EPI}", "48G"),
                          ("12", f"prep {TFS}", "16G"), ("21", f"count {EPI}", "16G"),
                          ("22", f"count {TFS}", "16G")])
    sacct = {"10": {"State": "OUT_OF_MEMORY", "ExitCode": "0:125"},
             "11": {"State": "PENDING", "ExitCode": "0:0"},
             "12": {"State": "CANCELLED", "ExitCode": "0:0"},
             "21": {"State": "PENDING", "ExitCode": "0:0"},
             "22": {"State": "PENDING", "ExitCode": "0:0"}}
    plan = submit.plan_retry(cat, cfg, KIT, CFG_R, CAT_R, submit.read_ledger(ledger), sacct, set())
    submit._resolve_mixed(plan)
    lines = lines_of(plan)
    jobs = {name(a): a for a in lines}
    assert sorted(plan.cancel) == ["11", "21", "22"]
    assert list(jobs) == [f"e4b_ctlprep_{EPC}", f"e4b_prep_{TFS}", f"e4b_prep_{EPI}",
                          f"e4b_count_{TFS}", f"e4b_count_{EPI}"]  # sorted ids, preps first
    assert "--mem=32G" in jobs[f"e4b_ctlprep_{EPC}"]
    assert shlex.split(jobs[f"e4b_ctlprep_{EPC}"][-1])[-3:] == ["ctlprep", EPC, CAT_R]
    assert "--mem=48G" in jobs[f"e4b_prep_{EPI}"]
    assert deps(jobs[f"e4b_prep_{EPI}"], lines) == {f"e4b_ctlprep_{EPC}"}
    assert deps(jobs[f"e4b_count_{EPI}"], lines) == {f"e4b_prep_{EPI}", f"e4b_ctlprep_{EPC}"}
    assert all(a[-2] == "--wrap" for a in lines)


# ------------------------------------------------------------------------------- job.sh

@pytest.mark.skipif(shutil.which("bash") is None, reason="no bash")
def test_job_sh_ctlprep_runs_prep_control(tmp_path):
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    calls = tmp_path / "calls.txt"
    (bin_ / "python").write_text(f'#!/bin/bash\necho "python $*" >> {calls}\nexit 0\n')
    (bin_ / "python").chmod(0o755)
    (tmp_path / "conda.sh").write_text("conda() { return 0; }\n")
    cfg = json.loads(CFG.read_text())
    root = tmp_path / "root"
    cfg.update(root=str(root), logs=str(root / "logs"), work=str(root / "work"),
               conda_sh=str(tmp_path / "conda.sh"))
    cp = tmp_path / "cluster.json"
    cp.write_text(json.dumps(cfg))
    env = dict(os.environ, PATH=f"{bin_}:{os.environ['PATH']}", SLURM_JOB_ID="7")
    r = subprocess.run(["bash", str(_ROOT / "slurm/epi4d/job.sh"), "/kit", str(cp), "ctlprep", EPC,
                        "/kit/cat"], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr
    assert calls.read_text().strip() == (f"python /kit/slurm/epi4d/submit.py prep-control {EPC} "
                                         f"--config {cp} --catalogue /kit/cat")
    assert "end ctlprep job=7 rc=0" in (root / "work" / EPC / "progress_ctlprep.txt").read_text()
