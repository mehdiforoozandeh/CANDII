#!/usr/bin/env python3
"""Submit Epi4D build jobs from the laptop through `hpc run <cluster>` (t405, chunk C12).

    submit.py --config configs/epi4d/nibi.json --ids ids.txt --sha <kit sha> [--gates]
              [--done done.txt] [--ledger jobs.tsv] [--catalogue configs/epi4d_v1] [--dry-run]
    submit.py retry-oom --config <json> --ledger jobs.tsv --sacct sacct.txt --sha <kit sha>
              [--done done.txt] [--catalogue configs/epi4d_v1] [--dry-run]
    submit.py job listdone|digest|collect --config <json> --sha <kit sha> --out <cluster path>
              [--ids <cluster path>] [--dry-run]

Build jobs. One prep job and one count job per measurement of `--ids` (one id per line, or a TSV
whose first column is `measurement_id`). Every job runs `<code>/<sha>/slurm/epi4d/job.sh`, the kit
that `push_kit.sh` sent. Each count job gets `--dependency=afterok` on the live prep jobs it needs:
its own, its control's (a ChIP-seq measurement), and its users' (a control). A measurement listed in
`--done` (its `work/<measurement_id>/meta.json` exists; written by `job listdone`) gets no prep job
and no edge (foreman ruling 14; Fir refuses afterok on a finished job).
A ChIP-seq measurement whose in-scope control is neither in `--ids` nor in `--done` is an error. A
control whose users are missing from both gets a printed note only: its count stage uses the users
that exist. A control unit outside measurements.tsv (in_scope 0) has no job of its own.

Job sizes (PILOT.md section 4, foreman ruling 4):
    prep             4 CPUs, 16G, 12 h; on out-of-memory job.sh requeues itself once at 32G
    prep with pe2se  8 CPUs, 48G, 24 h; requeue at 64G
    count            4 CPUs, 16G, 12 h (the scan peaked at 3.91 GB)
    count --gates    4 CPUs, 64G, 36 h (gate MACS2 on deep units peaked at 55.67 GB)
Every job sets --time (Nibi's default is 15 minutes) and never --partition (the Alliance plugin
picks it). No value goes through --export: job.sh takes positional arguments.

retry-oom. Reads the ledger and a recorded `sacct -X -P --format=JobID,State,ExitCode` text. Each
latest prep job of a measurement that ended OUT_OF_MEMORY (or FAILED with exit code 137) and ran
below its higher size is resubmitted once at the higher size, with the count jobs that need it.
The replaced count jobs, which can never start, are cancelled.

Ledger columns (rule 8): jobid, cluster, purpose, submitted_utc, cpus, mem, time; `purpose` is
`<stage> <measurement_id>`. An existing ledger keeps its own header.
"""
from __future__ import annotations

import argparse
import csv
import datetime as _dt
import os
import shlex
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "tools") not in sys.path:
    sys.path.insert(0, str(REPO / "tools"))

from epi4d import catalogue as _catalogue  # noqa: E402
from epi4d import config as _config  # noqa: E402

LEDGER_COLS = ("jobid", "cluster", "purpose", "submitted_utc", "cpus", "mem", "time")
SIZES = {
    # stage: (cpus, mem, time, oom retry mem)
    "prep": (4, "16G", "12:00:00", "32G"),
    "prep_pe2se": (8, "48G", "1-00:00:00", "64G"),
    "count": (4, "16G", "12:00:00", None),
    "count_gates": (4, "64G", "1-12:00:00", None),
}
AUX = {
    # mode: (cpus, mem, time)
    "listdone": (1, "1G", "00:15:00"),
    "digest": (1, "4G", "04:00:00"),
    "collect": (1, "8G", "01:00:00"),
}
OOM_STATES = ("OUT_OF_MEMORY",)
LIVE_STATES = ("PENDING", "RUNNING", "REQUEUED", "REQUEUE_HOLD", "REQUEUE_FED", "CONFIGURING",
               "COMPLETING", "SUSPENDED", "RESIZING")
JOB = "slurm/epi4d/job.sh"
PLACEHOLDER = "<jobid-{}>"


def mem_mb(mem: str) -> int:
    mem = mem.strip().upper().rstrip("B")
    unit = {"K": 1 / 1024, "M": 1, "G": 1024, "T": 1024 * 1024}
    if mem and mem[-1] in unit:
        return int(round(float(mem[:-1]) * unit[mem[-1]]))
    return int(float(mem))


def read_ids(path) -> list[str]:
    out, seen = [], set()
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            mid = line.split("\t")[0]
            if mid == "measurement_id" or mid in seen:
                continue
            seen.add(mid)
            out.append(mid)
    return out


def kit_paths(args, cfg) -> tuple[str, str, str]:
    """(kit dir, config path, catalogue path) on the cluster."""
    kit = f"{cfg['code'].rstrip('/')}/{args.sha}"

    def remote(p):
        p = Path(p).resolve()
        try:
            rel = p.relative_to(REPO)
        except ValueError:
            raise SystemExit(f"{p} is not inside the repo {REPO}; the kit holds repo paths only")
        return f"{kit}/{rel.as_posix()}"

    return kit, remote(args.config), remote(args.catalogue)


class Plan:
    """The ordered list of sbatch calls of one submission."""

    def __init__(self, cfg, kit, cfg_remote, cat_remote):
        self.cfg, self.kit, self.cfg_remote, self.cat_remote = cfg, kit, cfg_remote, cat_remote
        self.jobs: list[dict] = []
        self.notes: list[str] = []
        self.cancel: list[str] = []

    def add(self, stage, mid, size, deps, extra=()):
        cpus, mem, time, oom = SIZES[size]
        args = [f"{self.kit}/{JOB}", self.kit, self.cfg_remote, stage, mid, self.cat_remote]
        if oom:
            args += ["--oom-mem", str(mem_mb(oom))]
        args += list(extra)
        j = {"stage": stage, "mid": mid, "cpus": cpus, "mem": mem, "time": time, "deps": list(deps),
             "args": args, "requeue": stage == "prep", "jobid": None}
        self.jobs.append(j)
        return j

    def sbatch(self, j, resolve) -> list[str]:
        cfg = self.cfg
        cmd = ["sbatch", "--parsable", *cfg["sbatch_flags"], "-n", "1",
               "-J", f"e4b_{j['stage']}_{j['mid']}", "-c", str(j["cpus"]), f"--mem={j['mem']}",
               f"--time={j['time']}", f"--output={cfg['logs'].rstrip('/')}/%x-%j.out"]
        if j["requeue"]:
            cmd.append("--requeue")
        deps = [resolve(d) for d in j["deps"]]
        if deps:
            cmd.append("--dependency=afterok:" + ":".join(deps))
        return cmd + j["args"]


def needs(cat, mid) -> tuple[list[str], list[str]]:
    """(hard, soft) prep units the count stage of `mid` needs, besides its own prep.
    hard: the in-scope control of a ChIP-seq measurement. soft: the users of a control."""
    m = cat.measurements[mid]
    if m["assay"] == "control":
        return [], [u for u in cat.users(mid) if u != mid]
    cu = cat.build_spec.get(mid, {}).get("control_unit", "")
    return ([cu] if cu and cu in cat.measurements else []), []


def prep_size(cat, mid) -> str:
    return "prep_pe2se" if "pe2se" in cat.views(mid) else "prep"


def plan_build(cat, cfg, kit, cfg_remote, cat_remote, ids, done, gates) -> Plan:
    plan = Plan(cfg, kit, cfg_remote, cat_remote)
    unknown = [m for m in ids if m not in cat.measurements]
    if unknown:
        raise SystemExit(f"{len(unknown)} ids not in measurements.tsv, e.g. {unknown[0]}")
    batch = set(ids)
    prep = {}
    for mid in ids:
        if mid in done:
            continue
        prep[mid] = plan.add("prep", mid, prep_size(cat, mid), [])
    for mid in ids:
        hard, soft = needs(cat, mid)
        missing_hard = [u for u in hard if u not in batch and u not in done]
        if missing_hard:
            raise SystemExit(f"{mid}: its control {missing_hard[0]} is neither in --ids nor in "
                             "--done; add it to --ids")
        missing_soft = [u for u in soft if u not in batch and u not in done]
        if missing_soft:
            plan.notes.append(f"note: control {mid}: {len(missing_soft)} of {len(soft)} users are "
                              "neither in --ids nor in --done; its count uses the others")
        deps = [prep[u] for u in [mid] + hard + soft if u in prep]
        size = "count_gates" if gates else "count"
        plan.add("count", mid, size, deps, ["--gates"] if gates else [])
    for mid in ids:
        cu = cat.build_spec.get(mid, {}).get("control_unit", "")
        if cu and cu not in cat.measurements:
            plan.notes.append(f"note: {mid}: control unit {cu} is outside measurements.tsv; "
                              "no job of its own")
    return plan


def run_plan(plan: Plan, cluster: str, dry: bool, runner=None) -> list[dict]:
    """Submit (or print) every job in order; a dependency on an earlier job uses its id."""
    runner = runner or hpc_runner
    for n in plan.notes:
        print(n, file=sys.stderr)
    for i, j in enumerate(plan.jobs):
        j["index"] = i

    def resolve(d):
        return d["jobid"] if d["jobid"] else PLACEHOLDER.format(d["index"])

    if plan.cancel:
        cmd = ["scancel", *plan.cancel]
        print(shlex.join(cmd))
        if not dry:
            runner(cluster, shlex.join(cmd))
    for j in plan.jobs:
        cmd = plan.sbatch(j, resolve)
        line = shlex.join(cmd)
        if dry:
            print(line)
            continue
        out = runner(cluster, line).strip().splitlines()
        jid = out[-1].split(";")[0].strip() if out else ""
        if not jid.isdigit():
            raise SystemExit(f"sbatch returned {out!r} for {j['stage']} {j['mid']}")
        j["jobid"] = jid
        print(f"{jid}\t{j['stage']}\t{j['mid']}")
    return plan.jobs


def hpc_runner(cluster: str, cmd: str) -> str:
    r = subprocess.run(["hpc", "run", cluster, cmd], capture_output=True, text=True,
                       stdin=subprocess.DEVNULL)
    if r.returncode == 69:
        raise SystemExit("hpc exit 69: the tunnel is down; run `hpc up " + cluster + "`")
    if r.returncode != 0:
        raise SystemExit(f"hpc run {cluster} failed ({r.returncode}): {r.stderr.strip()}")
    return r.stdout


def append_ledger(path, cluster, jobs):
    if not path:
        return
    path = Path(path)
    now = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rows = [{"jobid": j["jobid"], "cluster": cluster, "purpose": f"{j['stage']} {j['mid']}",
             "submitted_utc": now, "cpus": j["cpus"], "mem": j["mem"], "time": j["time"]}
            for j in jobs if j["jobid"]]
    if path.exists() and path.stat().st_size:
        with open(path, newline="") as f:
            header = next(csv.reader(f, delimiter="\t"))
        new = False
    else:
        header, new = list(LEDGER_COLS), True
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore", restval="")
        if new:
            w.writeheader()
        w.writerows(rows)


# ------------------------------------------------------------------------------- retry-oom

def read_sacct(path) -> dict[str, dict]:
    """{jobid: row} from `sacct -X -P` text (header line first, `|` separated). The last row of a
    job id wins (a requeued job has several)."""
    out = {}
    with open(path) as f:
        lines = [x.rstrip("\n") for x in f if x.strip()]
    if not lines:
        return out
    hdr = lines[0].split("|")
    for line in lines[1:]:
        d = dict(zip(hdr, line.split("|")))
        jid = d.get("JobID", "").split(".")[0]
        if jid:
            d["State"] = d.get("State", "").split(" ")[0]
            out[jid] = d
    return out


def read_ledger(path) -> list[dict]:
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for r in rows:
        stage, _, mid = r["purpose"].partition(" ")
        r["stage"], r["mid"] = stage, mid
    return rows


def oom_ended(s: dict | None) -> bool:
    if not s:
        return False
    if s["State"] in OOM_STATES:
        return True
    return s["State"] == "FAILED" and s.get("ExitCode", "").split(":")[0] == "137"


def plan_retry(cat, cfg, kit, cfg_remote, cat_remote, ledger, sacct, done) -> Plan:
    plan = Plan(cfg, kit, cfg_remote, cat_remote)
    latest = {}
    for r in ledger:
        if r["stage"] in ("prep", "count"):
            latest[(r["stage"], r["mid"])] = r
    retried = {}
    for (stage, mid), r in sorted(latest.items()):
        if stage != "prep" or not oom_ended(sacct.get(r["jobid"])):
            continue
        size = prep_size(cat, mid)
        higher = SIZES[size][3]
        if mem_mb(r["mem"]) >= mem_mb(higher):
            plan.notes.append(f"note: prep {mid} job {r['jobid']} ran out of memory at "
                              f"{r['mem']}, already the higher size; not retried")
            continue
        j = plan.add("prep", mid, size, [])
        j["mem"] = higher
        j["args"][j["args"].index("--oom-mem") + 1] = str(mem_mb(higher))
        retried[mid] = j
    if not retried:
        return plan

    def prep_edge(u):
        """The edge a resubmitted count job needs to unit u's prep: a job dict, a live job id,
        or None (finished or listed in done)."""
        if u in retried:
            return retried[u]
        if u in done:
            return None
        r = latest.get(("prep", u))
        if r is None:
            plan.notes.append(f"note: no prep job for {u} in the ledger and not in --done")
            return None
        st = sacct.get(r["jobid"], {}).get("State", "")
        if st == "COMPLETED":
            return None
        if st in LIVE_STATES:
            return r["jobid"]
        plan.notes.append(f"note: prep {u} job {r['jobid']} is {st or 'unknown'}; no edge")
        return None

    for (stage, mid), r in sorted(latest.items()):
        if stage != "count":
            continue
        hard, soft = needs(cat, mid)
        units = [mid] + hard + soft
        if not any(u in retried for u in units):
            continue
        st = sacct.get(r["jobid"], {}).get("State", "")
        if st in ("COMPLETED", "RUNNING"):
            plan.notes.append(f"note: count {mid} job {r['jobid']} is {st}; not resubmitted")
            continue
        if st in LIVE_STATES:
            plan.cancel.append(r["jobid"])
        gates = mem_mb(r["mem"]) >= mem_mb(SIZES["count_gates"][1])
        deps = [e for e in (prep_edge(u) for u in units) if e is not None]
        plan.add("count", mid, "count_gates" if gates else "count", deps,
                 ["--gates"] if gates else [])
    return plan


def _resolve_mixed(plan: Plan):
    """Allow plain job-id strings among deps (live jobs outside this plan)."""
    for j in plan.jobs:
        j["deps"] = [d if isinstance(d, dict) else {"jobid": d, "index": -1} for d in j["deps"]]


# ------------------------------------------------------------------------------- aux jobs

def plan_aux(cfg, kit, cfg_remote, mode, out, ids) -> Plan:
    plan = Plan(cfg, kit, cfg_remote, "")
    cpus, mem, time = AUX[mode]
    args = [f"{kit}/{JOB}", kit, cfg_remote, mode, out] + ([ids] if ids else [])
    plan.jobs.append({"stage": mode, "mid": Path(out).name, "cpus": cpus, "mem": mem,
                      "time": time, "deps": [], "args": args, "requeue": False, "jobid": None})
    return plan


# ------------------------------------------------------------------------------- main

def read_done(path) -> set[str]:
    return set(read_ids(path)) if path else set()


def common(ap):
    ap.add_argument("--config", required=True, help="configs/epi4d/<cluster>.json")
    ap.add_argument("--sha", default=None, help="kit commit; default: git HEAD")
    ap.add_argument("--ledger", default=None, help="jobs.tsv to append the job ids to")
    ap.add_argument("--dry-run", action="store_true")


def main(argv=None, runner=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    mode = argv[0] if argv and argv[0] in ("retry-oom", "job") else "build"
    if mode != "build":
        argv = argv[1:]
    ap = argparse.ArgumentParser(prog=f"submit.py {mode}")
    common(ap)
    if mode == "job":
        ap.add_argument("aux", choices=sorted(AUX))
        ap.add_argument("--out", required=True, help="output path on the cluster")
        ap.add_argument("--ids", default="", help="ids file on the cluster (digest)")
    else:
        ap.add_argument("--catalogue", default=str(REPO / "configs" / "epi4d_v1"))
        ap.add_argument("--done", default=None)
    if mode == "build":
        ap.add_argument("--ids", required=True)
        ap.add_argument("--gates", action="store_true")
    if mode == "retry-oom":
        ap.add_argument("--sacct", required=True)
    a = ap.parse_args(argv)
    if mode == "retry-oom" and not a.ledger:
        ap.error("retry-oom needs --ledger")
    if mode == "job" and a.aux == "digest" and not a.ids:
        ap.error("job digest needs --ids")
    if a.sha is None:
        a.sha = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True,
                               text=True, check=True).stdout.strip()
    cfg = _config.load(a.config)
    if mode == "job":
        a.catalogue = REPO / "configs" / "epi4d_v1"
        kit, cfg_remote, _ = kit_paths(a, cfg)
        plan = plan_aux(cfg, kit, cfg_remote, a.aux, a.out, a.ids)
    else:
        kit, cfg_remote, cat_remote = kit_paths(a, cfg)
        cat = _catalogue.load(a.catalogue)
        done = read_done(a.done)
        if mode == "build":
            plan = plan_build(cat, cfg, kit, cfg_remote, cat_remote, read_ids(a.ids), done,
                              a.gates)
        else:
            plan = plan_retry(cat, cfg, kit, cfg_remote, cat_remote, read_ledger(a.ledger),
                              read_sacct(a.sacct), done)
            _resolve_mixed(plan)
    jobs = run_plan(plan, cfg["cluster"], a.dry_run, runner)
    if not a.dry_run:
        append_ledger(a.ledger, cfg["cluster"], jobs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
