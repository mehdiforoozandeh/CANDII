"""Job ledger and CPU budget of t434 (plan interface I6), with the budget STOP.

Every cluster job of t434 is a row of a `JOBS.tsv` ledger somewhere under `R`:
    name  cluster  job_id  array  cpus  time_limit  cpu_h_cap  submitted_utc

    python -m tools.t434.budget planned        # sum of cpu_h_cap over every ledger
    python -m tools.t434.budget used           # sacct CPU time of every t434 job, all clusters
    python -m tools.t434.budget project        # used + caps of the chunks with no ledger yet
    python -m tools.t434.budget gate --add X   # the STOP: refuses when committed + X >= the limit

`used` reads `sacct -X` once per cluster: every job of this user since START_DATE whose name
starts with `t434_` or whose id is in a ledger, recorded or not (CPUTimeRAW = elapsed x allocated
CPUs, summed over the array tasks of a job; step rows `.batch`/`.extern` are never counted). Fir
and Nibi are always queried, Solar only when a ledger names it. On a cluster's own login node
sacct runs directly, elsewhere through `ssh -o BatchMode=yes <cluster>`. `gate` counts a job that has not reached a terminal state at
max(measured, its cpu_h_cap), so jobs still pending hold their cap. A cluster that cannot be
measured makes `gate` refuse. Raising the limit is a PI decision: edit LIMIT_CPU_H and log it
in `.longrun/DECISIONS.md`.
"""
from __future__ import annotations

import argparse
import getpass
import os
import socket
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS_REL = "cruxvault/results/t434"
CAPS = Path(__file__).resolve().parent / "budget_caps.tsv"
ALLOW_BLIND = os.environ.get("T434_BUDGET_ALLOW_BLIND") == "1"
# cluster -> CPU-h to charge in place of its reservations while it cannot be read. Set only on
# a PI ruling, and cleared the moment the cluster answers; see the comment in measure().
# EMPTY ON PURPOSE. The PI authorised a projection for nibi on 2026-12-17 so the duplicate Fir
# run could start. That run never started: the frozen blind protocol files are nibi-only, so the
# authorisation's purpose lapsed the same day and the entry was removed. With no entry here an
# unreachable cluster is charged its full reservations, the strict upper bound. Add an entry only
# on a fresh PI ruling, and clear it the moment the cluster answers.
BLIND_PROJECTION: dict[str, float] = {}
LIMIT_CPU_H = 391000.0  # 2026-12-22: 377000 -> 391000, PI "Keep both, raise limit"; before: 2026-12-22: 320000 -> 377000, PI "Yes, raise it"; before: 2026-12-22: 260000 -> 320000, PI "i) yes"; before: 2026-12-22: 200000 -> 260000, PI "Yes, 260,000"; before: 2026-12-22: 130000 -> 200000, PI "yes to 200k cpu hours"; before: 2026-12-22: 100000 -> 130000, PI "yes to the 130k"; before: 2026-12-22: 34000 -> 100000 for the holiday outage, PI "100,000 (Recommended)"; before: 2026-12-22: 28000 -> 34000, PI "ii) yes"; before: 2026-12-20: 9000 -> 11000 -> 17000, then -> 28000 when the PI approved
# the four accessibility builds (9,048 reserved, ~5,255 estimated) needed to complete the dataset
# pass and ordered the never-built experiment built regardless of cost. 7000 -> 9000 on
# 2026-12-18 (D106). The 17000 follows from those two rulings, not from a separate headroom
# request: the projected run lands near 16,800, so the margin here is about 200, not 6,000.
COLS = ["name", "cluster", "job_id", "array", "cpus", "time_limit", "cpu_h_cap", "submitted_utc"]
CLUSTERS = ("fir", "nibi", "solar")
ALWAYS = ("fir", "nibi")
START_DATE = "2026-12-13"
NAME_PREFIX = "t434_"
ACCT_FORMAT = "--format=JobID,JobName,State,CPUTimeRAW"
TERMINAL = ("COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
            "PREEMPTED", "BOOT_FAIL", "DEADLINE", "REVOKED")


class BudgetError(Exception):
    pass


def ledgers(results: Path) -> list[Path]:
    return sorted(results.rglob("JOBS.tsv"))


def read_ledger(path: Path) -> list[dict]:
    lines = path.read_text().splitlines()
    if not lines:
        return []
    if lines[0].split("\t") != COLS:
        raise BudgetError(f"{path}: header must be {COLS}")
    rows = []
    for ln in lines[1:]:
        if not ln.strip():
            continue
        f = ln.split("\t")
        if len(f) != len(COLS):
            raise BudgetError(f"{path}: row has {len(f)} fields: {ln}")
        r = dict(zip(COLS, f))
        r["cpu_h_cap"] = float(r["cpu_h_cap"])
        r["ledger"] = str(path)
        rows.append(r)
    return rows


def jobs(results: Path) -> list[dict]:
    return [r for p in ledgers(results) for r in read_ledger(p)]


def planned(results: Path) -> float:
    return sum(r["cpu_h_cap"] for r in jobs(results))


def local_cluster() -> str | None:
    """The cluster this process runs on, or None (CC_CLUSTER on Alliance hosts, else host name)."""
    cc = os.environ.get("CC_CLUSTER", "")
    if cc in CLUSTERS:
        return cc
    fq = socket.getfqdn().lower()
    for c in CLUSTERS:
        if fq.split(".")[0].startswith(c) or f".{c}." in f".{fq}.":
            return c
    return None


def sacct(cluster: str, args: list[str]) -> str:
    """Raw `sacct -n -P -X <args>` output on a cluster, times in UTC."""
    if cluster not in CLUSTERS:
        raise BudgetError(f"cluster {cluster!r} is not one of {CLUSTERS}")
    base = ["sacct", "-n", "-P", "-X", *args]
    if local_cluster() == cluster:
        p = subprocess.run(base, capture_output=True, text=True, env={**os.environ, "TZ": "UTC"})
    else:
        p = subprocess.run(["ssh", "-o", "BatchMode=yes", cluster, "TZ=UTC", *base],
                           capture_output=True, text=True)
    if p.returncode != 0:
        hint = "; the tunnel is down, run `hpc up " + cluster + "`" if p.returncode in (69, 255) else ""
        raise BudgetError(f"sacct on {cluster} exited {p.returncode}{hint}: {p.stderr.strip()[:200]}")
    return p.stdout


def parse_sacct(text: str) -> dict[str, dict]:
    """job id -> {cpu_h summed over array tasks, terminal (every task), name}. Steps are skipped."""
    acc: dict[str, dict] = {}
    for ln in text.splitlines():
        f = ln.strip().split("|")
        if len(f) < 4 or not f[0] or "." in f[0]:
            continue
        base = f[0].split("_")[0]
        state = f[2].split()[0] if f[2] else ""
        a = acc.setdefault(base, {"cpu_h": 0.0, "terminal": True, "name": f[1]})
        a["cpu_h"] += (float(f[3]) if f[3] else 0.0) / 3600.0
        a["terminal"] = a["terminal"] and state in TERMINAL
    return acc


def measure(results: Path) -> list[dict]:
    """Ledger rows plus unrecorded `t434_` jobs, each with `used_cpu_h` and `terminal`."""
    rows = jobs(results)
    for r in rows:
        if r["cluster"] not in CLUSTERS:
            raise BudgetError(f"{r['ledger']}: cluster {r['cluster']!r} is not one of {CLUSTERS}")
    clusters = sorted(set(ALWAYS) | {r["cluster"] for r in rows})
    user = getpass.getuser()
    for cluster in clusters:
        mine = [r for r in rows if r["cluster"] == cluster]
        try:
            acct = parse_sacct(sacct(cluster, ["-u", user, "-S", START_DATE, ACCT_FORMAT]))
        except BudgetError:
            # The cluster is unreachable. Refusing outright stops work on every OTHER cluster
            # too, so instead charge each of this cluster's jobs its full reservation and mark
            # it non-terminal. That is an UPPER bound on what it can have spent, because the
            # scheduler enforces the walltime the reservation is computed from, so the gate
            # stays strict while blind rather than treating silence as zero spend. It can only
            # refuse work that would really fit; it can never admit work that would not.
            if not ALLOW_BLIND:
                raise
            # BLIND_PROJECTION lets the PI replace this cluster's charge with a measured
            # projection instead of its reservations. It is NOT a default and never a guess:
            # the PI ruled on 2026-12-17 that nibi's blind arrays, measured at 9.10 CPU-h a
            # target over 10 finished tasks, be charged their projected 1383 rather than the
            # 3589 they reserve, so the duplicate Fir run could start while nibi stays down.
            # Re-read the real figure the moment the cluster answers again.
            proj = BLIND_PROJECTION.get(cluster)
            total = sum(r["cpu_h_cap"] for r in mine)
            for r in mine:
                r["blind"] = True
                # committed() charges a NON-terminal job max(used, cap), so a projection below
                # the cap is only honoured when the row is marked terminal. With no projection
                # the row stays non-terminal and is charged its cap, the upper bound.
                r["terminal"] = bool(proj)
                r["used_cpu_h"] = (r["cpu_h_cap"] * proj / total) if proj and total else \
                    r["cpu_h_cap"]
            if proj:
                print(f"budget: {cluster} is unreachable; charging its {len(mine)} job(s) a "
                      f"PROJECTED {proj:.1f} CPU-h, not the {total:.1f} they reserve, on the "
                      f"PI ruling of 2026-12-17. This is NOT an upper bound. Re-read when "
                      f"{cluster} answers.", file=sys.stderr)
            else:
                print(f"budget: {cluster} is unreachable; charging its {len(mine)} job(s) the "
                      f"full {total:.1f} CPU-h they reserve, as an upper bound. The real figure "
                      f"is lower. Re-read once {cluster} is back.", file=sys.stderr)
            continue
        for r in mine:
            a = acct.get(r["job_id"], {"cpu_h": 0.0, "terminal": False})
            r["used_cpu_h"], r["terminal"] = a["cpu_h"], a["terminal"]
        known = {r["job_id"] for r in mine}
        for jid, a in sorted(acct.items()):
            if jid not in known and a["name"].startswith(NAME_PREFIX):
                rows.append(dict(name=a["name"], cluster=cluster, job_id=jid, cpu_h_cap=0.0,
                                 ledger="unrecorded", used_cpu_h=a["cpu_h"],
                                 terminal=a["terminal"]))
    return rows


def used(results: Path) -> float:
    return sum(r["used_cpu_h"] for r in measure(results))


def committed(results: Path) -> float:
    return sum(r["used_cpu_h"] if r["terminal"] else max(r["used_cpu_h"], r["cpu_h_cap"])
               for r in measure(results))


def read_caps(path: Path = CAPS) -> list[dict]:
    lines = [ln for ln in path.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    head = lines[0].split("\t")
    out = []
    for ln in lines[1:]:
        r = dict(zip(head, ln.split("\t")))
        r["cap_cpu_h"] = float(r["cap_cpu_h"])
        out.append(r)
    return out


def project(results: Path, caps: Path = CAPS) -> tuple[float, float, list[str]]:
    """(used, caps of chunks whose folder has no JOBS.tsv yet, those chunks)."""
    u = used(results)
    pending = [c for c in read_caps(caps) if not any((results / c["folder"]).rglob("JOBS.tsv"))]
    return u, sum(c["cap_cpu_h"] for c in pending), [c["chunk"] for c in pending]


def gate(results: Path, add: float, limit: float = LIMIT_CPU_H) -> tuple[bool, float]:
    c = committed(results)
    return c + add < limit, c


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="tools.t434.budget", description=__doc__.split("\n")[0])
    ap.add_argument("--results", type=Path, default=ROOT / RESULTS_REL, help=argparse.SUPPRESS)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("planned")
    sub.add_parser("used")
    sub.add_parser("project")
    g = sub.add_parser("gate")
    g.add_argument("--add", type=float, required=True, help="CPU-h requested by this submit")
    a = ap.parse_args(argv)
    try:
        if a.cmd == "planned":
            print(f"{planned(a.results):.1f}")
        elif a.cmd == "used":
            print(f"{used(a.results):.1f}")
        elif a.cmd == "project":
            u, rest, names = project(a.results)
            print(f"{u + rest:.1f}")
            print(f"used {u:.1f} + caps {rest:.1f} of chunks with no ledger ({','.join(names)}); "
                  f"limit {LIMIT_CPU_H:.0f}")
        elif a.cmd == "gate":
            ok, c = gate(a.results, a.add)
            msg = f"committed {c:.1f} + request {a.add:.1f} = {c + a.add:.1f} of {LIMIT_CPU_H:.0f} CPU-h"
            if not ok:
                print(f"BUDGET STOP: {msg}. Submit nothing; the foreman asks the PI.", file=sys.stderr)
                return 3
            print(f"budget gate open: {msg}")
    except BudgetError as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
