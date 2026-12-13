"""Job ledger and CPU budget of t434 (plan interface I6), with the budget STOP.

Every cluster job of t434 is a row of a `JOBS.tsv` ledger somewhere under `R`:
    name  cluster  job_id  array  cpus  time_limit  cpu_h_cap  submitted_utc

    python -m tools.t434.budget planned        # sum of cpu_h_cap over every ledger
    python -m tools.t434.budget used           # sacct CPU time of every recorded job, all clusters
    python -m tools.t434.budget project        # used + caps of the chunks with no ledger yet
    python -m tools.t434.budget gate --add X   # the STOP: refuses when committed + X >= 6000

`used` reads `sacct` once per cluster (CPUTimeRAW = elapsed x allocated CPUs, summed over the
array tasks of a job). `gate` counts a job that has not reached a terminal state at
max(measured, its cpu_h_cap), so jobs still pending hold their cap. A cluster that cannot be
measured makes `gate` refuse. Raising the limit is a PI decision: edit LIMIT_CPU_H and log it
in `.longrun/DECISIONS.md`.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS_REL = "cruxvault/results/t434"
CAPS = Path(__file__).resolve().parent / "budget_caps.tsv"
LIMIT_CPU_H = 6000.0
COLS = ["name", "cluster", "job_id", "array", "cpus", "time_limit", "cpu_h_cap", "submitted_utc"]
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


def run_sacct(cluster: str, ids: list[str]) -> str:
    """Raw `sacct -n -P -X --format=JobID,State,CPUTimeRAW` output for these ids on a cluster."""
    cmd = ["ssh", "-o", "BatchMode=yes", cluster, "sacct", "-n", "-P", "-X",
           "--format=JobID,State,CPUTimeRAW", "-j", ",".join(ids)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        hint = "; the tunnel is down, run `hpc up " + cluster + "`" if p.returncode in (69, 255) else ""
        raise BudgetError(f"sacct on {cluster} exited {p.returncode}{hint}: {p.stderr.strip()[:200]}")
    return p.stdout


def parse_sacct(text: str) -> dict[str, tuple[float, bool]]:
    """job id -> (CPU hours summed over its array tasks, every task in a terminal state)."""
    acc: dict[str, list] = {}
    for ln in text.splitlines():
        f = ln.strip().split("|")
        if len(f) < 3 or not f[0]:
            continue
        base = f[0].split("_")[0].split(".")[0]
        state = f[1].split()[0] if f[1] else ""
        sec = float(f[2]) if f[2] else 0.0
        a = acc.setdefault(base, [0.0, True])
        a[0] += sec / 3600.0
        a[1] = a[1] and state in TERMINAL
    return {k: (v[0], v[1]) for k, v in acc.items()}


def measure(results: Path) -> list[dict]:
    """Every ledger row with `used_cpu_h` and `terminal` from sacct (one call per cluster)."""
    rows = jobs(results)
    by_cluster: dict[str, list[str]] = {}
    for r in rows:
        by_cluster.setdefault(r["cluster"], []).append(r["job_id"])
    acct: dict[tuple[str, str], tuple[float, bool]] = {}
    for cluster, ids in sorted(by_cluster.items()):
        for jid, v in parse_sacct(run_sacct(cluster, sorted(set(ids)))).items():
            acct[(cluster, jid)] = v
    for r in rows:
        used, term = acct.get((r["cluster"], r["job_id"]), (0.0, False))
        r["used_cpu_h"], r["terminal"] = used, term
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
