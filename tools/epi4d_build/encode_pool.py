"""Step E on Fir with downloads split from counting (PI ruling 2026-12-20: every download ends by
2026-12-22 08:00 UTC; downloads come first; counting fills the other cores).

    python encode_pool.py fetch   --kit <kit> --queue <queue.tsv> --pool <dir> [--streams 2]
    python encode_pool.py count   --kit <kit> --queue <queue.tsv> --pool <dir> [--par 3]
    python encode_pool.py reclaim --pool <dir>
    python encode_pool.py status  --queue <queue.tsv> --pool <dir>

`queue.tsv` (key, config, units, catalogue, unit_id, bytes; paths relative to the kit) lists the
units in the order they are fetched and counted. A fetch task claims the next unit (an atomic
`mkdir fetch/<key>.claim`), downloads every input of the unit into the config's `dl` directory with
the md5 check of `epi4d.download.fetch` (a file with its `.md5ok` marker is what the prep stage
then skips), and writes `fetch/<key>.ok` (bytes, seconds) or `fetch/<key>.fail`. A count task
claims the next fetched unit and runs `encode_unit.py` on it (its prep finds the BAMs on disk and
deletes them when it ends), then writes `count/<key>.done` or `.fail`.

Buffer (the Fir /scratch stop rules): a fetch task takes a new unit only when the staged bytes
(fetched or being fetched, not yet counted) plus the unit stay under `--buffer` (default 3 TB), the
user's /scratch quota (diskusage_report, cached 10 min) keeps 1.5 TB free after the unit and after
every staged byte (counted as if none had landed yet, so the rule holds while claims land), and the
file count stays under 950K. Otherwise it waits. A file `<pool>/PAUSE_FETCH` pauses every fetch task.

A claim holds its owner (SLURM job and task). `reclaim` drops the claims of owners that squeue no
longer lists and that left no result, so another task takes the unit again; every task runs it
when it starts, when it waits, and (fetch) every 10 min. The wall time left comes from squeue (a
TimeLimit changed by scontrol counts). A fetch task takes only a unit whose largest file can land
in the time left at the measured per-stream rate; a killed task leaves its .part files, which the
next fetch of the unit restarts (IHEC serves no ranges), and its complete files with their .md5ok,
which are kept. A count task stops claiming below 3 h left.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

T0 = time.time()
TB = 1e12


def owner() -> str:
    j = os.environ.get("SLURM_ARRAY_JOB_ID") or os.environ.get("SLURM_JOB_ID", "local")
    t = os.environ.get("SLURM_ARRAY_TASK_ID")
    return f"{j}_{t}" if t else j


def read_queue(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def claim(d: Path, key: str) -> bool:
    c = d / f"{key}.claim"
    try:
        c.mkdir(parents=True)
    except FileExistsError:
        return False
    (c / "owner").write_text(f"{owner()}\t{os.uname().nodename}\t{time.strftime('%FT%TZ', time.gmtime())}\n")
    return True


def result(d: Path, key: str) -> str:
    for s in ("ok", "done", "fail"):
        if (d / f"{key}.{s}").exists():
            return s
    return ""


def time_left(hours: float) -> float:
    """Seconds until the task's SLURM end time (squeue %e, so a TimeLimit changed by scontrol
    counts), else `hours` after the start."""
    j = os.environ.get("SLURM_JOB_ID")
    if j:
        out = subprocess.run(["squeue", "-h", "-j", j, "-o", "%e"], capture_output=True,
                             text=True).stdout.strip()
        try:
            return time.mktime(time.strptime(out, "%Y-%m-%dT%H:%M:%S")) - time.time()
        except ValueError:
            pass
    return hours * 3600 - (time.time() - T0)


STREAM_BPS = 0.35e6  # measured per-stream rate on Fir compute nodes, 2026-12-20 (0.35 to 0.55 MB/s)
_MAXFILE: dict = {}


def max_file(kit: str, q: dict) -> int:
    """Bytes of the unit's largest input file (cached)."""
    k = q["key"]
    if k not in _MAXFILE:
        _MAXFILE[k] = max([int(r["bytes"]) for r in unit_rows(kit, q) if r["bytes"].isdigit()] or [0])
    return _MAXFILE[k]


def quota(pool: Path) -> tuple[float, int]:
    """(free bytes, files) of the user's /scratch quota, from diskusage_report, cached 10 min."""
    q = pool / "quota.json"
    try:
        d = json.loads(q.read_text())
        if time.time() - d["t"] < 600:
            return d["free"], d["files"]
    except Exception:  # noqa: BLE001
        pass
    exe = "/cvmfs/soft.computecanada.ca/custom/bin/computecanada/diskusage_report"
    import pwd
    env = dict(os.environ, HOME=pwd.getpwuid(os.getuid()).pw_dir)  # jobs set HOME under /scratch
    out = subprocess.run([exe if os.path.exists(exe) else "diskusage_report"], capture_output=True,
                         text=True, env=env).stdout
    line = next((x for x in out.splitlines() if "/scratch" in x), "")
    m = re.search(r"([\d.]+)\s*([KMGT])iB/\s*([\d.]+)\s*([KMGT])iB\s+([\d.]+)([KM]?)/", line)
    if not m:
        print(f"quota: cannot parse diskusage_report: {line!r} {out[-300:]!r}", flush=True)
        return 0.0, 10**9  # unknown: treat as full, so the fetch waits
    u = {"K": 2**10, "M": 2**20, "G": 2**30, "T": 2**40}
    used, cap = float(m[1]) * u[m[2]], float(m[3]) * u[m[4]]
    files = int(float(m[5]) * {"": 1, "K": 1000, "M": 10**6}[m[6]])
    tmp = q.with_name(f"quota.{os.getpid()}.{threading.get_ident()}.{os.uname().nodename}.part")  # one per thread
    try:
        tmp.write_text(json.dumps({"t": time.time(), "free": cap - used, "files": files}))
        tmp.replace(q)
    except OSError:
        pass
    return cap - used, files


def squeue_alive() -> set:
    out = subprocess.run(["squeue", "-u", os.environ.get("USER", ""), "-h", "-r", "-o", "%i"],
                         capture_output=True, text=True)
    if out.returncode != 0:
        return set()
    return set(out.stdout.split())


def reclaim(pool: Path) -> int:
    alive = squeue_alive()
    if not alive:
        return 0  # squeue failed or lists nothing: do not guess
    n = 0
    for sub, ends in (("fetch", ("ok", "fail")), ("count", ("done", "fail"))):
        d = pool / sub
        if not d.is_dir():
            continue
        for c in d.glob("*.claim"):
            key = c.name[:-6]
            if any((d / f"{key}.{e}").exists() for e in ends):
                continue
            try:
                own = (c / "owner").read_text().split("\t")[0]
            except FileNotFoundError:
                continue
            if own.startswith("local") or own in alive:
                continue
            shutil.rmtree(c, ignore_errors=True)
            n += 1
            print(f"reclaim {sub} {key} (owner {own} gone)", flush=True)
    return n


def unit_rows(kit: str, q: dict):
    with open(f"{kit}/{q['units']}", newline="") as f:
        unit = next(r for r in csv.DictReader(f, delimiter="\t") if r["unit_id"] == q["unit_id"])
    mids = set(filter(None, unit["members"].split(","))) | ({unit["control"]} if unit["control"] else set())
    with open(f"{kit}/{q['catalogue']}/inputs.tsv", newline="") as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["unit_id"] in mids]


def staged_bytes(pool: Path, queue) -> int:
    n = 0
    for q in queue:
        k = q["key"]
        if (pool / "fetch" / f"{k}.claim").exists() and result(pool / "fetch", k) != "fail" \
                and not result(pool / "count", k):
            n += int(q["bytes"])
    return n


def release_count() -> None:
    """A fetched unit waits for a count: release the held count pool (submitted with -H)."""
    out = subprocess.run(["squeue", "-u", os.environ.get("USER", ""), "-h", "-t", "PD", "-n",
                          "epi4d_enc_count", "-o", "%F %r"], capture_output=True, text=True).stdout
    for j in {x.split()[0] for x in out.splitlines() if "Held" in x}:
        subprocess.run(["scontrol", "release", j], capture_output=True)


def fetch_main(a) -> int:
    """`--units-par` fetch loops in one task: each stream runs at about 0.3 MB/s on a Fir compute
    node, so the rate grows with the streams in flight, and a unit has only a few files."""
    (Path(a.pool) / "fetch").mkdir(parents=True, exist_ok=True)
    reclaim(Path(a.pool))
    with ThreadPoolExecutor(max(1, a.units_par)) as ex:
        list(ex.map(lambda i: fetch_loop(a, i), range(max(1, a.units_par))))
    return 0


def fetch_loop(a, worker: int) -> int:
    sys.path.insert(0, f"{a.kit}/tools")
    from epi4d import download
    pool = Path(a.pool)
    time.sleep(worker * 5)  # stagger the first claims
    while True:
        queue = read_queue(a.queue)  # re-read: pool_queue.py may append units (a retry key)
        left = time_left(a.hours)
        if left < 1800:
            print("fetch: wall time left below 30 min, stop", flush=True)
            return 0
        todo = [q for q in queue if not (pool / "fetch" / f"{q['key']}.claim").exists()]
        if not todo:
            print("fetch: queue done", flush=True)
            return 0
        # a unit is taken only if its largest file can land before the time limit (one stream
        # per file at the measured rate, with 30 min to spare); longer units wait for a long task
        fit = [q for q in todo[:400] if max_file(a.kit, q) / STREAM_BPS < left - 1800]
        if not fit:
            print(f"fetch: no unit fits the {left / 3600:.1f} h left, stop", flush=True)
            return 0
        q = fit[0]
        need = int(q["bytes"])
        free, files = quota(pool)
        buf = staged_bytes(pool, queue)
        cap = pool / "BUFFER_TB"  # a live cap: running tasks pick up a change at the next unit
        a.buffer = float(cap.read_text()) * TB if cap.exists() else a.buffer
        why = ("PAUSE_FETCH" if (pool / "PAUSE_FETCH").exists() else
               f"buffer {buf / TB:.2f} TB" if buf + need > a.buffer else
               f"free {free / TB:.2f} TB" if free - buf - need < 1.5 * TB else
               f"files {files}" if files > 950_000 else "")
        if why:
            print(f"fetch wait: {why} {time.strftime('%FT%TZ', time.gmtime())}", flush=True)
            reclaim(pool)
            time.sleep(300)
            continue
        if time.time() - getattr(fetch_main, "_rc", 0) > 600:  # stale claims of ended tasks
            reclaim(pool)
            fetch_main._rc = time.time()
        if not claim(pool / "fetch", q["key"]):
            continue
        cfg = json.load(open(f"{a.kit}/{q['config']}"))
        rows = unit_rows(a.kit, q)
        t = time.time()
        try:
            with ThreadPoolExecutor(max(1, a.streams)) as ex:
                res = list(ex.map(lambda r: download.fetch(r, cfg["dl"]), rows))
            got = sum(r["bytes"] for r in res if not r["skipped"])
            wall = time.time() - t
            (pool / "fetch" / f"{q['key']}.ok").write_text(
                f"{got}\t{wall:.0f}\t{len(rows)}\t{owner()}\t{time.strftime('%FT%TZ', time.gmtime())}\n")
            release_count()
            print(f"fetched {q['key']} {got / 1e9:.1f} GB in {wall:.0f} s "
                  f"({got / max(wall, 1) / 1e6:.0f} MB/s)", flush=True)
        except Exception as e:  # noqa: BLE001
            (pool / "fetch" / f"{q['key']}.fail").write_text(f"{e}\t{owner()}\n")
            print(f"fetch FAILED {q['key']}: {e}", flush=True)


def count_main(a) -> int:
    pool = Path(a.pool)
    (pool / "count").mkdir(parents=True, exist_ok=True)
    queue = read_queue(a.queue)
    reclaim(pool)
    while True:
        queue = read_queue(a.queue)
        if time_left(a.hours) < 3 * 3600:
            print("count: wall time left below 6 h, stop", flush=True)
            return 0
        ready = [q for q in queue if result(pool / "fetch", q["key"]) == "ok"
                 and not (pool / "count" / f"{q['key']}.claim").exists()]
        if not ready:
            unfetched = [q for q in queue if result(pool / "fetch", q["key"]) not in ("ok", "fail")]
            if not unfetched:
                print("count: queue done", flush=True)
                return 0
            reclaim(pool)
            time.sleep(120)
            continue
        free, files = quota(pool)
        if files > 960_000:  # the /scratch/mforooz project quota stops every write at 1,000,000 files
            print(f"count wait: files {files} {time.strftime('%FT%TZ', time.gmtime())}", flush=True)
            time.sleep(300)
            continue
        q = ready[0]
        if not claim(pool / "count", q["key"]):
            continue
        lst = pool / "count" / f"{q['key']}.claim" / "list.txt"
        lst.write_text(q["unit_id"] + "\n")
        cmd = [sys.executable, f"{a.kit}/tools/epi4d_build/encode_unit.py", "--kit", a.kit,
               "--config", f"{a.kit}/{q['config']}", "--units", f"{a.kit}/{q['units']}",
               "--list", str(lst), "--index", "0", "--par", str(a.par),
               "--catalogue", q["catalogue"]]
        t = time.time()
        rc = subprocess.run(cmd).returncode
        (pool / "count" / f"{q['key']}.{'done' if rc == 0 else 'fail'}").write_text(
            f"{rc}\t{time.time() - t:.0f}\t{owner()}\t{time.strftime('%FT%TZ', time.gmtime())}\n")
        print(f"counted {q['key']} rc={rc} in {time.time() - t:.0f} s", flush=True)


def status_main(a) -> int:
    pool = Path(a.pool)
    queue = read_queue(a.queue)
    st = {"queued": 0, "fetching": 0, "fetched": 0, "fetch_fail": 0, "counting": 0, "counted": 0,
          "count_fail": 0}
    by = {}
    for q in queue:
        k, b = q["key"], int(q["bytes"])
        f, c = result(pool / "fetch", k), result(pool / "count", k)
        fc = (pool / "fetch" / f"{k}.claim").exists()
        cc = (pool / "count" / f"{k}.claim").exists()
        s = ("counted" if c == "done" else "count_fail" if c == "fail" else "counting" if cc else
             "fetch_fail" if f == "fail" else "fetched" if f == "ok" else "fetching" if fc else "queued")
        st[s] += 1
        by[s] = by.get(s, 0) + b
    got = sec = 0
    first = None
    for p in (pool / "fetch").glob("*.ok"):
        x = p.read_text().split("\t")
        got += int(x[0])
        first = min(first or p.stat().st_mtime, p.stat().st_mtime - float(x[1]))
    span = time.time() - first if first else 0
    print(" ".join(f"{k} {v} ({by.get(k, 0) / TB:.2f} TB)" for k, v in st.items()))
    print(f"fetched {got / TB:.2f} TB since {time.strftime('%FT%TZ', time.gmtime(first)) if first else '-'}"
          f" = {got / max(span, 1) / 1e6:.0f} MB/s; buffer {staged_bytes(pool, queue) / TB:.2f} TB")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("fetch", "count", "reclaim", "status"))
    ap.add_argument("--kit", default="")
    ap.add_argument("--queue", default="")
    ap.add_argument("--pool", required=True)
    ap.add_argument("--streams", type=int, default=2)
    ap.add_argument("--par", type=int, default=3)
    ap.add_argument("--buffer", type=float, default=3 * TB)
    ap.add_argument("--units-par", type=int, default=int(os.environ.get("EPI4D_UNITS_PAR", 4)),
                    help="fetch: units fetched at once by one task")
    ap.add_argument("--hours", type=float, default=float(os.environ.get("EPI4D_POOL_HOURS", 48)))
    a = ap.parse_args(argv)
    if a.mode == "reclaim":
        print(f"reclaimed {reclaim(Path(a.pool))}")
        return 0
    return {"fetch": fetch_main, "count": count_main, "status": status_main}[a.mode](a)


if __name__ == "__main__":
    sys.exit(main())
